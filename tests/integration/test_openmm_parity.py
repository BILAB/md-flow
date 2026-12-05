"""Single-point parity between sander and the OpenMM engine's System.

Builds a small OPC-solvated peptide with tleap, evaluates it once with sander
(imin=1, maxcyc=1) and once with the forces mdflow.openmm_engine builds from the
same mdin, positional-restraint reference and DISANG file, and compares:

- restraint energy (positional + NMR distance/angle): same functional form, so
  agreement to 1e-3 kcal/mol is required;
- AMBER force-field energy: PME settings differ between the codes (sander dsum_tol
  vs OpenMM's relative error), so agreement to 0.05 % is required.

Needs tleap, sander and OpenMM; skipped otherwise. Run with
`pytest tests/integration/test_openmm_parity.py`.
"""
from __future__ import annotations

import re
import shutil
import subprocess

import numpy as np
import pytest

pytestmark = pytest.mark.skipif(not (shutil.which("tleap") and shutil.which("sander")),
                                reason="needs AmberTools tleap and sander on PATH")

LEAP = """source leaprc.protein.ff19SB
source leaprc.water.opc
loadAmberParams frcmod.opc
loadAmberParams frcmod.ionslm_126_opc
mol = sequence { ACE ALA ALA ALA NME }
solvateBox mol OPCBOX 8.0
addIons mol Na+ 1
addIons mol Cl- 1
saveAmberParm mol sys.parm7 sys.rst7
quit
"""

DISANG = """# above r4 (linear upper tail)
&rst
   iat=6,37,
   r1=0.0, r2=1.0, r3=2.0, r4=3.0,
   rk2=2.0, rk3=2.0,
/
# below r1 (linear lower tail)
&rst
   iat=9,29,
   r1=8.0, r2=9.0, r3=10.0, r4=12.0,
   rk2=3.0, rk3=3.0,
/
# angle, upper parabola
&rst
   iat=9,19,29,
   r1=0.0, r2=30.0, r3=40.0, r4=180.0,
   rk2=20.0, rk3=20.0,
/
"""

MDIN = """single point
 &cntrl
    imin=1, maxcyc=1, ncyc=1, ntmin=1, ntpr=1, ntb=1, cut=9.0,
    ntc=1, ntf=1, ntr=1, restraintmask=':1-5', restraint_wt=5.0, nmropt=1,
 /
 &wt type='END' /
DISANG=disang.rst
"""


def test_sander_openmm_single_point(tmp_path):
    mm = pytest.importorskip("openmm")
    from openmm import app, unit
    import parmed
    from parmed.geometry import box_lengths_and_angles_to_vectors
    from mdflow import openmm_engine as E
    from mdflow.amber_input import parse_disang, read_mdin

    (tmp_path / "leap.in").write_text(LEAP)
    subprocess.run(["tleap", "-f", "leap.in"], cwd=tmp_path, check=True, capture_output=True)
    start = parmed.amber.Rst7.open(str(tmp_path / "sys.rst7"))
    xyz = np.asarray(start.coordinates).reshape(-1, 3)
    ref = xyz.copy()
    ref[:42, 0] += 0.3                                   # solute (42 atoms) shifted by 0.3 A
    E.write_rst7(str(tmp_path / "ref.rst7"), ref, None, list(start.box), 0.0, "ref")
    (tmp_path / "disang.rst").write_text(DISANG)
    (tmp_path / "sp.in").write_text(MDIN)
    subprocess.run(["sander", "-O", "-i", "sp.in", "-o", "sp.out", "-p", "sys.parm7",
                    "-c", "sys.rst7", "-ref", "ref.rst7", "-r", "sp.rst7"],
                   cwd=tmp_path, check=True, capture_output=True)
    out = (tmp_path / "sp.out").read_text()
    sander_restraint = float(re.search(r"RESTRAINT\s*=\s*(\S+)", out).group(1))
    sander_eamber = float(re.search(r"EAMBER\s*=\s*(\S+)", out).group(1))

    mdin = read_mdin(tmp_path / "sp.in")
    system = E.build_system(app.AmberPrmtopFile(str(tmp_path / "sys.parm7")), mdin, 5e-4)
    system.setDefaultPeriodicBoxVectors(*box_lengths_and_angles_to_vectors(*start.box))
    assert E.add_positional_restraints(system, parmed.load_file(str(tmp_path / "sys.parm7")),
                                       mdin, ref) == 42
    E.add_nmr_restraints(system, parse_disang(DISANG))
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(xyz * 0.1)

    def energy(groups=None):
        state = ctx.getState(getEnergy=True, groups=groups) if groups else ctx.getState(getEnergy=True)
        return state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)

    restraint = energy({E.POSRES_GROUP, E.NMR_GROUP})
    assert restraint == pytest.approx(sander_restraint, abs=1e-3)
    assert energy() - restraint == pytest.approx(sander_eamber, rel=5e-4)
