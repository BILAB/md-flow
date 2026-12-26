"""Run one mdflow segment with OpenMM, optionally with NVIDIA cuPotential.

Called with pmemd's command line (`-O -i x.in -o x.out -p parm7 -c start.rst7
[-ref ref.rst7] -r x.rst7 [-x x.nc] [-inf x.info]`) so that every mdflow stage,
its resume and provenance logic, its completion checks and the analysis stay
the same for every engine. The rendered `.in` stays the one description of what
a segment runs; this module reads the subset of it that mdflow writes
(mdflow.amber_input) and maps it onto OpenMM:

    imin=1, maxcyc, ibelly/bellymask  -> LocalEnergyMinimizer, non-belly atoms fixed
    ntt=3, gamma_ln, temp0, tempi, ig -> LangevinMiddleIntegrator
    &wt TEMP0 istep1..istep2          -> linear temperature ramp
    ntb=2, ntp=1, pres0, mcbarint     -> MonteCarloBarostat (isotropic)
    ntc=2 / ntc=1                     -> HBonds + rigid water / no constraints
    cut                               -> PME real-space cutoff
    ntr=1, restraintmask, restraint_wt-> CustomExternalForce, reference from -ref
    nmropt=1, DISANG (&rst)           -> CustomBondForce / CustomAngleForce
    ntpr, ntwx, ntwr, DUMPAVE         -> pmemd-style .out, NetCDF trajectory, restart, trace
    ntxo                              -> restart format: 2 NetCDF (pmemd's default), 1 ASCII

Energies printed in the .out are kcal/mol, lengths Angstrom, as pmemd prints them.
Run `python -m mdflow.openmm_engine --help` for the engine options.
"""
from __future__ import annotations

import argparse
import datetime
import math
import os
import socket
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

from . import __version__
from .amber_input import (MdIn, dumpfreq, parse_disang, read_mdin, temp0_schedule,
                          unsupported_wt)
from .imaging import box_vectors, complex_edges, joined

KCAL = 4.184                       # kJ per kcal
ANG = 0.1                          # nm per Angstrom
CUPOTENTIAL_EWALD_TOL = 5e-4       # the only tolerance cuPotential 0.3.x accepts
POSRES_GROUP, NMR_GROUP = 30, 31   # force groups reported as RESTRAINT

DISTANCE_ENERGY = (
    "select(step(r1-x), rk2*(r1-r2)^2 + 2*rk2*(r2-r1)*(r1-x),"
    " select(step(r2-x), rk2*(x-r2)^2,"
    " select(step(x-r4), rk3*(r4-r3)^2 + 2*rk3*(r4-r3)*(x-r4),"
    " select(step(x-r3), rk3*(x-r3)^2, 0))))"
)


def engine_argv(cfg: Dict) -> List[str]:
    """The argv prefix mdflow runs for md.engine: openmm (settings from md.openmm)."""
    o = (cfg.get("md") or {}).get("openmm") or {}
    argv = [sys.executable, "-m", "mdflow.openmm_engine",
            "--platform", str(o.get("platform", "auto")),
            "--precision", str(o.get("precision", "mixed")),
            "--nonbonded", str(o.get("nonbonded", "openmm")),
            "--ewald-tol", repr(float(o.get("ewald_error_tolerance", CUPOTENTIAL_EWALD_TOL)))]
    if o.get("device_index") not in (None, ""):
        argv += ["--device", str(o["device_index"])]
    return argv


# --------------------------------------------------------------------------- I/O

class Out:
    """pmemd-shaped mdout: the lines mdflow's checks and the gate read."""

    def __init__(self, path: Path):
        self.fh = open(path, "w")

    def line(self, text: str = "") -> None:
        self.fh.write(text + "\n")
        self.fh.flush()

    def close(self) -> None:
        self.fh.close()


def energy_block(nstep: int, t_ps: float, temp: float, e: Dict[str, float], volume: float | None,
                 density: float | None) -> List[str]:
    lines = [f" NSTEP = {nstep:>8d}   TIME(PS) = {t_ps:>11.3f}  TEMP(K) = {temp:>8.2f}  PRESS = {0.0:>8.1f}",
             f" Etot   = {e['etot']:>14.4f}  EKtot   = {e['ektot']:>14.4f}  EPtot      = {e['eptot']:>14.4f}",
             f" RESTRAINT  = {e['restraint']:>14.4f}"]
    if volume is not None:
        lines.append(f" Density    = {density:>14.4f}  VOLUME     = {volume:>14.4f}")
    lines.append(" " + "-" * 78)
    return lines


def _read_rst7(path: str):
    from .topology import _evict_amber_parmed
    _evict_amber_parmed()
    from parmed.amber import Rst7
    return Rst7.open(path)


def write_rst7(path: str, xyz_A: np.ndarray, vel_Aps: Optional[np.ndarray], box: Optional[List[float]],
               t_ps: float, title: str) -> None:
    """ASCII AMBER restart (title; natom and time; 6F12.7 coordinates, velocities in
    AMBER units of A/(1/20.455 ps), box). Written by hand because ParmEd's ASCII
    writer always records time 0, and mdflow checks the restart time. A value below
    -1000 or from 10000 up is wider than its field and would be read back as other
    numbers, so it is an error here; write_ncrst has no such limit."""
    xyz = np.asarray(xyz_A, dtype=float).reshape(-1, 3)
    natom = len(xyz)

    def rows(values: np.ndarray) -> List[str]:
        fields = [f"{v:12.7f}" for v in values.reshape(-1)]
        wide = [f for f in fields if len(f) != 12]
        if wide:
            raise ValueError(f"{wide[0].strip()} does not fit the F12.7 field of an ASCII restart; "
                             "write a NetCDF restart instead (ntxo=2)")
        return ["".join(fields[i:i + 6]) for i in range(0, len(fields), 6)]

    lines = [title[:80], f"{natom:6d}{t_ps:15.7e}" if natom > 99999 else f"{natom:5d}{t_ps:15.7e}"]
    lines += rows(xyz)
    if vel_Aps is not None:
        lines += rows(np.asarray(vel_Aps, dtype=float).reshape(-1, 3) / 20.455)
    if box is not None:
        lines += rows(np.asarray(box, dtype=float))
    tmp = f"{path}.part"
    with open(tmp, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.replace(tmp, path)


def write_ncrst(path: str, xyz_A: np.ndarray, vel_Aps: Optional[np.ndarray], box: Optional[List[float]],
                t_ps: float, title: str) -> None:
    """NetCDF AMBER restart, the format pmemd writes for ntxo=2: double precision
    with no field width, so atoms that diffused far from the origin in a stage that
    does not wrap coordinates (iwrap=0) are kept exactly."""
    from .topology import _evict_amber_parmed
    _evict_amber_parmed()
    from parmed.amber import NetCDFRestart
    xyz = np.asarray(xyz_A, dtype=float).reshape(-1, 3)
    tmp = f"{path}.part"
    rst = NetCDFRestart.open_new(tmp, len(xyz), box is not None, vel_Aps is not None, title=title)
    try:
        rst.coordinates = xyz
        if vel_Aps is not None:
            # The NetCDF scale factor is stored as a single-precision value.
            rst.velocity_scale = float(np.float32(rst.velocity_scale))
            rst.velocities = np.asarray(vel_Aps, dtype=float).reshape(-1, 3)
        if box is not None:
            rst.box = np.asarray(box, dtype=float)
        rst.time = t_ps
    finally:
        rst.close()
    os.replace(tmp, path)


def write_restart(path: str, xyz_A: np.ndarray, vel_Aps: Optional[np.ndarray],
                  box: Optional[List[float]], t_ps: float, title: str, ntxo: int) -> None:
    """Write the restart in the format pmemd's ntxo selects."""
    (write_ncrst if ntxo == 2 else write_rst7)(path, xyz_A, vel_Aps, box, t_ps, title)


def _ntxo(mdin: MdIn) -> int:
    ntxo = int(mdin.get("ntxo", 2))
    if ntxo not in (1, 2):
        raise ValueError(f"ntxo={ntxo}: only 1 (ASCII restart) and 2 (NetCDF restart) are supported")
    return ntxo


def _box_lengths_angles(vectors_nm) -> List[float]:
    a, b, c = (np.asarray(v, dtype=float) * 10.0 for v in vectors_nm)
    la, lb, lc = (float(np.linalg.norm(v)) for v in (a, b, c))
    def ang(u, v):
        return math.degrees(math.acos(float(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v))))
    return [la, lb, lc, ang(b, c), ang(a, c), ang(a, b)]


# ------------------------------------------------------------------------ system

def _mask_indices(structure, mask: str) -> List[int]:
    from parmed.amber import AmberMask
    return [i for i, sel in enumerate(AmberMask(structure, mask).Selection()) if sel]


def build_system(prmtop, mdin: MdIn, ewald_tol: float):
    import openmm as mm
    from openmm import app, unit
    if int(mdin.get("igb", 0)) != 0:
        raise ValueError("implicit solvent (igb != 0) is not supported by the OpenMM engine")
    ntb = int(mdin.get("ntb", 2 if int(mdin.get("ntp", 0)) else 1))
    if ntb not in (1, 2):
        raise ValueError(f"ntb={ntb}: only periodic boxes (ntb=1 or 2) are supported")
    ntc = int(mdin.get("ntc", 1))
    if ntc not in (1, 2):
        raise ValueError(f"ntc={ntc}: only ntc=1 (no constraints) and ntc=2 (bonds to H) are supported")
    system = prmtop.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=float(mdin.get("cut", 8.0)) * ANG * unit.nanometer,
        constraints=app.HBonds if ntc == 2 else None,
        rigidWater=ntc == 2,
        ewaldErrorTolerance=ewald_tol,
    )
    for f in system.getForces():
        if isinstance(f, mm.NonbondedForce):
            f.setUseDispersionCorrection(True)   # AMBER's default long-range vdW correction
    return system


def add_positional_restraints(system, structure, mdin: MdIn, ref_xyz_A: np.ndarray) -> int:
    import openmm as mm
    if int(mdin.get("ntr", 0)) != 1:
        return 0
    mask = str(mdin.get("restraintmask", "")).strip()
    if not mask:
        raise ValueError("ntr=1 without restraintmask")
    k = float(mdin.get("restraint_wt", 0.0)) * KCAL / ANG ** 2   # AMBER: E = k dx^2, no 1/2
    force = mm.CustomExternalForce("k_posres*periodicdistance(x, y, z, x0, y0, z0)^2")
    force.addGlobalParameter("k_posres", k)
    for p in ("x0", "y0", "z0"):
        force.addPerParticleParameter(p)
    idx = _mask_indices(structure, mask)
    for i in idx:
        force.addParticle(i, (ref_xyz_A[i] * ANG).tolist())
    force.setForceGroup(POSRES_GROUP)
    system.addForce(force)
    return len(idx)


def add_nmr_restraints(system, restraints) -> None:
    import openmm as mm
    dist = mm.CustomBondForce(DISTANCE_ENERGY.replace("x", "r"))
    angle = mm.CustomAngleForce(DISTANCE_ENERGY.replace("x", "theta"))
    for force in (dist, angle):
        for p in ("r1", "r2", "r3", "r4", "rk2", "rk3"):
            force.addPerBondParameter(p) if force is dist else force.addPerAngleParameter(p)
        force.setUsesPeriodicBoundaryConditions(True)
        force.setForceGroup(NMR_GROUP)
    for r in restraints:
        i = [a - 1 for a in r.iat]
        if r.kind == "distance":
            dist.addBond(i[0], i[1], [r.r1 * ANG, r.r2 * ANG, r.r3 * ANG, r.r4 * ANG,
                                      r.rk2 * KCAL / ANG ** 2, r.rk3 * KCAL / ANG ** 2])
        else:
            rad = math.radians
            angle.addAngle(i[0], i[1], i[2], [rad(r.r1), rad(r.r2), rad(r.r3), rad(r.r4),
                                              r.rk2 * KCAL, r.rk3 * KCAL])
    if dist.getNumBonds():
        system.addForce(dist)
    if angle.getNumAngles():
        system.addForce(angle)


def apply_cupotential(system, ewald_tol: float) -> str:
    """Replace the NonbondedForce by cuPotential's (nv_openmm_plugin). Bonded
    forces, constraints and mdflow's restraint forces stay in the System."""
    import openmm as mm
    try:
        import nv_openmm_plugin as nv
    except ImportError as exc:
        raise RuntimeError("md.openmm.nonbonded is cupotential but nv_openmm_plugin is not "
                           "installed (pip install nv-openmm-plugin; Linux x86-64, Python 3.12, "
                           "OpenMM 8.4 CUDA)") from exc
    if abs(ewald_tol - CUPOTENTIAL_EWALD_TOL) > 1e-12:
        raise ValueError(f"cuPotential requires ewald_error_tolerance {CUPOTENTIAL_EWALD_TOL}, "
                         f"got {ewald_tol}")
    idx = [i for i, f in enumerate(system.getForces()) if isinstance(f, mm.NonbondedForce)]
    if len(idx) != 1:
        raise RuntimeError(f"expected exactly one NonbondedForce, found {len(idx)}")
    source = system.getForce(idx[0])
    if source.getNonbondedMethod() not in (mm.NonbondedForce.PME, mm.NonbondedForce.LJPME):
        raise RuntimeError("cuPotential needs a PME or LJPME NonbondedForce")
    source.setPMEParameters(0, 0, 0, 0)          # automatic mesh: pinned meshes are rejected
    converted = nv.NonbondedForce(source)
    converted.setForceGroup(source.getForceGroup())
    system.addForce(converted)
    system.removeForce(idx[0])
    try:
        from importlib.metadata import version
        return version("nv-openmm-plugin")
    except Exception:
        return str(getattr(nv, "__version__", "unknown"))


def make_context(system, integrator, platform_name: str, precision: str, device: Optional[str]):
    import openmm as mm
    names = ["CUDA", "OpenCL", "CPU"] if platform_name == "auto" else [platform_name]
    errors = []
    for name in names:
        try:
            platform = mm.Platform.getPlatformByName(name)
        except Exception as exc:          # platform not compiled in / plugin not loaded
            errors.append(f"{name}: {exc}")
            continue
        props = {}
        if name in ("CUDA", "OpenCL"):
            props["Precision"] = precision
            if device not in (None, ""):
                props["DeviceIndex"] = str(device)
        try:
            return mm.Context(system, integrator, platform, props), name, props
        except Exception as exc:
            errors.append(f"{name}: {exc}")
    raise RuntimeError("no usable OpenMM platform: " + "; ".join(errors))


# ---------------------------------------------------------------------- running

class Reporter:
    def __init__(self, context, system, masses_amu: np.ndarray):
        import openmm as mm
        self.context = context
        n_massive = int(np.count_nonzero(masses_amu > 0))
        n_cons = system.getNumConstraints()
        cmm = any(isinstance(f, mm.CMMotionRemover) for f in system.getForces())
        self.dof = 3 * n_massive - n_cons - (3 if cmm else 0)
        self.total_mass = float(masses_amu.sum())
        self.periodic = system.usesPeriodicBoundaryConditions()

    def energies(self) -> Dict[str, float]:
        from openmm import unit
        s = self.context.getState(getEnergy=True)
        pot = s.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / KCAL
        kin = s.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole) / KCAL
        restr = self.context.getState(getEnergy=True, groups={POSRES_GROUP, NMR_GROUP})
        rest = restr.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / KCAL
        temp = 2 * kin * KCAL / (self.dof * 0.0083144626) if self.dof > 0 else 0.0
        volume = density = None
        if self.periodic:
            volume = s.getPeriodicBoxVolume().value_in_unit(unit.nanometer ** 3) * 1000.0
            density = self.total_mass / volume * 1.66053907
        return {"eptot": pot, "ektot": kin, "etot": pot + kin, "restraint": rest,
                "temp": temp, "volume": volume, "density": density}


def _seed(ig: int) -> int:
    """pmemd's ig: negative draws a seed (printed in the .out, like pmemd); OpenMM
    treats 0 as "pick one", so a fixed seed is kept in 1..2^31-1."""
    if ig is None or int(ig) < 0:
        return int.from_bytes(os.urandom(4), "little") % 2147483646 + 1
    return int(ig) % 2147483646 + 1


def run(args) -> None:
    import openmm as mm
    from openmm import app, unit
    from .topology import _evict_amber_parmed
    _evict_amber_parmed()
    import parmed

    t_start = time.time()
    if not args.O and Path(args.o).exists():
        raise SystemExit(f"{args.o} exists; pass -O to overwrite (as with pmemd)")
    mdin = read_mdin(args.i)
    bad = unsupported_wt(mdin)
    if bad:
        raise ValueError(f"&wt type(s) not supported by the OpenMM engine: {', '.join(bad)}")
    imin = int(mdin.get("imin", 0))
    if imin == 0 and int(mdin.get("ntt", 0)) != 3:
        raise ValueError("only Langevin dynamics (ntt=3) is supported by the OpenMM engine")
    if imin == 0 and int(mdin.get("ntp", 0)) not in (0, 1):
        raise ValueError("only isotropic pressure coupling (ntp=1) is supported")
    if int(mdin.get("ioutfm", 1)) != 1 and args.x and int(mdin.get("ntwx", 0)) > 0:
        raise ValueError("only NetCDF trajectories (ioutfm=1) are supported")
    _ntxo(mdin)

    out = Out(Path(args.o))
    out.line("")
    out.line("          -------------------------------------------------------")
    out.line(f"          mdflow {__version__} OpenMM engine (pmemd-compatible output)")
    out.line("          -------------------------------------------------------")
    out.line(f"| Run on {datetime.datetime.now().astimezone().isoformat(timespec='seconds')} "
             f"host {socket.gethostname()}")
    out.line(f"| OpenMM {mm.__version__}")
    out.line(f"| argv: {' '.join(sys.argv)}")
    out.line("")
    out.line(Path(args.i).read_text().rstrip())
    out.line("")

    prmtop = app.AmberPrmtopFile(args.p)
    structure = parmed.load_file(args.p)
    start = _read_rst7(args.c)
    xyz = np.asarray(start.coordinates, dtype=float).reshape(-1, 3)
    natom = prmtop.topology.getNumAtoms()
    if len(xyz) != natom:
        raise ValueError(f"{args.c} has {len(xyz)} atoms, {args.p} has {natom}")
    t0 = float(start.time or 0.0) if int(mdin.get("irest", 0)) == 1 else 0.0

    system = build_system(prmtop, mdin, args.ewald_tol)
    if start.box is not None:
        system.setDefaultPeriodicBoxVectors(*(box_vectors(start.box) * ANG).tolist())
    else:
        raise ValueError(f"{args.c} has no box; the OpenMM engine needs a periodic system")

    n_posres = 0
    if int(mdin.get("ntr", 0)) == 1:
        if not args.ref:
            raise ValueError("ntr=1 needs -ref (reference coordinates)")
        reference = _read_rst7(args.ref)
        ref = np.asarray(reference.coordinates, dtype=float).reshape(-1, 3)
        # The nearest image of a reference position follows the box. Between chains that the file
        # holds in different images, that would change their distance.
        cell = box_vectors(reference.box if reference.box is not None else start.box)
        selected = _mask_indices(structure, str(mdin.get("restraintmask", "")))
        if selected:
            ref = joined(ref, cell, complex_edges(
                ref, cell, [(b.atom1.idx, b.atom2.idx) for b in structure.bonds], selected))
        n_posres = add_positional_restraints(system, structure, mdin, ref)
    nmr = []
    if int(mdin.get("nmropt", 0)) >= 1 and "DISANG" in mdin.files:
        disang = Path(mdin.files["DISANG"])
        disang = disang if disang.is_absolute() else Path(args.i).resolve().parent / disang
        nmr = parse_disang(disang.read_text())
        add_nmr_restraints(system, nmr)

    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton)
                       for i in range(system.getNumParticles())])
    frozen: List[int] = []
    if imin == 1 and int(mdin.get("ibelly", 0)) == 1:
        moving = set(_mask_indices(structure, str(mdin.get("bellymask", ""))))
        if not moving:
            raise ValueError(f"bellymask {mdin.get('bellymask')!r} selects no atom, so nothing would move")
        frozen = [i for i in range(natom) if i not in moving and masses[i] > 0]
        for i in frozen:
            system.setParticleMass(i, 0.0)

    plugin = None
    nonbonded_note = "OpenMM NonbondedForce"
    if args.nonbonded == "cupotential":
        if args.platform not in ("auto", "CUDA"):
            raise ValueError("cuPotential runs only on the CUDA platform")
        args.platform = "CUDA"
        if imin == 1:
            # cuPotential's energy and forces disagree on strongly clashing starting
            # structures, so L-BFGS stops after a few iterations (docs/validation.md,
            # 2026-11-28). Minimisation is cheap: use OpenMM's own nonbonded force.
            nonbonded_note = "OpenMM NonbondedForce (cuPotential is used for MD only, not minimisation)"
        else:
            plugin = apply_cupotential(system, args.ewald_tol)
            nonbonded_note = "cuPotential " + plugin

    temp0 = float(mdin.get("temp0", 300.0))
    ramp = temp0_schedule(mdin)
    dt = float(mdin.get("dt", 0.001))
    seed = _seed(int(mdin.get("ig", -1)))
    if imin == 1:
        integrator = mm.VerletIntegrator(0.001)
    else:
        t_now = ramp[2] if ramp else temp0
        integrator = mm.LangevinMiddleIntegrator(t_now * unit.kelvin,
                                                 float(mdin.get("gamma_ln", 1.0)) / unit.picosecond,
                                                 dt * unit.picosecond)
        integrator.setRandomNumberSeed(seed)
        if int(mdin.get("ntc", 1)) == 2:
            integrator.setConstraintTolerance(float(mdin.get("tol", 1e-5)))
    barostat = None
    if imin == 0 and int(mdin.get("ntp", 0)) == 1:
        barostat = mm.MonteCarloBarostat(float(mdin.get("pres0", 1.0)) * unit.bar, temp0 * unit.kelvin,
                                         int(mdin.get("mcbarint", 100)))
        barostat.setRandomNumberSeed(seed)
        system.addForce(barostat)

    context, platform, props = make_context(system, integrator, args.platform, args.precision, args.device)
    context.setPositions(xyz * ANG)
    out.line(f"| Platform {platform} {props}; nonbonded {nonbonded_note}; "
             f"PME ewaldErrorTolerance {args.ewald_tol:g}")
    out.line(f"| {n_posres} positionally restrained atoms; {len(nmr)} NMR restraints; "
             f"{len(frozen)} atoms fixed (ibelly)")
    out.line(f"Setting random seed to {seed}")
    out.line("")
    rep = Reporter(context, system, masses)
    try:
        if imin == 1:
            _minimize(args, mdin, context, rep, out, natom, t0, masses, frozen)
        else:
            _dynamics(args, mdin, context, integrator, barostat, rep, out, natom, t0, nmr)
        # the completion marker mdflow checks: written only after a successful run
        wall = time.time() - t_start
        out.line("")
        out.line(f"|  Master Total wall time: {wall:>12.0f}    seconds     {wall / 3600:.2f} hours")
    finally:
        out.close()


def _positions_A(context, wrap: bool) -> np.ndarray:
    from openmm import unit
    s = context.getState(getPositions=True, enforcePeriodicBox=wrap)
    return s.getPositions(asNumpy=True).value_in_unit(unit.nanometer) * 10.0


def _box(context) -> List[float]:
    from openmm import unit
    return _box_lengths_angles(context.getState().getPeriodicBoxVectors().value_in_unit(unit.nanometer))


def _minimize(args, mdin, context, rep, out, natom, t0, masses, frozen) -> None:
    import openmm as mm
    from openmm import unit
    maxcyc = int(mdin.get("maxcyc", 1))
    drms = float(mdin.get("drms", 1e-4))
    iterations = [0]

    class Count(mm.MinimizationReporter):
        def report(self, iteration, x, grad, args_):
            iterations[0] = iteration + 1
            return False

    out.line("   NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER")
    mm.LocalEnergyMinimizer.minimize(context, drms * KCAL / ANG, maxcyc, Count())
    state = context.getState(getEnergy=True, getForces=True)
    f = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer) * ANG / KCAL
    free = np.ones(natom, bool)
    free[list(frozen)] = False
    free &= masses > 0
    comp = f[free]
    rms = float(np.sqrt(np.mean(comp ** 2))) if comp.size else 0.0
    gidx = int(np.argmax(np.abs(f) * free[:, None])) // 3
    gmax = float(np.abs(f[gidx]).max()) if comp.size else 0.0
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / KCAL
    nstep = min(iterations[0], maxcyc)
    row = f"{nstep:>7d}  {energy:>14.4E}  {rms:>13.4E}  {gmax:>13.4E}     ATOM {gidx + 1:>8d}"
    out.line(row)
    out.line("")
    out.line("")
    out.line("                    FINAL RESULTS")
    out.line("")
    out.line("")
    out.line("")
    out.line("   NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER")
    out.line(row)
    e = rep.energies()
    out.line(f" RESTRAINT  = {e['restraint']:>14.4f}")
    if args.r:
        write_restart(args.r, _positions_A(context, False), None, _box(context), t0,
                      "mdflow OpenMM minimization", _ntxo(mdin))
    if args.inf:
        Path(args.inf).write_text(f" NSTEP = {nstep}  ENERGY = {energy:.4f}  RMS = {rms:.4E}  GMAX = {gmax:.4E}\n")


def _dynamics(args, mdin, context, integrator, barostat, rep, out, natom, t0, nmr) -> None:
    import openmm as mm
    from openmm import unit
    nstlim = int(mdin.get("nstlim", 1))
    dt = float(mdin.get("dt", 0.001))
    ntpr = int(mdin.get("ntpr", 50)) or nstlim
    ntwx = int(mdin.get("ntwx", 0)) if args.x else 0
    ntwr = int(mdin.get("ntwr", nstlim))
    ntwr = nstlim if ntwr <= 0 else ntwr
    wrap = int(mdin.get("iwrap", 0)) == 1
    ntxo = _ntxo(mdin)
    dump = dumpfreq(mdin) if nmr and "DUMPAVE" in mdin.files else None
    ramp = temp0_schedule(mdin)
    temp0 = float(mdin.get("temp0", 300.0))

    start = _read_rst7(args.c)
    if int(mdin.get("irest", 0)) == 1:
        if not start.hasvels:
            raise ValueError(f"irest=1 but {args.c} has no velocities")
        context.setVelocities(np.asarray(start.velocities, dtype=float).reshape(-1, 3) * ANG)
    else:
        tempi = float(mdin.get("tempi", 0.0))
        if tempi > 0:
            context.setVelocitiesToTemperature(tempi * unit.kelvin, integrator.getRandomNumberSeed())
        else:
            context.setVelocities(np.zeros((natom, 3)))
    context.applyConstraints(1e-6)
    context.applyVelocityConstraints(1e-6)

    traj = None
    if ntwx > 0:
        from parmed.amber import NetCDFTraj
        traj = NetCDFTraj.open_new(args.x, natom, box=True, crds=True, title="mdflow OpenMM")
    dumpfh = None
    if dump:
        dpath = Path(mdin.files["DUMPAVE"])
        dpath = dpath if dpath.is_absolute() else Path(args.i).resolve().parent / dpath
        dumpfh = open(dpath, "w")

    def temperature_at(step: int) -> float:
        if not ramp:
            return temp0
        i1, i2, v1, v2 = ramp
        if i2 <= i1:
            return v2
        frac = min(1.0, max(0.0, (step - i1) / (i2 - i1)))
        return v1 + (v2 - v1) * frac

    ramp_every = max(1, min(ntpr, 100)) if ramp else nstlim
    events = [x for x in (ntpr, ntwx, ntwr, dump or 0, ramp_every) if x and x > 0]
    sums: Dict[str, float] = {}
    nsum = 0
    step = 0
    t_md = time.time()
    while step < nstlim:
        nxt = min([((step // e) + 1) * e for e in events] + [nstlim])
        integrator.step(nxt - step)
        step = nxt
        if ramp:
            temp = temperature_at(step)
            integrator.setTemperature(temp * unit.kelvin)
            if barostat is not None:
                context.setParameter(mm.MonteCarloBarostat.Temperature(), temp)
        t_ps = t0 + step * dt
        if step % ntpr == 0 or step == nstlim:
            e = rep.energies()
            for line in energy_block(step, t_ps, e["temp"], e, e["volume"], e["density"]):
                out.line(line)
            for k in ("temp", "etot", "ektot", "eptot", "restraint", "volume", "density"):
                if e[k] is not None:
                    sums[k] = sums.get(k, 0.0) + e[k]
            nsum += 1
            if args.inf:
                Path(args.inf).write_text("\n".join(energy_block(step, t_ps, e["temp"], e, e["volume"],
                                                                 e["density"])) + "\n")
        if traj is not None and step % ntwx == 0:
            traj.add_time(t_ps)
            traj.add_coordinates(_positions_A(context, wrap))
            traj.add_box(_box(context))
            traj.flush() if hasattr(traj, "flush") else None
        if dumpfh is not None and step % dump == 0:
            dumpfh.write(f"{step:>10d}" + "".join(f"{v:>10.3f}" for v in
                                                   restraint_values(context, nmr)) + "\n")
            dumpfh.flush()
        if step % ntwr == 0 or step == nstlim:
            s = context.getState(getPositions=True, getVelocities=True)
            vel = s.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond) * 10.0
            write_restart(args.r, _positions_A(context, wrap), vel, _box(context), t_ps,
                          "mdflow OpenMM restart", ntxo)
    elapsed = time.time() - t_md
    if traj is not None:
        traj.close()
    if dumpfh is not None:
        dumpfh.close()
    if nsum:
        avg = {k: v / nsum for k, v in sums.items()}
        avg.setdefault("restraint", 0.0)
        out.line("")
        out.line(f"      A V E R A G E S   O V E R {nsum:>7d} S T E P S")
        out.line("")
        for line in energy_block(nstlim, t0 + nstlim * dt, avg["temp"], avg, avg.get("volume"),
                                 avg.get("density")):
            out.line(line)
    ns_day = (nstlim * dt / 1000.0) / (elapsed / 86400.0) if elapsed > 0 else 0.0
    out.line(f"|     ns/day = {ns_day:>10.2f}   seconds/ns = {86400.0 / ns_day if ns_day else 0.0:>10.2f}")


def restraint_values(context, nmr) -> List[float]:
    """Current restraint coordinates: Angstrom (minimum image) or degrees."""
    from openmm import unit
    from .amber_input import image_shifts
    s = context.getState(getPositions=True)
    xyz = s.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    box = s.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)

    def vec(a, b):
        d = xyz[b] - xyz[a]
        return d + image_shifts(d, box) @ box

    out = []
    for r in nmr:
        i = [a - 1 for a in r.iat]
        if r.kind == "distance":
            out.append(float(np.linalg.norm(vec(i[0], i[1])) * 10.0))
        else:
            u, v = vec(i[1], i[0]), vec(i[1], i[2])
            c = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
            out.append(math.degrees(math.acos(max(-1.0, min(1.0, c)))))
    return out


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="python -m mdflow.openmm_engine", allow_abbrev=False,
                                description="Run one AMBER-style mdflow segment with OpenMM.")
    p.add_argument("-O", action="store_true", help="overwrite outputs (pmemd -O)")
    p.add_argument("-i", required=True, help="mdin")
    p.add_argument("-o", required=True, help="mdout")
    p.add_argument("-p", required=True, help="parm7")
    p.add_argument("-c", required=True, help="starting coordinates (rst7)")
    p.add_argument("-ref", help="positional-restraint reference (rst7)")
    p.add_argument("-r", required=True, help="restart to write (NetCDF; ASCII when ntxo=1)")
    p.add_argument("-x", help="trajectory to write (NetCDF)")
    p.add_argument("-inf", help="mdinfo")
    p.add_argument("--platform", default="auto", choices=["auto", "CUDA", "OpenCL", "CPU", "Reference"])
    p.add_argument("--precision", default="mixed", choices=["single", "mixed", "double"])
    p.add_argument("--nonbonded", default="openmm", choices=["openmm", "cupotential"])
    p.add_argument("--ewald-tol", type=float, default=CUPOTENTIAL_EWALD_TOL)
    p.add_argument("--device", default=None, help="GPU DeviceIndex")
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = parser().parse_args(argv)
    try:
        run(args)
    except Exception as exc:
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        try:
            with open(args.o, "a") as fh:
                fh.write(f"\nERROR: {type(exc).__name__}: {exc}\n")
        except OSError:
            pass
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
