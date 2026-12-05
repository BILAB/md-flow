"""The OpenMM engine: input parsing, restraint energies and wiring.

Parsing and wiring tests need neither AMBER nor OpenMM. Tests that build OpenMM
forces are skipped when OpenMM is not importable (`pip install -e .[openmm]`)."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

from mdflow import render
from mdflow.amber_input import (NmrRestraint, dumpfreq, nmr_energy, parse_disang, parse_mdin,
                                temp0_schedule, unsupported_wt)

COMMON = dict(dt=0.002, cut=10.0, gamma_ln=2.0, barostat=2, ntpr=100, ntwx=100, ntwr=500,
              restraint_mask=":1-76 & !@H=", nmropt=1, disang="disang.rst", dumpfreq=100)


def test_rendered_templates_parse():
    nvt = parse_mdin(render.render("eq_nvt.in.j2", {**COMMON, "nstlim": 1000, "temp_init": 100.0,
                                                    "temp_final": 300.0, "restraint_wt": 10.0,
                                                    "dumpave": "md1_dist.dat", "ig": 7}))
    assert nvt.get("ntr") == 1 and nvt.get("restraintmask") == ":1-76 & !@H="
    assert nvt.get("restraint_wt") == 10.0 and nvt.get("ig") == 7 and nvt.get("ntb") == 1
    assert temp0_schedule(nvt) == (0, 1000, 100.0, 300.0)
    assert dumpfreq(nvt) == 100
    assert nvt.files == {"DISANG": "disang.rst", "DUMPAVE": "md1_dist.dat"}
    assert unsupported_wt(nvt) == []

    pr = parse_mdin(render.render("pr.in.j2", {**COMMON, "nstlim": 500, "irest": 1, "ntx": 5,
                                               "temp": 300.0, "tol": 1e-6, "dsum_tol": 1e-6,
                                               "dumpave": "md1_dist.dat", "ig": -1}))
    assert pr.get("ntp") == 1 and pr.get("ntb") == 2 and pr.get("tol") == 1e-6
    assert pr.ewald == {"dsum_tol": 1e-6}

    mn = parse_mdin(render.render("min1.in.j2", {"nmropt": 0, "maxcyc": 50, "ncyc": 25,
                                                 "nstlim": 50, "ntpr": 10, "ntwr": 50,
                                                 "ibelly": 1, "bellymask": ":WAT,Na+,Cl-",
                                                 "disang": "d", "dumpave": "x"}))
    assert mn.get("imin") == 1 and mn.get("bellymask") == ":WAT,Na+,Cl-" and mn.get("ibelly") == 1


def test_unknown_cntrl_key_is_rejected():
    with pytest.raises(ValueError, match="not supported"):
        parse_mdin("t\n &cntrl\n  imin=0, gbsa=1,\n /\n")


def test_disang_round_trip_and_scaling(tmp_path):
    from mdflow.restraints import scale_disang
    text = ("# a - b\n&rst\n   iat=873,3499,\n   r1=0.0, r2=0.5, r3=3.2, r4=8.0,\n"
            "   rk2=2.0, rk3=2.0,\n/\n# angle\n&rst\n   iat=1,2,3,\n"
            "   r1=0.0, r2=85.0, r3=135.0, r4=180.0,\n   rk2=20.0, rk3=20.0,\n/\n")
    rs = parse_disang(text)
    assert [r.iat for r in rs] == [[873, 3499], [1, 2, 3]]
    assert [r.kind for r in rs] == ["distance", "angle"]
    assert rs[0].r3 == 3.2 and rs[1].rk2 == 20.0
    half = parse_disang(scale_disang(text, 0.5))
    assert half[0].rk2 == 1.0 and half[1].rk3 == 10.0


def test_nmr_energy_is_continuous_and_amber_shaped():
    r = NmrRestraint([1, 2], r1=1.0, r2=2.0, r3=3.0, r4=4.0, rk2=2.0, rk3=5.0)
    assert nmr_energy(2.5, r) == 0.0
    assert nmr_energy(3.5, r) == pytest.approx(5.0 * 0.25)          # no 1/2
    assert nmr_energy(1.5, r) == pytest.approx(2.0 * 0.25)
    for edge in (1.0, 2.0, 3.0, 4.0):
        assert nmr_energy(edge - 1e-9, r) == pytest.approx(nmr_energy(edge + 1e-9, r), abs=1e-6)
    # linear tails continue the parabola's slope
    assert nmr_energy(5.0, r) - nmr_energy(4.0, r) == pytest.approx(2 * 5.0 * (4.0 - 3.0))
    assert nmr_energy(0.0, r) - nmr_energy(1.0, r) == pytest.approx(2 * 2.0 * (2.0 - 1.0))


def _cfg(tmp_path, md: str) -> dict:
    from mdflow.config import load_config
    y = tmp_path / "system.yaml"
    y.write_text("input: { pdb: x.pdb }\nmd:\n" + md)
    return load_config(y)


def test_engine_selection_and_config(tmp_path):
    from mdflow import equilibrate, minimize
    cfg = _cfg(tmp_path, "  engine: openmm\n  openmm: { platform: CPU, device_index: 1 }\n")
    argv = equilibrate._engine(cfg)
    assert argv[:3] == [sys.executable, "-m", "mdflow.openmm_engine"]
    assert argv[argv.index("--platform") + 1] == "CPU"
    assert argv[argv.index("--device") + 1] == "1"
    assert minimize._pmemd_mpi(cfg) == argv
    with pytest.raises(ValueError, match="md.openmm.platform"):
        _cfg(tmp_path, "  engine: openmm\n  openmm: { platform: Metal }\n")
    with pytest.raises(ValueError, match="cupotential"):
        _cfg(tmp_path, "  engine: openmm\n  openmm: { nonbonded: cupotential, platform: CPU }\n")
    with pytest.raises(ValueError, match="unknown key"):
        _cfg(tmp_path, "  engine: openmm\n  openmm: { platfrom: CPU }\n")


def test_preflight_checks_openmm_and_cupotential():
    from mdflow.sites.runner import _preflight
    site = {"ngpus": 1}
    text = _preflight(site, "equilibrate", "openmm", "production")
    assert "import openmm" in text and "pmemd" not in text and "nv_openmm_plugin" not in text
    assert "import nv_openmm_plugin" in _preflight(site, "equilibrate", "openmm", "production",
                                                     "cupotential")


def test_rst7_writer_keeps_time_and_velocities(tmp_path):
    pytest.importorskip("parmed")
    import parmed
    from mdflow.openmm_engine import write_rst7
    xyz = np.random.default_rng(1).random((5, 3)) * 30
    vel = np.random.default_rng(2).normal(size=(5, 3))
    write_rst7(str(tmp_path / "x.rst7"), xyz, vel, [30, 31, 32, 90, 90, 90], 123.456, "t")
    r = parmed.amber.Rst7.open(str(tmp_path / "x.rst7"))
    assert r.time == pytest.approx(123.456)
    assert np.allclose(np.asarray(r.coordinates).reshape(-1, 3), xyz, atol=1e-6)
    assert np.allclose(np.asarray(r.velocities).reshape(-1, 3), vel, atol=1e-5)
    assert list(r.box) == [30, 31, 32, 90, 90, 90]


def test_ncrst_writer_keeps_atoms_far_from_the_origin(tmp_path):
    pytest.importorskip("parmed")
    import parmed
    from mdflow.openmm_engine import write_ncrst
    xyz = np.array([[-1500.1234567, 12000.7654321, 0.5], [1.0, 2.0, 3.0]])
    vel = np.random.default_rng(2).normal(size=(2, 3))
    write_ncrst(str(tmp_path / "x.rst7"), xyz, vel, [30, 31, 32, 90, 90, 90], 123.456, "t")
    r = parmed.amber.Rst7.open(str(tmp_path / "x.rst7"))
    assert r.time == pytest.approx(123.456)
    assert np.allclose(np.asarray(r.coordinates).reshape(-1, 3), xyz, atol=1e-9)
    assert np.allclose(np.asarray(r.velocities).reshape(-1, 3), vel, atol=1e-9)
    assert np.allclose(r.box, [30, 31, 32, 90, 90, 90])


def test_ascii_rst7_writer_rejects_values_wider_than_the_field(tmp_path):
    from mdflow.openmm_engine import write_rst7
    box = [30, 30, 30, 90, 90, 90]
    for bad in (-1000.0, 10000.0):
        with pytest.raises(ValueError, match="ntxo=2"):
            write_rst7(str(tmp_path / "x.rst7"), np.array([[bad, 0.0, 0.0]]), None, box, 0.0, "t")
    assert not (tmp_path / "x.rst7").exists()
    write_rst7(str(tmp_path / "x.rst7"), np.array([[-999.5, 9999.5, 0.0]]), None, box, 0.0, "t")


def test_restart_format_follows_ntxo(tmp_path):
    pytest.importorskip("parmed")
    from mdflow.openmm_engine import _ntxo, write_restart
    xyz, box = np.zeros((2, 3)), [30, 30, 30, 90, 90, 90]
    for ntxo, magic in ((2, b"CDF"), (1, b"t\n ")):
        path = tmp_path / f"ntxo{ntxo}.rst7"
        write_restart(str(path), xyz, None, box, 0.0, "t", ntxo)
        assert path.read_bytes().startswith(magic)
    # pmemd's default (NetCDF) when the template leaves ntxo out; minimisation sets ntxo=1
    assert _ntxo(parse_mdin("t\n &cntrl\n  imin=0,\n /\n")) == 2
    assert _ntxo(parse_mdin(render.render("min2.in.j2", {"nmropt": 0, "maxcyc": 50, "ncyc": 25,
                                                         "nstlim": 50, "ntpr": 10, "ntwr": 50,
                                                         "disang": "d", "dumpave": "x"}))) == 1
    with pytest.raises(ValueError, match="ntxo=0"):
        _ntxo(parse_mdin("t\n &cntrl\n  imin=0, ntxo=0,\n /\n"))


def test_openmm_restraint_forces_match_amber_formula():
    mm = pytest.importorskip("openmm")
    from openmm import unit
    from mdflow.openmm_engine import NMR_GROUP, add_nmr_restraints
    dist = NmrRestraint([1, 2], r1=1.0, r2=2.0, r3=3.0, r4=4.0, rk2=2.0, rk3=5.0)
    ang = NmrRestraint([1, 2, 3], r1=0.0, r2=60.0, r3=90.0, r4=150.0, rk2=20.0, rk3=10.0)
    system = mm.System()
    for _ in range(3):
        system.addParticle(1.0)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(5, 0, 0), mm.Vec3(0, 5, 0), mm.Vec3(0, 0, 5))
    add_nmr_restraints(system, [dist, ang])
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    for d, theta in ((0.5, 30.0), (1.5, 75.0), (2.5, 100.0), (3.5, 120.0), (6.0, 170.0)):
        t = math.radians(theta)
        # atom 2 at origin; atom 1 along x at distance d (A); atom 3 at angle theta from atom 1
        pos = np.array([[d, 0, 0], [0, 0, 0], [math.cos(t), math.sin(t), 0]]) * 0.1 + 1.0
        ctx.setPositions(pos)
        e = ctx.getState(getEnergy=True, groups={NMR_GROUP}).getPotentialEnergy()
        rad = NmrRestraint(ang.iat, *(math.radians(x) for x in (ang.r1, ang.r2, ang.r3, ang.r4)),
                           ang.rk2, ang.rk3)
        want = nmr_energy(d, dist) + nmr_energy(t, rad)
        assert e.value_in_unit(unit.kilocalorie_per_mole) == pytest.approx(want, rel=1e-6, abs=1e-6)


def test_cupotential_missing_plugin_is_a_clear_error():
    mm = pytest.importorskip("openmm")
    from mdflow.openmm_engine import apply_cupotential
    try:
        import nv_openmm_plugin  # noqa: F401
        pytest.skip("nv_openmm_plugin is installed")
    except ImportError:
        pass
    with pytest.raises(RuntimeError, match="nv-openmm-plugin"):
        apply_cupotential(mm.System(), 5e-4)


def test_engine_cli_reports_errors_into_mdout(tmp_path):
    pytest.importorskip("openmm")
    from mdflow.completion import pmemd_finished
    from mdflow.openmm_engine import main
    (tmp_path / "x.in").write_text("t\n &cntrl\n  imin=0, ntt=1,\n /\n")
    rc = main(["-O", "-i", str(tmp_path / "x.in"), "-o", str(tmp_path / "x.out"),
               "-p", str(tmp_path / "missing.parm7"), "-c", str(tmp_path / "missing.rst7"),
               "-r", str(tmp_path / "x.rst7")])
    assert rc == 1
    assert "ERROR" in (tmp_path / "x.out").read_text()
    assert not pmemd_finished(Path(tmp_path / "x.out"))   # a failed run is never "finished"
