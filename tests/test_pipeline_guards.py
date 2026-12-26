"""Pure-Python regression tests for pipeline guards / helpers that the
auditor flagged as high-priority gap coverage. None of these touch AMBER /
GROMACS binaries."""
from __future__ import annotations

import json
import os
import sys
import textwrap
from pathlib import Path

import pytest
from example_files import mmpbsa_results


def _finished(d: Path, stem: str) -> None:
    (d / f"{stem}.out").write_text("...\n|  Total wall time:          37    seconds\n")
    (d / f"{stem}.rst7").write_text("RST")


def test_eq_done_requires_every_stage_finished(tmp_path: Path) -> None:
    """pmemd rewrites mdN.rst7 every ntwr steps while running, so a restart on
    disk is not a finished stage. Only a full set of .out files carrying the
    final timing block counts (an unfinished md4 used to be skipped this way)."""
    from mdflow.pipeline import _eq_done

    eq_dir = tmp_path / "c_eq"
    eq_dir.mkdir()
    _finished(eq_dir, "md1")
    (eq_dir / "md2.rst7").write_text("PARTIAL")        # running, no timing block yet
    assert _eq_done(eq_dir) is None                   # default recipe has 8 stages

    for i in range(2, 10):
        _finished(eq_dir, f"md{i}")
    assert _eq_done(eq_dir).name == "md9.rst7"

    (eq_dir / "md9.out").write_text("cut off before the timing block\n")
    assert _eq_done(eq_dir) is None
    (eq_dir / "md9.out").write_text("|  Master Total wall time:   669 seconds\n")   # MPI build
    assert _eq_done(eq_dir).name == "md9.rst7"
    (eq_dir / "md9.out").write_text("| Total time    5.17 (100.0% of ALL  )\n")      # sander, cut off
    assert _eq_done(eq_dir) is None
    (eq_dir / "md9.out").write_text("| Total time    5.17 (100.0% of ALL  )\n"
                                    "|           Run   done at 21:35:17.888  on 10/10/2026\n")  # sander
    assert _eq_done(eq_dir).name == "md9.rst7"
    (eq_dir / "md9.rst7").write_text("")              # killed while writing
    assert _eq_done(eq_dir) is None


def test_eq_done_follows_configured_stage_count(tmp_path: Path) -> None:
    from mdflow.pipeline import _eq_done
    eq_dir = tmp_path / "c_eq"
    eq_dir.mkdir()
    for i in (1, 2, 3):
        _finished(eq_dir, f"md{i}")
    cfg = {"md": {"equilibrate": {"npt_steps": [10, 10]}}}
    assert _eq_done(eq_dir, cfg).name == "md3.rst7"
    assert _eq_done(eq_dir) is None


def _eq_env(monkeypatch, equilibrate, ran):
    def fake_run(cmd, cwd):
        for flag in ("-p", "-c"):
            source = Path(cmd[cmd.index(flag) + 1])
            source = source if source.is_absolute() else Path(cwd) / source
            if not source.exists():
                source.write_text("synthetic input")
        stem = cmd[cmd.index("-o") + 1][:-4]
        ran.append((stem, Path(cmd[cmd.index("-c") + 1]).name))
        _finished(Path(cwd), stem)
    monkeypatch.setattr(equilibrate, "_run", fake_run)
    monkeypatch.setattr(equilibrate, "_engine", lambda *a: ["pmemd"])
    monkeypatch.setattr(equilibrate.rlib, "image_amber_restraints",
                        lambda parm, start, text, directory, stem, ref=None: (start, ref))
    monkeypatch.setattr(equilibrate.pdblib, "solute_residue_count", lambda p: 10)
    monkeypatch.setattr(equilibrate.pdblib, "check_solute_prefix", lambda *a: None)   # no real parm7
    monkeypatch.setattr(equilibrate.subprocess, "run", lambda *a, **k: None)


def test_equilibrate_resumes_at_first_unfinished_stage(tmp_path: Path, monkeypatch) -> None:
    from mdflow import config, equilibrate
    workdir, ran = tmp_path / "sys", []
    _eq_env(monkeypatch, equilibrate, ran)
    cfg = config._default_config()
    args = (cfg, workdir, tmp_path / "x.parm7", tmp_path / "min2.rst7", tmp_path / "c.cif")
    equilibrate.run_equilibrate(*args)
    c_eq = workdir / "c_eq"
    for i in range(4, 10):                              # killed during md4
        (c_eq / f"md{i}.out").unlink()
    (c_eq / "md4.rst7").write_text("PARTIAL")
    ran.clear()
    last = equilibrate.run_equilibrate(*args)
    assert [r[0] for r in ran] == [f"md{i}" for i in range(4, 10)]
    assert ran[0][1] == "md3.rst7"                    # md4 restarts from finished md3
    assert last.name == "md9.rst7"

    ran.clear()
    equilibrate.run_equilibrate(*args, force=True)
    assert [r[0] for r in ran][0] == "md1" and len(ran) == 9


def test_finished_stages_from_other_inputs_are_not_reused(tmp_path: Path, monkeypatch) -> None:
    """Outputs used to be reused whenever they existed, so stages run with the
    inputs from before the angle/DUMPFREQ change were accepted."""
    from mdflow import config, equilibrate
    workdir, ran = tmp_path / "sys", []
    _eq_env(monkeypatch, equilibrate, ran)
    cfg = config._default_config()
    args = (workdir, tmp_path / "x.parm7", tmp_path / "min2.rst7", tmp_path / "c.cif")
    equilibrate.run_equilibrate(cfg, *args)
    ran.clear()
    equilibrate.run_equilibrate(cfg, *args)            # same inputs: nothing reruns
    assert ran == []
    cfg["md"]["equilibrate"]["temp_final"] = 333.0
    with pytest.raises(RuntimeError, match="`mdflow run -c system.yaml --from equilibrate --to equilibrate --force`"):
        equilibrate.run_equilibrate(cfg, *args)
    equilibrate.run_equilibrate(cfg, *args, force=True)
    assert len(ran) == 9


def test_eq_done_missing_dir(tmp_path: Path) -> None:
    from mdflow.pipeline import _eq_done
    assert _eq_done(tmp_path / "nonexistent") is None


def test_pipeline_refuses_production_without_equilibrate(tmp_path: Path) -> None:
    """`--from production` with no c_eq output must raise an explanatory
    RuntimeError, not silently fall back to min2.rst7 (which would feed
    pmemd a velocity-less restart and corrupt the thermostat)."""
    from mdflow import pipeline

    # set up a workdir with a_top + b_min present but c_eq empty
    workdir = tmp_path / "system"
    a_top = workdir / "a_top"
    b_min = workdir / "b_min"
    a_top.mkdir(parents=True)
    b_min.mkdir(parents=True)
    (a_top / "complex.parm7").write_text("FAKE")
    (a_top / "complex.rst7").write_text("FAKE")
    (a_top / "complex.cif").write_text("FAKE")
    (b_min / "min2.rst7").write_text("FAKE")

    cfg = {
        "_root": str(workdir),
        "input": {"pdb": "complex.cif"},
        "md": {"production": {"total_steps": 100, "split_segments": 1,
                              "dt": 0.002, "cut": 10.0, "gamma_ln": 2.0,
                              "barostat": 2, "ntpr": 50, "ntwx": 50,
                              "ntwr": 50, "temp": 300.0,
                              "tol": 1e-6, "dsum_tol": 1e-6}},
        "restraints": {"distance": []},
    }
    with pytest.raises(RuntimeError, match="needs a finished"):
        pipeline.run_pipeline(cfg, workdir, from_stage="production",
                              to_stage="production")


def test_pipeline_refuses_minimize_without_prepare(tmp_path: Path) -> None:
    """`--from minimize` with no a_top output must raise, not silently feed
    a missing parm7/rst7 to pmemd (which produces an opaque error)."""
    from mdflow import pipeline

    workdir = tmp_path / "system"
    workdir.mkdir()
    cfg = {"_root": str(workdir), "input": {"pdb": "complex.cif"},
           "md": {"production": {"total_steps": 100, "split_segments": 1}},
           "restraints": {"distance": []}}
    with pytest.raises(RuntimeError, match="complex.parm7"):
        pipeline.run_pipeline(cfg, workdir, from_stage="minimize",
                              to_stage="minimize")


def test_normalize_ions_idempotent(tmp_path: Path) -> None:
    """Running _normalize_ions_and_water twice must be idempotent — the
    second call sees Na+/Cl-/WAT and should not corrupt them."""
    from mdflow.topology import _normalize_ions_and_water

    pdb = tmp_path / "test.pdb"
    pdb.write_text(textwrap.dedent("""\
        ATOM      1  NA   NA  X 100      10.000  20.000  30.000  1.00  0.00
        ATOM      2  CL   CL  X 101      11.000  21.000  31.000  1.00  0.00
        ATOM      3  Na   Na  X 102      12.000  22.000  32.000  1.00  0.00
        ATOM      4  Cl   Cl  X 103      13.000  23.000  33.000  1.00  0.00
        ATOM      5  O   SOL  X 200      40.000  40.000  40.000  1.00  0.00
        ATOM      6  O   HOH  X 201      41.000  41.000  41.000  1.00  0.00
        END
    """))
    _normalize_ions_and_water(pdb)
    once = pdb.read_text()
    assert "Na+" in once
    assert "Cl-" in once
    assert "WAT" in once
    assert "SOL" not in once
    assert "HOH" not in once

    _normalize_ions_and_water(pdb)
    twice = pdb.read_text()
    assert once == twice, "idempotency: 2nd pass must be a no-op"


def test_evict_amber_parmed_noop_without_amberhome(monkeypatch: pytest.MonkeyPatch) -> None:
    """When AMBERHOME is not set, _evict_amber_parmed must be a safe no-op."""
    from mdflow.topology import _evict_amber_parmed

    monkeypatch.delenv("AMBERHOME", raising=False)
    sys_path_before = list(sys.path)
    sys_modules_before = set(sys.modules.keys())

    _evict_amber_parmed()

    assert sys.path == sys_path_before
    # no modules added/removed by the call
    assert set(sys.modules.keys()) == sys_modules_before or \
           set(sys.modules.keys()).issuperset(sys_modules_before)


def test_evict_amber_parmed_strips_amberhome_paths(monkeypatch: pytest.MonkeyPatch) -> None:
    """With AMBERHOME set, any sys.path entry containing that path must be
    removed so a subsequent `import parmed` resolves to the conda copy."""
    from mdflow.topology import _evict_amber_parmed

    fake_amber = "/fake/amber/install"
    monkeypatch.setenv("AMBERHOME", fake_amber)
    sys.path.insert(0, f"{fake_amber}/lib/python3.11/site-packages")
    try:
        _evict_amber_parmed()
        assert all(fake_amber not in p for p in sys.path)
    finally:
        # cleanup just in case
        sys.path[:] = [p for p in sys.path if fake_amber not in p]


def test_merge_site_into_hpc_explicit_overrides_profile(tmp_path: Path) -> None:
    """`hpc.*` explicit fields must override values from the bundled site
    profile. None values must NOT override (so defaults can fall through)."""
    from mdflow.sites import merge_site_into_hpc

    cfg = {"hpc": {
        "site": "pbs",
        "queue": "myqueue",          # overrides profile's 'default'
        "walltime": None,            # None → keep profile's
        "ngpus": 2,                  # overrides profile's 1
    }}
    out = merge_site_into_hpc(cfg)
    assert out["hpc_resolved"]["queue"] == "myqueue"
    assert out["hpc_resolved"]["walltime"] == "08:00:00"   # from pbs.yaml
    assert out["hpc_resolved"]["ngpus"] == 2


def test_merge_site_into_hpc_site_file_precedes_site(tmp_path: Path) -> None:
    """`hpc.site_file` must take precedence over `hpc.site`."""
    from mdflow.sites import merge_site_into_hpc

    custom = tmp_path / "mine.yaml"
    custom.write_text("scheduler: pbs\nqueue: custom_queue\n")
    cfg = {"hpc": {"site": "local", "site_file": str(custom)}}
    out = merge_site_into_hpc(cfg)
    assert out["hpc_resolved"]["scheduler"] == "pbs"
    assert out["hpc_resolved"]["queue"] == "custom_queue"


def test_mmpbsa_mpi_invocation_caps_at_frames(monkeypatch) -> None:
    """MMPBSA.py.MPI raises 'Must have at least as many frames as processors'
    if rank > frame count. _mpi_invocation must cap accordingly."""
    from mdflow import mmpbsa
    from mdflow.mmpbsa import _mpi_invocation
    monkeypatch.setattr(mmpbsa, "_mpi_problem", lambda: None)

    os.environ["MDFLOW_MPI_NP"] = "16"
    try:
        # 5 frames → at most 5 ranks
        cmd = _mpi_invocation(max_ranks=5)
        idx = cmd.index("-np")
        assert int(cmd[idx + 1]) == 5

        # no cap → use env value
        cmd_uncapped = _mpi_invocation()
        idx = cmd_uncapped.index("-np")
        assert int(cmd_uncapped[idx + 1]) == 16
    finally:
        os.environ.pop("MDFLOW_MPI_NP", None)
    # without a working MPI version the serial MMPBSA.py runs instead
    monkeypatch.undo()
    monkeypatch.setattr(mmpbsa.shutil, "which", lambda b: "/x/MMPBSA.py" if b == "MMPBSA.py" else None)
    assert _mpi_invocation(max_ranks=5) == ["MMPBSA.py"]
    monkeypatch.setattr(mmpbsa.shutil, "which", lambda b: None)
    with pytest.raises(RuntimeError, match="MMPBSA.py"):
        _mpi_invocation()


@pytest.mark.parametrize("has_mpi4py", [True, False])
def test_mmpbsa_mpi_version_needs_mpi4py(tmp_path: Path, monkeypatch, capsys, has_mpi4py: bool) -> None:
    """The AmberTools of conda-forge has MMPBSA.py.MPI but not mpi4py."""
    from mdflow.mmpbsa import _mpi_invocation

    (tmp_path / "python").write_text("#!/bin/sh\n" + ("echo ranks 2\n" if has_mpi4py else "exit 1\n"))
    (tmp_path / "MMPBSA.py.MPI").write_text(f"#!{tmp_path}/python\n")
    (tmp_path / "MMPBSA.py").write_text("#!/bin/sh\n")
    (tmp_path / "mpirun").write_text('#!/bin/sh\nshift 2\nexec "$@"\n')
    for tool in tmp_path.iterdir():
        tool.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:/bin:/usr/bin")
    monkeypatch.setenv("MDFLOW_MPI_NP", "4")
    if has_mpi4py:
        assert _mpi_invocation() == ["mpirun", "-np", "4", "MMPBSA.py.MPI"]
    else:
        assert _mpi_invocation() == ["MMPBSA.py"]
        assert "mpi4py is missing" in capsys.readouterr().err


def test_cli_init_writes_runnable_skeleton(tmp_path: Path) -> None:
    """`mdflow init mysys` must produce a yaml that loads cleanly."""
    from click.testing import CliRunner
    from mdflow.cli import cli
    from mdflow.config import load_config

    runner = CliRunner()
    res = runner.invoke(cli, ["init", "demo", "-w", str(tmp_path)])
    assert res.exit_code == 0, res.output
    yaml_path = tmp_path / "demo" / "system.yaml"
    assert yaml_path.exists()
    cfg = load_config(yaml_path)
    assert cfg["input"]["pdb"] == "complex.cif"
    assert cfg["forcefield"]["protein"] == "ff19SB"
    assert cfg["mmpbsa"]["igb"] == 8
    # `input.ligand_resnames` was written here and documented as auto-detected, but nothing reads it
    assert "ligand_resnames" not in yaml_path.read_text()


def test_system_yaml_from_an_earlier_init_still_loads(tmp_path: Path) -> None:
    """Dropping `ligand_resnames` from the skeleton must not break the yaml files that
    earlier versions of `mdflow init` wrote (the key is accepted and ignored)."""
    from mdflow.config import load_config
    yml = tmp_path / "system.yaml"
    yml.write_text("input:\n  pdb: complex.cif\n  ligand_resnames: null\n")
    assert load_config(yml)["input"]["pdb"] == "complex.cif"


def test_mmpbsa_decomp_must_be_a_list(tmp_path: Path) -> None:
    import pytest
    from mdflow.config import load_config
    yml = tmp_path / "system.yaml"
    yml.write_text("input: { pdb: complex.cif }\nmmpbsa: { decomp: 2 }\n")
    with pytest.raises(ValueError, match="mmpbsa.decomp must be a list"):
        load_config(yml)


def test_cli_init_with_cofactor_sets_receptor_extra(tmp_path: Path) -> None:
    """`init --with-cofactor` must populate `mmpbsa.receptor_extra` so the
    user is not silently misled."""
    from click.testing import CliRunner
    from mdflow.cli import cli
    from mdflow.config import load_config

    runner = CliRunner()
    res = runner.invoke(cli, ["init", "kin", "--with-cofactor", "-w", str(tmp_path)])
    assert res.exit_code == 0, res.output
    cfg = load_config(tmp_path / "kin" / "system.yaml")
    assert "ATP" in cfg["mmpbsa"]["receptor_extra"]
    assert "MG" in cfg["mmpbsa"]["receptor_extra"]
    assert "ATP.prep" in cfg["forcefield"]["custom_prep"]


def _prod_cfg(n_seg: int):
    from mdflow import config
    cfg = config._default_config()
    cfg["md"]["production"]["split_segments"] = n_seg
    cfg["md"]["production"]["total_steps"] = 1200
    return cfg


def _fake_pmemd_and_cpptraj(monkeypatch, production, ran):
    def fake_run(cmd, cwd):
        cwd = Path(cwd)
        if cmd[0] == "cpptraj":
            ran.append(("cpptraj", (cwd / "concat.cpptraj.in").read_text()))
            (cwd / "md.nc.part").write_text("JOINED")
            return
        stem = cmd[cmd.index("-o") + 1][:-4]
        ran.append((stem, Path(cmd[cmd.index("-c") + 1]).name))
        _finished(cwd, stem)
        (cwd / f"{stem}.nc").write_text("NC")
    monkeypatch.setattr(production, "_run", fake_run)
    monkeypatch.setattr(production, "_engine", lambda *a: ["pmemd"])
    # These order/routing controls use text placeholders; native trajectory
    # validation has real positive/negative controls in test_review_fixes.
    from mdflow.completion import stage_finished
    monkeypatch.setattr(production, "_validate_segment", lambda d, s, p: stage_finished(d, s))
    monkeypatch.setattr(production, "production_complete", lambda d, cfg:
                        all(stage_finished(d, s) for s in production.prod_stems(cfg)) and (d / "md.nc").is_file())
    monkeypatch.setattr(production, "_joined_times", lambda *a: None)
    def fake_cpptraj(executable, directory, commands, stem):
        (directory / f"{stem}.in").write_text("\n".join(commands + ["run", "quit"]))
        fake_run(["cpptraj"], directory)
    monkeypatch.setattr("mdflow.analysis.run_cpptraj", fake_cpptraj)


def test_production_joins_segments_in_segment_order(tmp_path: Path, monkeypatch) -> None:
    """Sorting md*.nc as strings puts md10 before md2; with 12 segments the joined
    trajectory was out of time order and the 'last' restart was md9."""
    from mdflow import production, pipeline
    ran = []
    _fake_pmemd_and_cpptraj(monkeypatch, production, ran)
    monkeypatch.setattr(production.shutil, "which", lambda name: "/bin/" + name)
    cfg = _prod_cfg(12)
    last = production.run_production(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "md8.rst7")
    assert last.name == "md12.rst7"
    script = [r for r in ran if r[0] == "cpptraj"][0][1]
    order = [l.split()[1] for l in script.splitlines() if l.startswith("trajin")]
    assert order == [f"md{i}.nc" for i in range(1, 13)]
    d_pr = tmp_path / "f_pr"
    assert pipeline._prod_rst(d_pr, cfg).name == "md12.rst7"
    assert pipeline._prod_traj(d_pr, cfg).name == "md.nc"


def test_production_resumes_and_partial_is_not_complete(tmp_path: Path, monkeypatch) -> None:
    from mdflow import production, pipeline
    cfg = _prod_cfg(12)
    ran = []
    _fake_pmemd_and_cpptraj(monkeypatch, production, ran)
    monkeypatch.setattr(production.shutil, "which", lambda name: "/bin/" + name)
    (tmp_path / "x.parm7").write_text("synthetic topology")
    (tmp_path / "md8.rst7").write_text("synthetic start")
    production.run_production(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "md8.rst7")
    d_pr = tmp_path / "f_pr"
    for i in range(6, 13):                             # killed during md6
        (d_pr / f"md{i}.out").unlink()
    (d_pr / "md.nc").unlink()
    (d_pr / "md6.rst7").write_text("PARTIAL")
    assert not pipeline._prod_complete(d_pr, cfg)       # old check: any md*.nc => done
    assert pipeline._prod_traj(d_pr, cfg) is None
    ran.clear()
    production.run_production(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "md8.rst7")
    pmemd = [r for r in ran if r[0] != "cpptraj"]
    assert [r[0] for r in pmemd] == [f"md{i}" for i in range(6, 13)]
    assert pmemd[0][1] == "md5.rst7"
    assert pipeline._prod_complete(d_pr, cfg)


def test_production_without_cpptraj_stops(tmp_path: Path, monkeypatch) -> None:
    """Without cpptraj the old code exposed only the LAST segment as md.nc."""
    from mdflow import production
    ran = []
    _fake_pmemd_and_cpptraj(monkeypatch, production, ran)
    monkeypatch.setattr(production.shutil, "which", lambda name: None)
    with pytest.raises(RuntimeError, match="cpptraj"):
        production.run_production(_prod_cfg(3), tmp_path, tmp_path / "x.parm7", tmp_path / "eq.rst7")
    assert not (tmp_path / "f_pr" / "md.nc").exists()


def test_status_does_not_count_zero_byte_production(tmp_path: Path) -> None:
    from mdflow import pipeline
    d_pr = tmp_path / "f_pr"
    d_pr.mkdir()
    (d_pr / "md.nc").write_text("")
    (d_pr / "md.rst7").write_text("")
    assert pipeline.status(tmp_path, _prod_cfg(1))["production"] is False


def test_run_tleap_fails_on_leap_errors(tmp_path: Path, monkeypatch) -> None:
    """tleap exits 0 when it cannot type an atom and leaves an empty parm7."""
    import subprocess
    from mdflow import topology
    out = "Could not find type\nExiting LEaP: Errors = 1; Warnings = 0; Notes = 0.\n"
    monkeypatch.setattr(topology.subprocess, "run",
                        lambda *a, **k: subprocess.CompletedProcess(a, 0, stdout=out))
    with pytest.raises(RuntimeError, match="Errors = 1"):
        topology._run_tleap("leap2.in", tmp_path)
    ok = "Exiting LEaP: Errors = 0; Warnings = 2; Notes = 1.\n"
    monkeypatch.setattr(topology.subprocess, "run",
                        lambda *a, **k: subprocess.CompletedProcess(a, 0, stdout=ok))
    topology._run_tleap("leap2.in", tmp_path)


def _fake_top(charges, resnames, box=(25.0, 25.0, 25.0)):
    import types
    atoms = [types.SimpleNamespace(charge=q, mass=18.0) for q in charges]
    residues = [types.SimpleNamespace(name=n, atoms=[None]) for n in resnames]
    return types.SimpleNamespace(atoms=atoms, residues=residues, box=list(box) + [90, 90, 90])


def test_final_topology_check(tmp_path: Path, monkeypatch) -> None:
    import sys, types
    from parmed import unit
    from mdflow import config, topology
    cfg = config._default_config()
    parm = tmp_path / "final.parm7"
    parm.write_text("x")
    fake = types.ModuleType("parmed")
    fake.unit = unit
    monkeypatch.setattr(topology, "_evict_amber_parmed", lambda: None)
    monkeypatch.setitem(sys.modules, "parmed", fake)

    fake.load_file = lambda *a: _fake_top([0.5, -0.5], ["ALA", "WAT", "Na+", "Cl-"])
    assert topology._check_final_topology(parm, parm, cfg)["Na+"] == 1
    fake.load_file = lambda *a: _fake_top([1.0, 0.0], ["ALA", "WAT"])          # genion skipped
    with pytest.raises(RuntimeError, match="not neutral"):
        topology._check_final_topology(parm, parm, cfg)
    fake.load_file = lambda *a: _fake_top([0.0], ["ALA", "WAT"])               # neutral, no salt
    with pytest.raises(RuntimeError, match=r"ion_concentration.*requires 1 added Na\+/Cl- pairs"):
        topology._check_final_topology(parm, parm, cfg)
    parm.write_text("")
    with pytest.raises(RuntimeError, match="missing or empty"):
        topology._check_final_topology(parm, parm, cfg)


def test_final_topology_checks_declared_disulfides(tmp_path: Path, monkeypatch) -> None:
    import sys, types
    from parmed import unit
    from mdflow import config, topology
    cfg = config._default_config()
    parm = tmp_path / "final.parm7"
    parm.write_text("x")
    fake = types.ModuleType("parmed")
    fake.unit = unit
    monkeypatch.setattr(topology, "_evict_amber_parmed", lambda: None)
    monkeypatch.setitem(sys.modules, "parmed", fake)

    def top(sg_distance, bonded):
        t = _fake_top([0.5, -0.5], ["CYX", "CYX", "Na+", "Cl-"])
        s1, s2 = types.SimpleNamespace(name="SG", idx=0), types.SimpleNamespace(name="SG", idx=1)
        t.bonds = [types.SimpleNamespace(atom1=s1, atom2=s2)] if bonded else []
        t.coordinates = [[0.0, 0.0, 0.0], [sg_distance, 0.0, 0.0]]
        return t
    fake.load_file = lambda *a: top(2.05, True)
    assert topology._check_final_topology(parm, parm, cfg, n_disulfides=1)["disulfides"] == 1
    for t in (top(2.05, False), top(4.0, True)):          # bond missing / joins distant sulfurs
        fake.load_file = lambda *a, t=t: t
        with pytest.raises(RuntimeError, match="S-S bond"):
            topology._check_final_topology(parm, parm, cfg, n_disulfides=1)


def test_failed_prepare_leaves_no_complex_parm7(tmp_path: Path, monkeypatch) -> None:
    """The first tleap used to write complex.parm7 (solvated, no ions); a later
    failure left it behind and the next run skipped prepare on its presence."""
    import sys, types
    from mdflow import config, topology
    root = tmp_path / "sys"
    root.mkdir()
    (root / "in.pdb").write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00\nEND\n")
    cfg = config._default_config()
    cfg["input"]["pdb"] = "in.pdb"
    cfg["_root"] = str(root)

    def fake_tleap(script, cwd):
        for ext in ("parm7", "rst7", "pdb"):
            (Path(cwd) / f"solvated.{ext}").write_text("x")
    fake = types.ModuleType("parmed")
    fake.load_file = lambda *a: types.SimpleNamespace(save=lambda *a, **k: Path(a[0]).write_text("x"))
    monkeypatch.setitem(sys.modules, "parmed", fake)
    monkeypatch.setattr(topology, "_evict_amber_parmed", lambda: None)
    monkeypatch.setattr(topology, "_run_tleap", fake_tleap)
    monkeypatch.setattr(topology, "_close_box", lambda top: None)
    monkeypatch.setattr(topology, "_gmx_exec", lambda: (_ for _ in ()).throw(RuntimeError("no gmx")))
    with pytest.raises(RuntimeError, match="no gmx"):
        topology.prepare_topology(cfg, root)
    assert not (root / "a_top" / "complex.parm7").exists()


def _write_cfg(tmp_path: Path, hpc_yaml: str) -> Path:
    (tmp_path / "complex.cif").write_text("x")
    p = tmp_path / "system.yaml"
    p.write_text("input:\n  pdb: complex.cif\nhpc:\n" + textwrap.indent(hpc_yaml, "  "))
    return p


def test_site_profile_beats_defaults_but_not_explicit_values(tmp_path: Path) -> None:
    """load_config merges package defaults (scheduler: pbs, ncpus: 16) into hpc
    before the site profile is read; the old merge let those defaults overwrite
    the profile, so `site: local` rendered a PBS script and submit called qsub."""
    from mdflow import config
    from mdflow.sites import merge_site_into_hpc
    for site, sched, ncpus in (("local", "local", 4), ("uge", "uge", 16), ("pbs", "pbs", 16)):
        cfg = config.load_config(_write_cfg(tmp_path, f"site: {site}\n"))
        r = merge_site_into_hpc(cfg)["hpc_resolved"]
        assert (r["scheduler"], r["ncpus"]) == (sched, ncpus), site
    cfg = config.load_config(_write_cfg(tmp_path, "site: local\nncpus: 8\nwalltime: '01:00:00'\n"))
    r = merge_site_into_hpc(cfg)["hpc_resolved"]
    assert (r["scheduler"], r["ncpus"], r["walltime"]) == ("local", 8, "01:00:00")


def test_site_file_relative_to_system_yaml(tmp_path: Path, monkeypatch) -> None:
    from mdflow import config
    from mdflow.sites import merge_site_into_hpc
    (tmp_path / "profiles").mkdir()
    (tmp_path / "profiles" / "ours.yaml").write_text("scheduler: uge\nncpus: 12\n")
    monkeypatch.chdir("/")
    cfg = config.load_config(_write_cfg(tmp_path, "site_file: profiles/ours.yaml\n"))
    assert merge_site_into_hpc(cfg)["hpc_resolved"]["ncpus"] == 12


def test_submit_script_passes_workdir(tmp_path: Path) -> None:
    from mdflow.sites.runner import render_submit_script
    for sched in ("pbs", "uge", "local"):
        txt = render_submit_script({"scheduler": sched, "ncpus": 1, "ngpus": 0}, tmp_path / "run dir",
                                   tmp_path / "system.yaml")
        assert f"-w '{tmp_path / 'run dir'}'" in txt, sched


def test_custom_forcefield_files(tmp_path: Path, monkeypatch) -> None:
    """A missing custom_prep/frcmod was skipped silently (tleap then failed or
    built without it), and an entry already inside a_top/ raised SameFileError."""
    from mdflow import config, topology
    root = tmp_path / "sys"
    (root / "a_top").mkdir(parents=True)
    (root / "in.pdb").write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00\nEND\n")
    cfg = config._default_config()
    cfg["input"]["pdb"] = "in.pdb"
    cfg["_root"] = str(root)
    stop = RuntimeError("stop after copying")
    monkeypatch.setattr(topology, "_run_tleap", lambda *a: (_ for _ in ()).throw(stop))

    cfg["forcefield"]["custom_prep"] = ["LIG.prep"]
    with pytest.raises(FileNotFoundError, match="LIG.prep"):
        topology.prepare_topology(cfg, root)

    (root / "a_top" / "LIG.prep").write_text("prep")
    cfg["forcefield"]["custom_prep"] = ["a_top/LIG.prep"]
    with pytest.raises(RuntimeError, match="stop after copying"):
        topology.prepare_topology(cfg, root)


def test_minimisation_report_flags_maxcyc(tmp_path: Path) -> None:
    """A minimisation that stops at maxcyc (RMS ~1, GMAX 58-119) used to go on to
    the equilibration without a word; the report now says so."""
    from mdflow import minimize
    block = ("                    FINAL RESULTS\n\n\n\n"
             "   NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER\n"
             "    {n}      -2.1951E+05     {rms}     4.6112E+01     CG        992\n")
    (tmp_path / "min1.out").write_text(block.format(n=137, rms="9.1000E-05"))
    (tmp_path / "min2.out").write_text(block.format(n=200, rms="1.1600E+00"))
    s = minimize._report(tmp_path, {"min1": 200, "min2": 200})
    assert s["min1"]["stopped_at_maxcyc"] is False
    assert s["min2"]["stopped_at_maxcyc"] is True and s["min2"]["rms"] == 1.16
    assert (tmp_path / "min_summary.json").is_file()


def test_misspelt_config_keys_are_rejected(tmp_path: Path) -> None:
    """`totl_steps: 1` used to be merged in and ignored; production then ran the
    default 5,500,000 steps."""
    from mdflow import config
    (tmp_path / "complex.cif").write_text("x")
    p = tmp_path / "system.yaml"
    p.write_text("input: {pdb: complex.cif}\nmd:\n  production: {totl_steps: 1}\n")
    with pytest.raises(ValueError, match=r"md\.production\.totl_steps \(did you mean 'total_steps'\?\)"):
        config.load_config(p)
    p.write_text("input: {pdb: complex.cif}\nrestraints:\n  distance:\n"
                 "    - {atoms: [':1@CA', ':2@CA'], r3: 4.0, rk: 5.0}\n")
    with pytest.raises(ValueError, match=r"restraints\.distance\[0\]\.rk"):
        config.load_config(p)
    p.write_text("input: {pdb: complex.cif}\nmd:\n  equilibrate: {dumpfreq: 500, keep_trajectories: true}\n"
                 "hpc: {site: local, extra_env: {A: b}}\n")
    assert config.load_config(p)["md"]["equilibrate"]["dumpfreq"] == 500
    for ex in ("1ubq_protein", "trypsin_benzamidine"):
        config.load_config(Path(__file__).resolve().parents[1] / "examples" / ex / "system.yaml")


def test_prepare_is_not_reused_after_inputs_change(tmp_path: Path) -> None:
    """complex.parm7 alone made prepare skip, so a changed forcefield, salt or
    input structure silently kept the old topology."""
    import json
    from mdflow import config, pipeline, topology
    (tmp_path / "complex.cif").write_text("structure v1")
    p = tmp_path / "system.yaml"
    p.write_text("input: {pdb: complex.cif}\n")
    cfg = config.load_config(p)
    a_top = tmp_path / "a_top"
    a_top.mkdir()
    for f in ("complex.parm7", "complex.rst7"):
        (a_top / f).write_text("x")
    (a_top / "prepare_summary.json").write_text(json.dumps({"built_from": topology.prepare_fingerprint(cfg)}))
    pipeline.run_pipeline(cfg, tmp_path, from_stage="prepare", to_stage="prepare")   # unchanged: reused

    cfg["solvent"]["ion_concentration"] = 0.1
    with pytest.raises(RuntimeError, match="solvent"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="prepare", to_stage="prepare")
    cfg = config.load_config(p)
    (tmp_path / "complex.cif").write_text("structure v2")
    with pytest.raises(RuntimeError, match="input_sha256"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="prepare", to_stage="prepare")


def _fake_md_env(tmp_path: Path, monkeypatch, restraints: bool):
    """Workdir with a_top, fake pmemd/ambpdb/parmed; returns (cfg, ran)."""
    import sys, types, json
    from mdflow import config, minimize, equilibrate, restrained, production, topology
    (tmp_path / "complex.cif").write_text("x")
    y = "input: {pdb: complex.cif}\nmd:\n  rest_pr: {total_steps: 200, split_segments: 2}\n" \
        "  pre_pr: {scale: [1.0, 0.1], steps_per_rung: 100}\n" \
        "  production: {total_steps: 200, split_segments: 1}\n  gate: {enabled: false}\n"
    if restraints:
        y += "restraints:\n  distance:\n    - {atoms: [':1@CA', ':2@CA'], r3: 4.0, k: 10.0}\n" \
             "    - {atoms: [':1@CA', ':2@CB'], r3: 3.0, k: 5.0}\n"
    (tmp_path / "system.yaml").write_text(y)
    cfg = config.load_config(tmp_path / "system.yaml")
    a_top = tmp_path / "a_top"
    a_top.mkdir()
    for f in ("complex.parm7", "complex.rst7"):
        (a_top / f).write_text("x")
    (a_top / "prepare_summary.json").write_text(json.dumps({"built_from": topology.prepare_fingerprint(cfg)}))
    ran = []

    def fake_run(cmd, cwd):
        stem = cmd[cmd.index("-o") + 1][:-4]
        ran.append((Path(cwd).name, stem, Path(cmd[cmd.index("-c") + 1]).name))
        _finished(Path(cwd), stem)
        (Path(cwd) / f"{stem}.nc").write_text("NC")
    for mod in (minimize, equilibrate, restrained, production):
        monkeypatch.setattr(mod, "_run", fake_run)
    for mod in (equilibrate, production):
        monkeypatch.setattr(mod, "_engine", lambda *a: ["pmemd"])
    monkeypatch.setattr(minimize, "_pmemd_mpi", lambda *a: ["pmemd"])
    monkeypatch.setattr(minimize.rlib, "image_amber_restraints",
                        lambda parm, start, text, directory, stem, ref=None: (start, ref))
    monkeypatch.setattr(equilibrate.pdblib, "solute_residue_count", lambda p: 2)
    monkeypatch.setattr(equilibrate.pdblib, "check_solute_prefix", lambda *a: None)   # no real parm7
    monkeypatch.setattr(minimize.subprocess, "run", lambda *a, **k: None)
    monkeypatch.setattr(equilibrate.subprocess, "run", lambda *a, **k: None)

    class _Atom:
        def __init__(self, name, i):
            self.name, self.residue = name, type("R", (), {"idx": i})()
    fake = types.ModuleType("parmed")
    fake.load_file = lambda *a, **k: type("P", (), {"atoms": [_Atom("CA", 0), _Atom("CA", 1), _Atom("CB", 1)]})()
    monkeypatch.setitem(sys.modules, "parmed", fake)
    monkeypatch.setattr("mdflow.topology._evict_amber_parmed", lambda: None)
    from mdflow.completion import stage_finished
    monkeypatch.setattr(production, "_validate_segment", lambda d, s, p: stage_finished(d, s))
    monkeypatch.setattr(production, "production_complete", lambda d, cfg:
                        all(stage_finished(d, s) for s in production.prod_stems(cfg)) and (d / "md.nc").is_file())
    return cfg, ran


def test_default_procedure_chains_rest_pr_and_pre_pr(tmp_path: Path, monkeypatch) -> None:
    """S1: eq -> rest_pr -> pre_pr -> production, each from the previous restart;
    pre_pr scales every force constant by the rung's factor."""
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    firsts = {}
    for d, stem, start in ran:
        firsts.setdefault(d, (stem, start))
    assert firsts["d_rest_pr"] == ("md1", "md9.rst7")          # from the end of c_eq
    assert firsts["e_pre_pr"] == ("md1", "md2.rst7")           # from the end of rest_pr
    assert firsts["f_pr"] == ("md", "md2.rst7")                # from the last rung
    pre = tmp_path / "e_pre_pr"
    assert "rk2=10, rk3=10" in (pre / "dist1.rst").read_text()
    assert "rk2=1, rk3=1" in (pre / "dist2.rst").read_text()    # 10 x 0.1
    assert "rk2=0.5, rk3=0.5" in (pre / "dist2.rst").read_text()  # 5 x 0.1, ratio kept
    assert "DISANG=dist2.rst" in (pre / "md2.in").read_text()
    assert "DUMPAVE=md1_dist.dat" in (tmp_path / "d_rest_pr" / "md1.in").read_text()
    st = pipeline.status(tmp_path, cfg)
    assert st["rest_pr"] is True and st["pre_pr"] is True and st["production"] is True


def test_no_restraints_skips_rest_pr_and_pre_pr(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    out = pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    assert out["rest_pr"].startswith("skipped") and out["pre_pr"].startswith("skipped")
    assert [r for r in ran if r[0] == "f_pr"][0][2] == "md9.rst7"
    assert pipeline.status(tmp_path, cfg)["rest_pr"].startswith("skipped")


def test_mmpbsa_results_of_another_method_are_not_reused(tmp_path: Path, monkeypatch) -> None:
    from mdflow import mmpbsa, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    e_mm = tmp_path / "g_mmpbsa"
    e_mm.mkdir()
    (e_mm / "RESULTS_MMPBSA.dat").write_text(mmpbsa_results())
    for d in ("PER_RESIDUE", "PAIRWISE"):
        (e_mm / f"DECOMP_MMPBSA_{d}.dat").write_text("x")
    monkeypatch.setattr(mmpbsa, "run_mmpbsa", lambda *a, **k: {"results": "rerun"})
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (10, False))
    assert pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")["mmpbsa"].endswith("RESULTS_MMPBSA.dat")
    cfg["mmpbsa"]["method"] = "pb"
    with pytest.raises(RuntimeError, match="another method.*`mdflow run -c system.yaml --from mmpbsa --to mmpbsa --force`"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")
    assert pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa", force=True)["mmpbsa"] == {"results": "rerun"}


def test_from_stage_requires_finished_previous_stage(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="equilibrate")
    with pytest.raises(RuntimeError, match="needs a finished rest_pr"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="production", to_stage="production")


def test_later_stages_inherit_the_equilibration_temperature(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    cfg["md"]["equilibrate"]["temp_final"] = 333.0
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="pre_pr")
    for f in ("d_rest_pr/md1.in", "e_pre_pr/md2.in"):
        assert "temp0=333.0" in (tmp_path / f).read_text(), f


def test_production_is_unrestrained_by_default_and_inherits_temperature(tmp_path: Path, monkeypatch) -> None:
    """Production used to apply the configured restraints at full strength, and
    kept its own 300 K when the equilibration targeted another temperature."""
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    cfg["md"]["equilibrate"]["temp_final"] = 310.0
    cfg["md"]["production"].update(total_steps=200, split_segments=1)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    txt = (tmp_path / "f_pr" / "md.in").read_text()
    assert "nmropt=0" in txt and "DISANG" not in txt
    assert "temp0=310.0" in txt
    assert "DUMPAVE=md3_dist.dat" in (tmp_path / "c_eq" / "md3.in").read_text()
    cfg["md"]["production"]["restraints"] = True
    pipeline.run_pipeline(cfg, tmp_path, from_stage="production", to_stage="production", force=True)
    assert "nmropt=1" in (tmp_path / "f_pr" / "md.in").read_text()


def test_replicas_share_a_top_and_run_in_their_own_dirs(tmp_path: Path, monkeypatch) -> None:
    """S1: replicas run independent minimize/equilibrate/... from one topology."""
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    cfg["replicas"] = 2
    out = pipeline.run_replicas(cfg, tmp_path, from_stage="prepare", to_stage="equilibrate")
    assert set(out) == {"prepare", "rep01", "rep02"}
    assert {d for d, _, _ in ran} == {"b_min", "c_eq"}
    assert (tmp_path / "rep01" / "c_eq" / "md9.out").is_file()
    assert (tmp_path / "rep02" / "c_eq" / "md9.out").is_file()
    assert not (tmp_path / ".prepare.lock").exists() and not (tmp_path / "a_top" / ".prepare.lock").exists()
    st = pipeline.status_replicas(tmp_path, cfg)
    assert st["rep02"]["equilibrate"] is True and st["rep02"]["production"] is False
    ran.clear()
    pipeline.run_replicas(cfg, tmp_path, from_stage="minimize", to_stage="equilibrate", replica=2,
                          force=True)
    assert len(ran) == 11 and all(True for _ in ran)          # 2 min + 9 eq, replica 2 only
    with pytest.raises(ValueError, match="outside 1..2"):
        pipeline.run_replicas(cfg, tmp_path, from_stage="minimize", to_stage="minimize", replica=3)


def test_submit_renders_one_script_per_replica(tmp_path: Path) -> None:
    from mdflow.sites.runner import render_submit_script
    txt = render_submit_script({"scheduler": "pbs"}, tmp_path, tmp_path / "system.yaml",
                               jobname="x_r02", replica=2)
    assert "--replica 2" in txt


def test_seeds_differ_per_replica_and_are_recorded(tmp_path: Path, monkeypatch) -> None:
    import json
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    cfg["replicas"] = 2
    cfg["md"]["seed"] = 7
    pipeline.run_replicas(cfg, tmp_path, from_stage="prepare", to_stage="rest_pr")
    ig = {r: (tmp_path / r / "c_eq" / "md1.in").read_text() for r in ("rep01", "rep02")}
    assert "ig=101008" in ig["rep01"].replace(" ", "")
    assert "ig=201008" in ig["rep02"].replace(" ", "")
    recs = [json.loads(l) for l in (tmp_path / "rep02" / "d_rest_pr" / "run_record.jsonl").read_text().splitlines()]
    assert [r["stem"] for r in recs] == ["md1", "md2"]
    assert recs[0]["ig"] == 7 + 200000 + 2000 + 1 and recs[0]["seed_used"] == recs[0]["ig"]
    assert recs[0]["sha256"]["disang.rst"] and recs[0]["sha256"]["parm7"]
    assert (tmp_path / "rep01" / "b_min" / "run_record.jsonl").is_file()


def test_mmpbsa_uses_every_production_frame_by_default(tmp_path: Path, monkeypatch) -> None:
    """The old default 21..220 read only the first ~11 ns of a 200 ns production."""
    from mdflow import config, mmpbsa
    pdb = tmp_path / "complex.pdb"
    pdb.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
                   "TER\nHETATM    2  C1  LIG B   1       3.000   0.000   0.000  1.00  0.00           C\nEND\n")
    cfg = config._default_config()
    import parmed
    monkeypatch.setattr(mmpbsa, "load_topology", lambda path: parmed.load_file(str(pdb)))
    (tmp_path / "x.parm7").write_text("synthetic topology")
    cfg["mmpbsa"]["decomp"] = [2]
    monkeypatch.setattr(mmpbsa, "_run", lambda cmd, cwd: (Path(cwd) / "RESULTS_MMPBSA_PER_RESIDUE.dat")
                        .write_text(mmpbsa_results()))
    monkeypatch.setattr(mmpbsa, "_mpi_invocation", lambda **k: ["MMPBSA.py.MPI"])
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (4000, False))
    mmpbsa.run_mmpbsa(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "md.nc", pdb)
    txt = (tmp_path / "g_mmpbsa" / "mmpbsa_per_residue.in").read_text()
    assert "startframe=1, endframe=4000" in txt
    assert mmpbsa.frame_range({"startframe": 21, "endframe": 220, "interval": 1}, 4000) == (21, 220, 1)
    # the endframe is the last frame read: MMPBSA.py counts (end - start) / interval + 1 frames
    # without rounding, and its GB pass stops when that is not a whole number
    assert mmpbsa.frame_range({"startframe": 1, "endframe": 100, "interval": 10}, 100) == (1, 91, 10)
    assert mmpbsa.frame_range({"startframe": 1, "endframe": None, "interval": 3}, 80) == (1, 79, 3)
    assert mmpbsa.frame_range({"startframe": 5, "endframe": None, "interval": 3}, 80) == (5, 80, 3)
    with pytest.raises(ValueError, match="do not fit"):
        mmpbsa.frame_range({"startframe": 1, "endframe": 5000, "interval": 1}, 4000)


def test_stage_not_reused_after_previous_stage_was_redone(tmp_path: Path, monkeypatch) -> None:
    """Redoing equilibrate with --force left rest_pr's finished segments in place,
    and their .in had not changed, so they were reused from the old start."""
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="rest_pr")
    pipeline.run_pipeline(cfg, tmp_path, from_stage="equilibrate", to_stage="equilibrate", force=True)
    (tmp_path / "c_eq" / "md9.rst7").write_text("NEW COORDINATES")
    with pytest.raises(RuntimeError, match="starting-coordinate hash.*md9.rst7.*--from rest_pr --to rest_pr --force"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="rest_pr", to_stage="rest_pr")
    pipeline.run_pipeline(cfg, tmp_path, from_stage="rest_pr", to_stage="rest_pr", force=True)


def _gate_unit(tmp_path: Path, monkeypatch, *, mask=":1-2 & !@H=", t_end=300.0,
               printed_density=1.02, trace_cols=2, frames=100, rmsd=0.5, charge=0.0):
    """A finished-looking c_eq with controllable defects; cpptraj/NetCDF/parmed faked.
    `printed_density`: the density printed in every md*.out (a number, or a list for md2..md9);
    the gate does not judge it."""
    import sys, types
    from mdflow import config, gate
    cfg = config._default_config()
    cfg["restraints"]["distance"] = [{"atoms": [":1@CA", ":2@CA"]}, {"atoms": [":1@CA", ":2@CB"]}]
    a_top = tmp_path / "a_top"
    a_top.mkdir()
    (a_top / "complex.cif").write_text("x")
    c_eq = tmp_path / "c_eq"
    c_eq.mkdir()
    (c_eq / "md1.in").write_text(f"  ntr=1, restraintmask='{mask}', restraint_wt=10.0,\n")
    (c_eq / "disang.rst").write_text("&rst\n/\n&rst\n/\n")
    block = (" NSTEP =      500   TIME(PS) =       1.000  TEMP(K) =   {t:.2f}  PRESS =     0.0\n"
             "                                                    Density    =         {r:.4f}\n"
             "      A V E R A G E S   O V E R       5 S T E P S\n"
             " NSTEP =      500   TIME(PS) =       1.000  TEMP(K) =   {t:.2f}  PRESS =     0.0\n"
             "                                                    Density    =         {r:.4f}\n"
             "      R M S  F L U C T U A T I O N S\n")
    printed = printed_density if isinstance(printed_density, list) else [printed_density] * 8
    for i in range(1, 10):
        (c_eq / f"md{i}.out").write_text(block.format(t=t_end, r=printed[max(i - 2, 0)]))
        (c_eq / f"md{i}_dist.dat").write_text("  0" + " 3.0" * trace_cols + "\n" if trace_cols else "")
    monkeypatch.setattr(gate.pdblib, "solute_residue_count", lambda p: 2)
    monkeypatch.setattr(gate, "ca_rmsd", lambda *a: (rmsd, ":1-2@CA"))
    monkeypatch.setattr(gate, "nc_frames", lambda paths: frames)
    fake = types.ModuleType("parmed")
    fake.load_file = lambda *a: types.SimpleNamespace(atoms=[types.SimpleNamespace(charge=charge)])
    monkeypatch.setitem(sys.modules, "parmed", fake)
    monkeypatch.setattr("mdflow.topology._evict_amber_parmed", lambda: None)
    return cfg, a_top


def test_gate_accepts_a_sound_equilibration(tmp_path: Path, monkeypatch) -> None:
    from mdflow import gate
    cfg, a_top = _gate_unit(tmp_path, monkeypatch)
    rep = gate.run_gate(cfg, tmp_path, a_top)
    assert rep["passed"], rep
    assert (tmp_path / "c_eq" / "gate.json").is_file()


def test_gate_rejects_each_known_defect(tmp_path: Path, monkeypatch) -> None:
    """Each defect seen in real runs must fail its own criterion: the :1-325
    mask, a frozen card (TEMP ~0), a drifting solute, a non-neutral topology, a
    restraint trace that was never written, and trajectories that were deleted."""
    from mdflow import gate
    cases = {"mask": dict(mask=":1-325 & !@H="), "temp": dict(t_end=0.0),
             "drift": dict(rmsd=3.1), "charge": dict(charge=1.0),
             "restraints": dict(trace_cols=0), "frames": dict(frames=10)}
    for crit, defect in cases.items():
        d = tmp_path / crit
        d.mkdir()
        cfg, a_top = _gate_unit(d, monkeypatch, **defect)
        rep = gate.run_gate(cfg, d, a_top)
        failed = [k for k, v in rep["criteria"].items() if v["pass"] is False]
        assert failed == [crit], (crit, failed)


def test_pipeline_stops_before_rest_pr_when_the_gate_rejects(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline, gate
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    cfg["md"]["gate"]["enabled"] = True
    monkeypatch.setattr(gate, "run_gate", lambda *a: {"passed": False, "criteria": {"temp": {"pass": False}}})
    with pytest.raises(RuntimeError, match="gate rejected .* \\(temp\\)"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    assert not (tmp_path / "d_rest_pr").exists() or not any((tmp_path / "d_rest_pr").glob("*.out"))


def test_mmpbsa_pb_method(tmp_path: Path, monkeypatch) -> None:
    """MM/PBSA ran GB only; PB is now selectable and the result must show it."""
    from mdflow import config, mmpbsa
    pdb = tmp_path / "complex.pdb"
    pdb.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
                   "TER\nHETATM    2  C1  LIG B   1       3.000   0.000   0.000  1.00  0.00           C\nEND\n")
    cfg = config._default_config()
    import parmed
    monkeypatch.setattr(mmpbsa, "load_topology", lambda path: parmed.load_file(str(pdb)))
    (tmp_path / "x.parm7").write_text("synthetic topology")
    cfg["mmpbsa"].update(decomp=[2], method="pb")
    calls = []

    def fake_run(cmd, cwd):
        calls.append(cmd)
        (Path(cwd) / "RESULTS_MMPBSA_PER_RESIDUE.dat").write_text(result_text)
    monkeypatch.setattr(mmpbsa, "_run", fake_run)
    monkeypatch.setattr(mmpbsa, "_mpi_invocation", lambda **k: ["MMPBSA.py.MPI"])
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (10, False))
    result_text = mmpbsa_results("pb")
    out = mmpbsa.run_mmpbsa(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "md.nc", pdb)
    txt = (tmp_path / "g_mmpbsa" / "mmpbsa_per_residue.in").read_text()
    assert "&pb" in txt and "&gb" not in txt
    assert "indi=1.0, exdi=80.0, istrng=0.15" in txt and "fillratio=4.0" in txt
    assert calls[0][calls[0].index("--radii") + 1] == "mbondi"
    assert out["method"] == "pb"
    result_text = mmpbsa_results()                 # PB requested, GB came out
    with pytest.raises(RuntimeError, match="POISSON BOLTZMANN"):
        mmpbsa.run_mmpbsa(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "md.nc", pdb)


def test_schedulers_and_preflight(tmp_path: Path) -> None:
    """TORQUE and SLURM are supported, an unknown scheduler is an error (it used to
    render a PBS script and run it with bash), and the preflight asks only for what
    the submitted run uses (a CPU-only site no longer needs pmemd.cuda)."""
    from mdflow.sites.runner import SUBMIT_COMMAND, render_submit_script
    cfg_p = tmp_path / "system.yaml"
    t = render_submit_script({"scheduler": "torque", "ncpus": 32, "ngpus": 1}, tmp_path, cfg_p)
    assert "#PBS -l nodes=1:ppn=32:gpus=1" in t and "select=" not in t
    s = render_submit_script({"scheduler": "slurm", "ncpus": 8, "ngpus": 2, "queue": "gpu"},
                             tmp_path, cfg_p, replica=3)
    assert "#SBATCH --gres=gpu:2" in s and "#SBATCH --partition=gpu" in s and "--replica 3" in s
    assert SUBMIT_COMMAND["slurm"] == "sbatch" and SUBMIT_COMMAND["torque"] == "qsub"
    u = render_submit_script({"scheduler": "uge", "ncpus": 1, "ngpus": 0,
                              "uge_resources": ["mem_free=4G"]}, tmp_path, cfg_p)
    assert "#$ -l mem_free=4G" in u
    with pytest.raises(ValueError, match="not supported"):
        render_submit_script({"scheduler": "lsf"}, tmp_path, cfg_p)
    for bad in ("a\nqdel all", "../x", "1run"):
        with pytest.raises(ValueError, match="job name"):
            render_submit_script({"scheduler": "pbs"}, tmp_path, cfg_p, jobname=bad)
    cpu = render_submit_script({"scheduler": "pbs", "ngpus": 0}, tmp_path, cfg_p, stages="equilibrate")
    assert "pmemd.MPI" in cpu and "pmemd.cuda" not in cpu and "gmx" not in cpu.split("export GMX")[0]
    assert "export MDFLOW_FORCE_CPU=1" in cpu      # so equilibrate takes the pmemd.MPI path the preflight checked
    gpu = render_submit_script({"scheduler": "pbs"}, tmp_path, cfg_p)
    assert "pmemd.cuda_SPFP" in gpu and "ambermd.org" in gpu and "command -v tleap" in gpu
    assert "command -v pmemd.MPI" in gpu          # minimize runs pmemd.MPI even on a GPU site
    assert "MDFLOW_FORCE_CPU" not in gpu
    # tools the stages call outside the engine: minimize and equilibrate write PDBs with
    # ambpdb, the gate and the production join use cpptraj, minimize starts pmemd.MPI with mpirun
    for tool in ("ambpdb", "cpptraj", "mpirun"):
        assert f"command -v {tool}" in gpu and f"command -v {tool}" in cpu, tool
    prod = render_submit_script({"scheduler": "pbs"}, tmp_path, cfg_p, stages="production")
    assert "command -v cpptraj" in prod and "command -v ambpdb" not in prod
    only_mm = render_submit_script({"scheduler": "pbs"}, tmp_path, cfg_p, stages="mmpbsa")
    assert "command -v cpptraj" in only_mm and "command -v ambpdb" not in only_mm
    sd = render_submit_script({"scheduler": "pbs"}, tmp_path, cfg_p, engine="sander")
    assert "command -v sander.MPI" in sd and "pmemd" not in sd.split("export GMX")[0]


def test_engine_selection_and_missing_pmemd(monkeypatch) -> None:
    """pmemd is not part of AmberTools: a missing pmemd is an error naming where to get it,
    and sander runs only when md.engine asks for it."""
    from mdflow import equilibrate, minimize
    have = set()
    monkeypatch.setattr(equilibrate.shutil, "which", lambda b: f"/x/{b}" if b in have else None)
    monkeypatch.setattr(minimize.shutil, "which", lambda b: f"/x/{b}" if b in have else None)
    monkeypatch.delenv("MDFLOW_FORCE_CPU", raising=False)
    monkeypatch.setenv("MDFLOW_MPI_NP", "4")
    sander = {"md": {"engine": "sander"}}
    with pytest.raises(RuntimeError, match="ambermd.org"):
        equilibrate._engine({})
    with pytest.raises(RuntimeError, match="ambermd.org"):
        minimize._pmemd_mpi({})
    have |= {"sander"}
    assert equilibrate._engine(sander) == ["sander"]
    assert minimize._pmemd_mpi(sander) == ["sander"]
    have |= {"sander.MPI", "mpirun", "pmemd.cuda", "pmemd.MPI"}
    assert equilibrate._engine(sander) == ["mpirun", "-np", "4", "sander.MPI"]
    assert equilibrate._engine({}) == ["pmemd.cuda"]
    assert minimize._pmemd_mpi({}) == ["mpirun", "-np", "4", "pmemd.MPI"]
    monkeypatch.setenv("MDFLOW_FORCE_CPU", "1")
    assert equilibrate._engine({}) == ["mpirun", "-np", "4", "pmemd.MPI"]


def test_engine_and_mmpbsa_method_are_validated_at_load(tmp_path: Path) -> None:
    """A typo in md.engine used to run pmemd, and one in mmpbsa.method surfaced only
    when MM/PBSA started, after the whole production."""
    from mdflow import config
    for body, key in (("md: {engine: Sander}", "md.engine"), ("mmpbsa: {method: PB}", "mmpbsa.method")):
        (tmp_path / "s.yaml").write_text(f"input: {{pdb: x.cif}}\n{body}\n")
        with pytest.raises(ValueError, match=key):
            config.load_config(tmp_path / "s.yaml")
    (tmp_path / "s.yaml").write_text("input: {pdb: x.cif}\nmd: {engine: sander}\nmmpbsa: {method: pb}\n")
    cfg = config.load_config(tmp_path / "s.yaml")
    assert cfg["md"]["engine"] == "sander" and cfg["mmpbsa"]["method"] == "pb"


def test_amber_parmed_eviction_spares_a_conda_ambertools_env(tmp_path: Path, monkeypatch) -> None:
    """conda-forge AmberTools sets AMBERHOME to the environment itself; evicting it
    removed the env's site-packages and `import parmed` failed in prepare."""
    from mdflow import topology
    before = list(sys.path)
    monkeypatch.setenv("AMBERHOME", sys.prefix)
    topology._evict_amber_parmed()
    assert sys.path == before
    amber = tmp_path / "amber"
    (amber / "lib").mkdir(parents=True)
    monkeypatch.setenv("AMBERHOME", str(amber))
    monkeypatch.setattr(sys, "path", before + [str(amber / "lib"), str(tmp_path / "amberish")])
    topology._evict_amber_parmed()
    assert str(amber / "lib") not in sys.path and str(tmp_path / "amberish") in sys.path
    assert all(p in sys.path for p in before)


def test_mmpbsa_rerun_rebuilds_the_stripped_topologies(tmp_path: Path, monkeypatch) -> None:
    """ante-MMPBSA.py refuses to overwrite complex/receptor/ligand.parm7, so a second
    run (--force, or GB then PB with other radii) failed on the first one's files."""
    from mdflow import config, mmpbsa
    pdb = tmp_path / "complex.pdb"
    pdb.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
                   "TER\nHETATM    2  C1  LIG B   1       3.000   0.000   0.000  1.00  0.00           C\nEND\n")
    cfg = config._default_config()
    import parmed
    monkeypatch.setattr(mmpbsa, "load_topology", lambda path: parmed.load_file(str(pdb)))
    (tmp_path / "x.parm7").write_text("synthetic topology")
    cfg["mmpbsa"]["decomp"] = [2]

    def fake_run(cmd, cwd):
        if cmd[0] == "ante-MMPBSA.py":
            outs = [cmd[i + 1] for i, a in enumerate(cmd) if a in ("-c", "-l", "-r")]
            if any((Path(cwd) / o).exists() for o in outs):
                raise RuntimeError("FileExists: not overwriting")
            for o in outs:
                (Path(cwd) / o).write_text(cmd[cmd.index("--radii") + 1])
        else:
            (Path(cwd) / "RESULTS_MMPBSA_PER_RESIDUE.dat").write_text(
                mmpbsa_results(cfg["mmpbsa"]["method"]))
    monkeypatch.setattr(mmpbsa, "_run", fake_run)
    monkeypatch.setattr(mmpbsa, "_mpi_invocation", lambda **k: ["MMPBSA.py"])
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (10, False))
    mmpbsa.run_mmpbsa(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "md.nc", pdb)
    cfg["mmpbsa"]["method"] = "pb"
    mmpbsa.run_mmpbsa(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "md.nc", pdb)
    assert (tmp_path / "g_mmpbsa" / "complex.parm7").read_text() == "mbondi"   # PB radii, not GB's


def test_interrupted_mmpbsa_rerun_is_not_taken_as_finished(tmp_path: Path, monkeypatch) -> None:
    """A PB --force run killed in the pairwise pass left GB's RESULTS_MMPBSA.dat next to
    PB per-residue files, and the next GB run took that mix as finished."""
    from mdflow import mmpbsa, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    monkeypatch.setattr(mmpbsa.pdblib, "derive_mmpbsa_masks",
                        lambda *a, **k: {"receptor_mask": ":1", "ligand_mask": ":2"})
    monkeypatch.setattr(mmpbsa, "load_topology", lambda path: None)
    monkeypatch.setattr(mmpbsa, "_mpi_invocation", lambda **k: ["MMPBSA.py"])
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (10, False))
    passes = []

    def fake_run(cmd, cwd):
        if cmd[0] == "ante-MMPBSA.py":
            return
        out = cmd[cmd.index("-o") + 1]
        passes.append(out)
        if cfg["mmpbsa"]["method"] == "pb" and "PAIRWISE" in out:
            raise RuntimeError("killed")
        (Path(cwd) / out).write_text(mmpbsa_results(cfg["mmpbsa"]["method"]))
        (Path(cwd) / cmd[cmd.index("-do") + 1]).write_text("x")
    monkeypatch.setattr(mmpbsa, "_run", fake_run)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")              # GB finishes
    cfg["mmpbsa"]["method"] = "pb"
    with pytest.raises(RuntimeError, match="killed"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa", force=True)
    assert pipeline.status(tmp_path, cfg)["mmpbsa"] is False
    cfg["mmpbsa"]["method"] = "gb"
    passes.clear()
    pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")
    assert passes == ["RESULTS_MMPBSA_PER_RESIDUE.dat", "RESULTS_MMPBSA_PAIRWISE.dat"]


def test_mmpbsa_rerun_removes_a_decomposition_that_is_no_longer_requested(tmp_path: Path, monkeypatch) -> None:
    """GB with decomp [2, 4], then PB --force with decomp [2], left GB's pairwise
    files next to the PB results."""
    from mdflow import mmpbsa, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    monkeypatch.setattr(mmpbsa.pdblib, "derive_mmpbsa_masks",
                        lambda *a, **k: {"receptor_mask": ":1", "ligand_mask": ":2"})
    monkeypatch.setattr(mmpbsa, "load_topology", lambda path: None)
    monkeypatch.setattr(mmpbsa, "_mpi_invocation", lambda **k: ["MMPBSA.py"])
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (10, False))

    def fake_run(cmd, cwd):
        if cmd[0] == "ante-MMPBSA.py":
            return
        header = "POISSON BOLTZMANN" if cfg["mmpbsa"]["method"] == "pb" else "GENERALIZED BORN"
        (Path(cwd) / cmd[cmd.index("-o") + 1]).write_text(mmpbsa_results(cfg["mmpbsa"]["method"]))
        (Path(cwd) / cmd[cmd.index("-do") + 1]).write_text(header)
    monkeypatch.setattr(mmpbsa, "_run", fake_run)
    cfg["mmpbsa"]["decomp"] = [2, 4]
    pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")              # GB, both passes
    e_mm = tmp_path / "g_mmpbsa"
    assert (e_mm / "DECOMP_MMPBSA_PAIRWISE.dat").read_text() == "GENERALIZED BORN"
    cfg["mmpbsa"]["method"] = "pb"
    cfg["mmpbsa"]["decomp"] = [2]
    pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa", force=True)
    assert (e_mm / "DECOMP_MMPBSA_PER_RESIDUE.dat").read_text() == "POISSON BOLTZMANN"
    assert not (e_mm / "RESULTS_MMPBSA_PAIRWISE.dat").exists()
    assert not (e_mm / "DECOMP_MMPBSA_PAIRWISE.dat").exists()


def test_mmpbsa_uses_prepared_pdb_layout_not_a_regrouped_cif(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline, mmpbsa
    cfg, _ = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    reference = tmp_path / "a_top" / "complex_orig.pdb"
    reference.write_text("Original LEaP residue order")
    seen = []
    def fake_mmpbsa(cfg, workdir, parm, traj, source):
        seen.append(source)
        return {"results": "synthetic"}
    monkeypatch.setattr(mmpbsa, "run_mmpbsa", fake_mmpbsa)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")
    assert seen == [reference]


def test_nvt_heating_ramp_is_active_without_restraints(tmp_path: Path, monkeypatch) -> None:
    """The &wt TEMP0 ramp is read only with nmropt >= 1; with nmropt=0 the thermostat
    went to its final target at step 0. DISANG and the DUMPAVE trace need restraints."""
    from mdflow import pipeline
    for restraints in (False, True):
        work = tmp_path / f"r{int(restraints)}"
        work.mkdir()
        cfg, ran = _fake_md_env(work, monkeypatch, restraints=restraints)
        pipeline.run_pipeline(cfg, work, from_stage="minimize", to_stage="equilibrate")
        text = (work / "c_eq" / "md1.in").read_text()
        assert "nmropt=1" in text and "TYPE='TEMP0'" in text
        assert ("DISANG=" in text) is restraints
        assert ("DUMPFREQ" in text) is restraints
        assert "TYPE='END'" in text


def test_minimize_stage1_ibelly_follows_the_config(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    cfg["md"]["minimize"]["stage1"]["ibelly"] = 0
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="minimize")
    assert "ibelly=0" in (tmp_path / "b_min" / "min1.in").read_text()


def test_custom_forcefield_files_with_one_name_are_rejected(tmp_path: Path, monkeypatch) -> None:
    """Custom files are copied into a_top/ by name; two files with one name used to
    overwrite each other and the second was loaded twice."""
    from mdflow import config, topology
    root = tmp_path / "sys"
    for d in ("a", "b"):
        (root / d).mkdir(parents=True)
        (root / d / "frcmod.lig").write_text(d)
    (root / "in.pdb").write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00\nEND\n")
    cfg = config._default_config()
    cfg["input"]["pdb"] = "in.pdb"
    cfg["_root"] = str(root)
    cfg["forcefield"]["custom_frcmod"] = ["a/frcmod.lig", "b/frcmod.lig"]
    stop = RuntimeError("stop after copying")
    monkeypatch.setattr(topology, "_run_tleap", lambda *a: (_ for _ in ()).throw(stop))
    with pytest.raises(ValueError, match="share the name 'frcmod.lig'"):
        topology.prepare_topology(cfg, root)
    cfg["forcefield"]["custom_frcmod"] = ["a/frcmod.lig", "a/frcmod.lig"]     # the same file twice is fine
    with pytest.raises(RuntimeError, match="stop after copying"):
        topology.prepare_topology(cfg, root)


def test_mmpbsa_results_are_not_reused_after_their_inputs_change(tmp_path: Path, monkeypatch) -> None:
    """Only a GB/PB switch was caught; other settings or a redone production gave
    the old numbers back."""
    import json
    from mdflow import mmpbsa, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    e_mm = tmp_path / "g_mmpbsa"
    e_mm.mkdir()
    (e_mm / "RESULTS_MMPBSA.dat").write_text(mmpbsa_results())
    for d in ("PER_RESIDUE", "PAIRWISE"):
        (e_mm / f"DECOMP_MMPBSA_{d}.dat").write_text("x")
    monkeypatch.setattr(mmpbsa, "run_mmpbsa", lambda *a, **k: {"results": "rerun"})
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (10, False))
    traj = pipeline._prod_traj(tmp_path / "f_pr", cfg)
    parm = tmp_path / "a_top" / "complex.parm7"
    # results without a record (written before it was kept) are reused as before
    assert pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")["mmpbsa"].endswith("RESULTS_MMPBSA.dat")
    (e_mm / "mmpbsa_inputs.json").write_text(json.dumps(mmpbsa.inputs_fingerprint(cfg, parm, traj)))
    assert pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")["mmpbsa"].endswith("RESULTS_MMPBSA.dat")
    cfg["mmpbsa"]["interval"] = 2
    with pytest.raises(RuntimeError, match="other mmpbsa"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")
    cfg["mmpbsa"]["interval"] = 1
    traj.write_text("NC redone, longer")                  # a production that was run again
    with pytest.raises(RuntimeError, match="other trajectory"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa")
    assert pipeline.run_pipeline(cfg, tmp_path, from_stage="mmpbsa", force=True)["mmpbsa"] == {"results": "rerun"}


def _write_parm_labels(path: Path, names: list[str]) -> Path:
    """The RESIDUE_LABEL block of an Amber parm7 (20 four-character fields per line)."""
    rows = ["".join(f"{n:<4s}" for n in names[i:i + 20]) for i in range(0, len(names), 20)]
    path.write_text("%FLAG TITLE\n%FORMAT(20a4)\nx\n%FLAG RESIDUE_LABEL\n%FORMAT(20a4)\n"
                    + "\n".join(rows) + "\n%FLAG RESIDUE_POINTER\n%FORMAT(10I8)\n       1\n")
    return path


def test_equilibrate_rejects_a_salt_ion_inside_the_solute_range(tmp_path: Path, monkeypatch) -> None:
    """Input `ALA x9, CL, LIG`: the input count skips the chloride (10 solute residues) but
    tleap keeps the order, so `:1-10` covered the ion and left the ligand unrestrained while
    the gate re-derived the same count and passed."""
    from mdflow import config, equilibrate
    from mdflow import pdb as pdblib
    real = pdblib.check_solute_prefix
    _eq_env(monkeypatch, equilibrate, [])
    monkeypatch.setattr(equilibrate.pdblib, "check_solute_prefix", real)
    parm = _write_parm_labels(tmp_path / "x.parm7", ["ALA"] * 9 + ["Cl-", "LIG", "Na+", "WAT", "WAT"])
    with pytest.raises(ValueError, match=r"residue 10 \(Cl-\).*after the ligand"):
        equilibrate.run_equilibrate(config._default_config(), tmp_path / "sys", parm,
                                    tmp_path / "min2.rst7", tmp_path / "c.cif")
    # the order that is right: solute first, then the salt ions and the water
    ok = _write_parm_labels(tmp_path / "ok.parm7", ["ALA"] * 9 + ["LIG", "Cl-", "Na+", "WAT", "WAT"])
    equilibrate.run_equilibrate(config._default_config(), tmp_path / "sys", ok,
                                tmp_path / "min2.rst7", tmp_path / "c.cif")


def test_gate_says_why_the_rmsd_is_missing(tmp_path: Path, monkeypatch) -> None:
    """Without cpptraj the drift criterion failed under the plain label 'drift'."""
    from mdflow import gate
    cfg, a_top = _gate_unit(tmp_path, monkeypatch, rmsd=None)
    rep = gate.run_gate(cfg, tmp_path, a_top)
    assert rep["criteria"]["drift"]["pass"] is False
    assert "cpptraj" in rep["criteria"]["drift"]["note"]


def test_gate_does_not_judge_the_density(tmp_path: Path, monkeypatch) -> None:
    """The gate has no density criterion: the first NPT stages compress the box (0.8992 g/cm3 in
    a run that an earlier gate stopped on it), and a printed density is one sample at the default
    ntpr. Every other criterion is still measured."""
    from mdflow import gate
    shown = [0.8992, 0.9310, 0.9492, 1.0181, 1.0348, 1.0409, 1.0447, 1.0462]
    cfg, a_top = _gate_unit(tmp_path, monkeypatch, printed_density=shown)
    rep = gate.run_gate(cfg, tmp_path, a_top)
    assert rep["passed"], rep["criteria"]
    assert sorted(rep["criteria"]) == ["charge", "drift", "frames", "mask", "restraints", "temp"]
    assert "density" not in (tmp_path / "c_eq" / "gate.json").read_text()
    assert not [k for k in cfg["md"]["gate"] if k.startswith("density")]


def test_a_run_that_the_gate_stopped_resumes_without_redoing_the_equilibration(
        tmp_path: Path, monkeypatch) -> None:
    """After a stop, the same command re-checks the gate and goes on to rest_pr; min and eq
    are kept (the runs stopped on the density had a sound equilibration)."""
    from mdflow import gate, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    cfg["md"]["gate"]["enabled"] = True
    monkeypatch.setattr(gate, "run_gate", lambda *a: {"passed": False, "criteria": {"temp": {"pass": False}}})
    with pytest.raises(RuntimeError, match=r"gate rejected .* \(temp\)"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    n_eq = sum(1 for r in ran if r[0] == "c_eq")
    assert n_eq > 0 and not any(r[0] == "d_rest_pr" for r in ran)
    monkeypatch.setattr(gate, "run_gate", lambda *a: {"passed": True, "criteria": {}})
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    assert sum(1 for r in ran if r[0] == "c_eq") == n_eq             # eq was not run again
    assert any(r[0] == "d_rest_pr" for r in ran)


def _events(rundir: Path) -> list:
    return [json.loads(line) for line in (rundir / "run.log").read_text().splitlines()]


def test_run_log_follows_every_stage_and_segment(tmp_path: Path, monkeypatch) -> None:
    """run.log says what a run did, one JSON object per line, and status.json what it does now."""
    import datetime
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    ev = _events(tmp_path)
    for e in ev:
        datetime.datetime.fromisoformat(e["ts"])
    names = [e["event"] for e in ev]
    assert names[0] == "pipeline_start" and names[-1] == "pipeline_done"
    started = [e["stage"] for e in ev if e["event"] == "stage_start"]
    done = [e["stage"] for e in ev if e["event"] == "stage_done"]
    assert started == done == ["minimize", "equilibrate", "rest_pr", "pre_pr", "production"]
    eq = [(e["event"], e["segment"]) for e in ev if e.get("stage") == "equilibrate" and "segment" in e]
    assert eq[:2] == [("segment_start", "md1"), ("segment_done", "md1")] and len(eq) == 18
    order = [(e["event"], e.get("segment")) for e in ev if e.get("stage") == "equilibrate"]
    assert order[0] == ("stage_start", None) and order[-1] == ("stage_done", None)   # segments in between
    st = json.loads((tmp_path / "status.json").read_text())
    assert st["state"] == "done" and st["stage"] == "production" and st["pid"] > 0 and st["host"]


def test_run_log_records_a_skipped_stage_and_a_gate_verdict(tmp_path: Path, monkeypatch) -> None:
    from mdflow import gate, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    cfg["md"]["gate"]["enabled"] = True
    monkeypatch.setattr(gate, "run_gate", lambda *a: {"passed": True, "criteria": {}})
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    ev = _events(tmp_path)
    assert [(e["stage"], e["reason"]) for e in ev if e["event"] == "stage_skipped"] == [
        ("rest_pr", "no restraints configured"), ("pre_pr", "no restraints configured")]
    assert [e["result"] for e in ev if e["event"] == "gate"] == ["ACCEPT"]


def test_run_log_says_which_stage_and_segment_failed_and_why(tmp_path: Path, monkeypatch) -> None:
    from mdflow import equilibrate, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    fine = equilibrate._run

    def dies_at_md3(cmd, cwd):
        if cmd[cmd.index("-o") + 1] == "md3.out":
            raise RuntimeError("pmemd exited with 1: ERROR: illegal memory access")
        fine(cmd, cwd)
    monkeypatch.setattr(equilibrate, "_run", dies_at_md3)
    with pytest.raises(RuntimeError, match="illegal memory access"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    last = _events(tmp_path)[-1]
    assert last["event"] == "failed" and last["stage"] == "equilibrate" and last["segment"] == "md3"
    assert last["error"] == {"type": "RuntimeError",
                             "message": "pmemd exited with 1: ERROR: illegal memory access"}
    st = json.loads((tmp_path / "status.json").read_text())
    assert (st["state"], st["stage"], st["segment"]) == ("failed", "equilibrate", "md3")
    assert st["error"]["message"].endswith("illegal memory access")
    assert not (tmp_path / "d_rest_pr").exists()


def test_run_log_names_the_gate_criterion_and_the_reason_that_stopped_the_run(
        tmp_path: Path, monkeypatch) -> None:
    from mdflow import gate, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    cfg["md"]["gate"]["enabled"] = True
    report = {"passed": False, "criteria": {
        "temp": {"pass": True},
        "density": {"pass": False, "reasons": ["md8.nc is missing"]}}}
    monkeypatch.setattr(gate, "run_gate", lambda *a: report)
    with pytest.raises(RuntimeError, match="gate rejected"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    ev = _events(tmp_path)
    g = next(e for e in ev if e["event"] == "gate")
    assert g["result"] == "REJECT" and g["failed"] == {"density": ["md8.nc is missing"]}
    assert ev[-1]["event"] == "failed" and ev[-1]["stage"] == "gate"
    assert json.loads((tmp_path / "status.json").read_text())["state"] == "failed"


def test_each_replica_keeps_its_own_run_log_and_status(tmp_path: Path, monkeypatch) -> None:
    """One structure failing is visible from its own status.json while the others are untouched."""
    from mdflow import equilibrate, pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    cfg["replicas"] = 2
    fine = equilibrate._run

    def rep02_dies(cmd, cwd):
        if "rep02" in str(cwd):
            raise RuntimeError("rep02 died")
        fine(cmd, cwd)
    monkeypatch.setattr(equilibrate, "_run", rep02_dies)
    with pytest.raises(RuntimeError, match="rep02 died"):
        pipeline.run_replicas(cfg, tmp_path, from_stage="minimize", to_stage="equilibrate")
    s1 = json.loads((tmp_path / "rep01" / "status.json").read_text())
    s2 = json.loads((tmp_path / "rep02" / "status.json").read_text())
    assert s1["state"] == "done" and (s2["state"], s2["stage"]) == ("failed", "equilibrate")
    assert _events(tmp_path / "rep02")[-1]["error"]["message"] == "rep02 died"


def test_a_run_log_that_cannot_be_written_does_not_stop_the_run(
        tmp_path: Path, monkeypatch, capsys) -> None:
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    (tmp_path / "run.log").mkdir()                    # appending to a directory fails with OSError
    (tmp_path / "status.json.tmp").mkdir()
    from mdflow import runlog
    monkeypatch.setattr(runlog, "_warned", False)
    out = pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    assert out["production"]
    assert capsys.readouterr().err.count("warning: cannot write") == 1


def test_stages_with_nmr_restraints_do_not_wrap_what_they_save(tmp_path: Path, monkeypatch) -> None:
    """sander measures an NMR restraint from the raw coordinates (no minimum image): restrained
    molecules that a restart saves in different images are pulled across the box. Stages with
    restraints write iwrap=0; the unrestrained production keeps iwrap=1."""
    import re
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")

    def iwrap(d: str, stem: str) -> str:
        return re.search(r"iwrap=(\d)", (tmp_path / d / f"{stem}.in").read_text()).group(1)
    assert [iwrap("c_eq", s) for s in ("md1", "md2", "md9")] == ["0", "0", "0"]
    assert iwrap("d_rest_pr", "md1") == "0" and iwrap("e_pre_pr", "md1") == "0"
    assert iwrap("f_pr", "md") == "1"                      # production is unrestrained by default
    d = tmp_path / "again"
    d.mkdir()
    cfg, ran = _fake_md_env(d, monkeypatch, restraints=True)
    cfg["md"]["production"]["restraints"] = True
    pipeline.run_pipeline(cfg, d, from_stage="minimize", to_stage="production")
    assert re.search(r"iwrap=(\d)", (d / "f_pr" / "md.in").read_text()).group(1) == "0"


def test_stages_without_nmr_restraints_keep_iwrap_1(tmp_path: Path, monkeypatch) -> None:
    import re
    from mdflow import pipeline
    cfg, ran = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    for d, stem in (("c_eq", "md1"), ("c_eq", "md2"), ("f_pr", "md")):
        assert re.search(r"iwrap=(\d)", (tmp_path / d / f"{stem}.in").read_text()).group(1) == "1"
