"""input.parm7: a system built elsewhere enters at prepare (checked and copied) and
its coordinates feed the stage input.start names. No AMBER binaries are run."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

RESIDUES = ["ALA", "ALA", "LIG", "WAT", "Na+", "Cl-"]
CHARGES = [0.25, -0.25, 0.0, 0.0, 1.0, -1.0]


def _system(tmp_path: Path, residues=RESIDUES, charges=CHARGES, name="system"):
    """A real parm7 (one atom per residue) and the coordinates to write restarts from."""
    import parmed as pmd
    from parmed.amber import AmberParm
    from parmed.topologyobjects import AtomType
    structure = pmd.Structure()
    for i, (resname, charge) in enumerate(zip(residues, charges), start=1):
        atom_type = AtomType("T6", 6, 12.01, 6)
        atom_type.set_lj_params(0.1, 1.5)
        atom = pmd.Atom(name="CA", type="T6", mass=12.01, atomic_number=6, charge=charge)
        atom.atom_type = atom_type
        structure.add_atom(atom, resname, i)
    structure.box = [30, 30, 30, 90, 90, 90]
    structure.coordinates = np.arange(3 * len(residues), dtype=float).reshape(-1, 3)
    parm = tmp_path / f"{name}.parm7"
    AmberParm.from_structure(structure).save(str(parm))
    return parm


def _restart(path: Path, natom=len(RESIDUES), velocities=False, box=True, shift=0.0) -> Path:
    from parmed.amber import Rst7
    rst = Rst7(natom=natom)
    rst.coordinates = np.arange(3 * natom, dtype=float).reshape(-1, 3) + shift
    if velocities:
        rst.vels = np.ones((natom, 3))
    if box:
        rst.box = [30, 30, 30, 90, 90, 90]
    rst.write(str(path))
    return path


def _config(tmp_path: Path, text: str):
    from mdflow import config
    (tmp_path / "system.yaml").write_text(text)
    return config.load_config(tmp_path / "system.yaml")


def test_input_keys_are_checked_at_load(tmp_path: Path) -> None:
    from mdflow import config
    ok = "input: {parm7: system.parm7, rst7: system.rst7}\n"
    cfg = _config(tmp_path, ok)
    assert config.entry_stage(cfg) == "minimize"
    assert config.input_files(cfg, "rst7") == [(tmp_path / "system.rst7").resolve()]
    assert config.entry_stage(_config(tmp_path, "input: {pdb: complex.cif}\n")) == "minimize"

    for text, message in [
        ("input: {}\n", "input.pdb, or input.parm7 with input.rst7, is required"),
        ("input: {pdb: c.cif, parm7: s.parm7, rst7: s.rst7}\n", "not both"),
        ("input: {pdb: c.cif, rst7: s.rst7}\n", "input.rst7 is read only with input.parm7"),
        ("input: {pdb: c.cif}\nmmpbsa: {ligand_mask: ':3'}\n", "ligand_mask is read only with input.parm7"),
        ("input: {parm7: s.parm7}\n", "input.rst7 is required"),
        (ok + "forcefield: {water: opc}\n", "forcefield would have no effect"),
        (ok + "solvent: {buffer_A: 12.0}\n", "solvent would have no effect"),
        ("input: {parm7: s.parm7, rst7: s.rst7, start: heat}\n", "input.start must be one of"),
        ("input: {parm7: s.parm7, rst7: s.rst7, start: mmpbsa}\n", "input.trajectory is required"),
        ("input: {parm7: s.parm7, rst7: s.rst7, trajectory: md.nc}\n", "trajectory is read only with start: mmpbsa"),
        ("input: {parm7: s.parm7, rst7: [a.rst7, b.rst7]}\n", "lists 2 file\\(s\\) for replicas: 3"),
        (ok + "mmpbsa: {ligand_chains: [B]}\n", "choose the ligand by mmpbsa.ligand_mask"),
        (ok + "restraints:\n  distance:\n    - {atoms: ['A:1@CA', '2@CA']}\n", "has a chain prefix"),
        ("input: {pdb: c.cif, coordinates_only: true}\n", "input.coordinates_only is read only with input.parm7"),
        ("input: {parm7: s.parm7, rst7: s.rst7, coordinates_only: true}\n",
         "coordinates_only would have no effect with start: minimize"),
        ("input: {parm7: s.parm7, rst7: s.rst7, start: equilibrate, coordinates_only: true}\n",
         "coordinates_only would have no effect with start: equilibrate"),
        ("input: {parm7: s.parm7, rst7: s.rst7, start: production, coordinates_only: 1}\n",
         "coordinates_only must be true or false"),
    ]:
        with pytest.raises(ValueError, match=message):
            _config(tmp_path, text)

    cfg = _config(tmp_path, "replicas: 2\ninput: {parm7: s.parm7, rst7: [a.rst7, b.rst7], start: production}\n"
                            "restraints:\n  distance:\n    - {atoms: ['1@CA', ':2@CA']}\n")
    assert config.entry_stage(cfg) == "production" and len(config.input_files(cfg, "rst7")) == 2


def test_prepare_checks_and_copies_the_given_system(tmp_path: Path) -> None:
    from mdflow import pipeline, topology
    _system(tmp_path)
    _restart(tmp_path / "system.rst7")
    cfg = _config(tmp_path, "input: {parm7: system.parm7, rst7: system.rst7}\n")
    out = pipeline.run_pipeline(cfg, tmp_path, from_stage="prepare", to_stage="prepare")
    a_top = tmp_path / "a_top"
    assert out["prepare"]["rst"] == [str(a_top / "complex.rst7")]
    assert (a_top / "complex.parm7").read_bytes() == (tmp_path / "system.parm7").read_bytes()
    assert (a_top / "complex.rst7").read_bytes() == (tmp_path / "system.rst7").read_bytes()
    assert (a_top / "complex.pdb").is_file()
    summary = json.loads((a_top / "prepare_summary.json").read_text())
    assert summary["atoms"] == 6 and summary["solute_residues"] == 3 and summary["net_charge"] == 0.0
    assert summary["coordinates"][str(tmp_path / "system.rst7")]["velocities"] is False
    assert topology.input_coordinates(a_top, 2) == a_top / "complex.rst7"

    pipeline.run_pipeline(cfg, tmp_path, from_stage="prepare", to_stage="prepare")   # unchanged: reused
    _restart(tmp_path / "system.rst7", shift=1.0)
    with pytest.raises(RuntimeError, match="rst7_sha256"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage="prepare", to_stage="prepare")


def test_prepare_rejects_what_a_later_stage_could_not_use(tmp_path: Path) -> None:
    from mdflow import pipeline
    _system(tmp_path)
    cfg = _config(tmp_path, "input: {parm7: system.parm7, rst7: system.rst7}\n")

    def prepare(config=None):
        pipeline.run_pipeline(config or cfg, tmp_path, from_stage="prepare", to_stage="prepare")

    _restart(tmp_path / "system.rst7", natom=5)
    with pytest.raises(ValueError, match="has 5 atoms, system.parm7 has 6"):
        prepare()
    _restart(tmp_path / "system.rst7", box=False)
    with pytest.raises(ValueError, match="has no box"):
        prepare()
    _restart(tmp_path / "system.rst7")
    assert not (tmp_path / "a_top" / "complex.parm7").exists()

    for label, flag in (("charmm", "CTITLE"), ("urey", "CHARMM_UREY_BRADLEY_COUNT"), ("amoeba", "AMOEBA_FORCEFIELD")):
        other = tmp_path / f"{label}.parm7"
        other.write_text((tmp_path / "system.parm7").read_text() + f"%FLAG {flag}\n%FORMAT(a80)\nx\n")
        with pytest.raises(ValueError, match="CHARMM-format" if label != "amoeba" else "AMOEBA"):
            prepare(_config(tmp_path, f"input: {{parm7: {label}.parm7, rst7: system.rst7}}\n"))

    _system(tmp_path, charges=[0.25, -0.25, 0.0, 0.0, 1.0, 0.0], name="charged")
    with pytest.raises(ValueError, match="not neutral \\(net charge 1.0000\\)"):
        prepare(_config(tmp_path, "input: {parm7: charged.parm7, rst7: system.rst7}\n"))

    # a water listed before the ligand would put the ligand outside the restraint mask :1-3
    _system(tmp_path, residues=["ALA", "ALA", "WAT", "LIG", "Na+", "Cl-"], name="mixed")
    mixed = "input: {parm7: mixed.parm7, rst7: system.rst7, start: %s}\n"
    with pytest.raises(ValueError, match="inside the solute range 1-3"):
        prepare(_config(tmp_path, mixed % "minimize"))
    _restart(tmp_path / "a_top" / "kept.rst7")
    with pytest.raises(ValueError, match="keep the input files outside a_top"):
        prepare(_config(tmp_path, "input: {parm7: system.parm7, rst7: a_top/kept.rst7}\n"))

    _restart(tmp_path / "system.rst7", velocities=True)
    # no positional restraints after equilibrate
    prepare(_config(tmp_path, "replicas: 1\n" + mixed % "production"))
    assert (tmp_path / "a_top" / "complex.parm7").is_file()


def _fake_engines(monkeypatch):
    """pmemd, ambpdb and cpptraj replaced by a recorder that writes finished outputs."""
    from mdflow import equilibrate, minimize, production, restrained
    from mdflow.completion import stage_finished
    ran = []

    def fake_run(cmd, cwd):
        stem = cmd[cmd.index("-o") + 1][:-4]
        ran.append((Path(cwd).parent.name, Path(cwd).name, stem, Path(cmd[cmd.index("-c") + 1]).name))
        (Path(cwd) / f"{stem}.out").write_text("...\n|  Total wall time:          37    seconds\n")
        (Path(cwd) / f"{stem}.rst7").write_text("RST")
        (Path(cwd) / f"{stem}.nc").write_text("NC")
    for mod in (minimize, equilibrate, restrained, production):
        monkeypatch.setattr(mod, "_run", fake_run)
    for mod in (equilibrate, production):
        monkeypatch.setattr(mod, "_engine", lambda *a: ["pmemd"])
    monkeypatch.setattr(minimize, "_pmemd_mpi", lambda *a: ["pmemd"])
    monkeypatch.setattr(minimize.subprocess, "run", lambda *a, **k: None)
    monkeypatch.setattr(equilibrate.subprocess, "run", lambda *a, **k: None)
    monkeypatch.setattr(production, "_validate_segment", lambda d, s, p: stage_finished(d, s))
    monkeypatch.setattr(production, "production_complete", lambda d, cfg:
                        all(stage_finished(d, s) for s in production.prod_stems(cfg)))
    return ran


SHORT_MD = ("md:\n  rest_pr: {total_steps: 200, split_segments: 1}\n"
            "  pre_pr: {scale: [1.0, 0.1], steps_per_rung: 100}\n"
            "  production: {total_steps: 200, split_segments: 1}\n")
RESTRAINT = "restraints:\n  distance:\n    - {atoms: ['1@CA', '3@CA'], r3: 4.0, k: 10.0}\n"


def test_default_start_runs_every_stage_from_the_given_coordinates(tmp_path: Path, monkeypatch) -> None:
    from mdflow import gate, pipeline
    _system(tmp_path)
    _restart(tmp_path / "system.rst7")
    cfg = _config(tmp_path, "input: {parm7: system.parm7, rst7: system.rst7}\n" + SHORT_MD + RESTRAINT)
    ran = _fake_engines(monkeypatch)
    gates = []
    monkeypatch.setattr(gate, "run_gate", lambda cfg, rundir, a_top, reference=None:
                        gates.append(reference) or {"passed": True, "criteria": {}})
    out = pipeline.run_replicas(cfg, tmp_path, to_stage="production", replica=1)["rep01"]
    assert [(d, stem, start) for _, d, stem, start in ran if stem in ("min1", "md1", "md")][:3] == [
        ("b_min", "min1", "complex.rst7"), ("c_eq", "md1", "min2.rst7"), ("d_rest_pr", "md", "md8.rst7")]
    assert out["gate"] == "ACCEPT" and gates == [None]          # drift against b_min/min2.rst7
    # the restraint mask covers the three residues that are not water or salt ions
    assert "restraintmask=':1-3 & !@H='" in (tmp_path / "rep01" / "c_eq" / "md1.in").read_text()
    assert "iat=1,3," in (tmp_path / "rep01" / "c_eq" / "disang.rst").read_text()

    # the finished stages are checked again on a machine without the MD engine
    from mdflow import equilibrate, minimize, production

    def missing(*a):
        raise RuntimeError("no pmemd on PATH")
    for mod in (equilibrate, production):
        monkeypatch.setattr(mod, "_engine", missing)
    monkeypatch.setattr(minimize, "_pmemd_mpi", missing)
    ran.clear()
    again = pipeline.run_replicas(cfg, tmp_path, to_stage="production", replica=1)["rep01"]
    assert not ran and again["production"] == out["production"]


def test_start_feeds_that_stage_and_skips_the_earlier_ones(tmp_path: Path, monkeypatch) -> None:
    from mdflow import gate, pipeline
    _system(tmp_path)
    for name in ("a", "b"):           # the same file name in two directories, as two runs leave it
        (tmp_path / name).mkdir()
        _restart(tmp_path / name / "md8.rst7", velocities=True, shift=float(name == "b"))
    text = "replicas: 2\ninput: {parm7: system.parm7, rst7: [a/md8.rst7, b/md8.rst7], start: %s}\n" + SHORT_MD
    cfg = _config(tmp_path, text % "production")
    ran = _fake_engines(monkeypatch)
    monkeypatch.setattr(gate, "run_gate", lambda *a, **k: pytest.fail("no equilibration to check"))
    out = pipeline.run_replicas(cfg, tmp_path, to_stage="production")
    assert ran == [("rep01", "f_pr", "md", "complex.rep01.rst7"), ("rep02", "f_pr", "md", "complex.rep02.rst7")]
    a_top = tmp_path / "a_top"
    assert (a_top / "complex.rep02.rst7").read_bytes() == (tmp_path / "b" / "md8.rst7").read_bytes()
    recorded = json.loads((a_top / "prepare_summary.json").read_text())["coordinates"]
    assert sorted(recorded) == [str(tmp_path / n / "md8.rst7") for n in ("a", "b")]
    assert not (a_top / "complex.rst7").exists()
    for stage in ("minimize", "equilibrate", "rest_pr", "pre_pr"):
        assert out["rep02"][stage] == "skipped: input.start is production"
    assert out["rep02"]["gate"] == "skipped: input.start is production"
    assert out["rep02"]["production"].endswith("rep02/f_pr/md.rst7")
    status = pipeline.status_replicas(tmp_path, cfg)
    assert status["prepare"] is True and status["rep01"]["production"] is True
    assert status["rep01"]["equilibrate"] == "skipped: input.start is production"
    assert status["rep01"]["gate"] == "skipped: input.start is production"
    with pytest.raises(RuntimeError, match="nothing for the gate to check"):
        pipeline.gate_replicas(cfg, tmp_path)
    events = [json.loads(line) for line in (tmp_path / "rep01" / "run.log").read_text().splitlines()]
    assert {"stage_skipped": "gate"}.items() <= {e["event"]: e.get("stage") for e in events}.items()

    # rest_pr needs restraints: without them it would silently start at production
    with pytest.raises(ValueError, match="input.start is rest_pr, but that stage does not run"):
        pipeline.run_replicas(_config(tmp_path, text % "rest_pr"), tmp_path, to_stage="production")


def test_velocities_are_read_or_drawn_at_the_start_stage(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline, production
    _system(tmp_path)
    _restart(tmp_path / "moving.rst7", velocities=True)
    _restart(tmp_path / "still.rst7")
    text = "input: {parm7: system.parm7, rst7: %s, start: %s%s}\n"
    md = ("md:\n  rest_pr: {total_steps: 200, split_segments: 2}\n"
          "  pre_pr: {scale: [1.0, 0.1], steps_per_rung: 100}\n"
          "  production: {total_steps: 200, split_segments: 2}\n")
    ran = _fake_engines(monkeypatch)
    monkeypatch.setattr(production, "_concat_segments", lambda *a: None)     # no cpptraj here

    def run(yaml: str, workdir: Path):
        workdir.mkdir()
        for name in ("system.parm7", "moving.rst7", "still.rst7"):
            (workdir / name).write_bytes((tmp_path / name).read_bytes())
        cfg = _config(workdir, yaml)
        pipeline.run_replicas(cfg, workdir, to_stage="production")
        return json.loads((workdir / "a_top" / "prepare_summary.json").read_text())["coordinates"]

    def cntrl(workdir: Path, stage_dir: str, stem: str) -> str:
        return (workdir / "rep01" / stage_dir / f"{stem}.in").read_text()

    # one restart with velocities for three replicas: all would start identically
    with pytest.raises(ValueError, match="holds velocities and is the only input.rst7 for replicas: 3"):
        run(text % ("moving.rst7", "production", "") + md, tmp_path / "refused")
    assert not ran and not (tmp_path / "refused" / "a_top" / "complex.parm7").exists()

    # the same restart listed for each replica is still one restart; without velocities it is fine
    with pytest.raises(ValueError, match="holds velocities and is listed 3 times in input.rst7"):
        run(text % ("[moving.rst7, moving.rst7, moving.rst7]", "production", "") + md, tmp_path / "listed")
    assert not (tmp_path / "listed" / "a_top" / "complex.parm7").exists()
    info = run(text % ("[still.rst7, still.rst7, still.rst7]", "production", "") + md, tmp_path / "listed_still")
    assert [v["new_velocities"] for v in info.values()] == [True]

    # replicas: 1 continues the run
    info = run("replicas: 1\n" + text % ("moving.rst7", "production", "") + md, tmp_path / "one")
    assert [v["new_velocities"] for v in info.values()] == [False]
    first = cntrl(tmp_path / "one", "f_pr", "md1")
    assert "irest=1, ntx=5," in first and "tempi" not in first
    assert "  ntt=3, gamma_ln=2.0, temp0=300.0,\n" in first        # the line as it was rendered before

    # coordinates only: every replica draws its own velocities, in the first segment alone
    info = run(text % ("moving.rst7", "production", ", coordinates_only: true") + md, tmp_path / "drawn")
    assert [v["new_velocities"] for v in info.values()] == [True]
    first, second = (cntrl(tmp_path / "drawn", "f_pr", stem) for stem in ("md1", "md2"))
    assert "irest=0, ntx=1," in first and "tempi=300.0, temp0=300.0," in first
    assert "irest=1, ntx=5," in second and "tempi" not in second
    assert sorted(p.name for p in (tmp_path / "drawn").glob("rep*")) == ["rep01", "rep02", "rep03"]

    # a file without velocities needs no option
    info = run(text % ("still.rst7", "rest_pr", "") + md + RESTRAINT, tmp_path / "still")
    assert [v["new_velocities"] for v in info.values()] == [True]
    assert "irest=0, ntx=1," in cntrl(tmp_path / "still", "d_rest_pr", "md1")
    for stage_dir, stem in (("d_rest_pr", "md2"), ("e_pre_pr", "md1"), ("f_pr", "md1")):
        later = cntrl(tmp_path / "still", stage_dir, stem)
        assert "irest=1, ntx=5," in later and "tempi" not in later
    info = run(text % ("still.rst7", "pre_pr", "") + md + RESTRAINT, tmp_path / "ladder")
    assert "irest=0, ntx=1," in cntrl(tmp_path / "ladder", "e_pre_pr", "md1")
    assert "irest=1, ntx=5," in cntrl(tmp_path / "ladder", "e_pre_pr", "md2")

    # the option is taken back after prepare: the stage refuses as prepare would have
    cfg = _config(tmp_path / "drawn", text % ("moving.rst7", "production", "") + md)
    with pytest.raises(ValueError, match="holds velocities and is the only input.rst7 for replicas: 3"):
        pipeline.run_replicas(cfg, tmp_path / "drawn", from_stage="production", to_stage="production", force=True)


def test_start_equilibrate_measures_the_gate_against_the_given_coordinates(tmp_path: Path, monkeypatch) -> None:
    from mdflow import gate, pipeline
    _system(tmp_path)
    _restart(tmp_path / "minimized.rst7")
    cfg = _config(tmp_path, "replicas: 1\ninput: {parm7: system.parm7, rst7: minimized.rst7, "
                            "start: equilibrate}\n" + SHORT_MD)
    ran = _fake_engines(monkeypatch)
    gates = []
    monkeypatch.setattr(gate, "run_gate", lambda cfg, rundir, a_top, reference=None:
                        gates.append(reference) or {"passed": True, "criteria": {}})
    out = pipeline.run_replicas(cfg, tmp_path, to_stage="production")["rep01"]
    assert out["minimize"] == "skipped: input.start is equilibrate"
    assert ran[0] == ("rep01", "c_eq", "md1", "complex.rst7") and not (tmp_path / "rep01" / "b_min").exists()
    assert gates == [tmp_path / "a_top" / "complex.rst7"]
    assert pipeline.gate_replicas(cfg, tmp_path) == {"rep01": True} and gates[1] == gates[0]


def test_start_mmpbsa_reads_the_given_trajectory(tmp_path: Path, monkeypatch) -> None:
    from parmed.amber import NetCDFTraj
    from mdflow import mmpbsa, pipeline
    _system(tmp_path)
    traj = NetCDFTraj.open_new(str(tmp_path / "md.nc"), len(RESIDUES), box=True)
    for frame in range(3):
        traj.add_coordinates(np.arange(3 * len(RESIDUES), dtype=float).reshape(-1, 3) + frame)
        traj.add_box([30, 30, 30, 90, 90, 90])
        traj.add_time(frame * 10.0)
    traj.close()
    text = "replicas: 1\ninput: {parm7: system.parm7, trajectory: md.nc, start: mmpbsa}\n"
    with pytest.raises(ValueError, match="mmpbsa.ligand_mask is required to run mmpbsa"):
        pipeline.run_replicas(_config(tmp_path, text), tmp_path)
    assert not (tmp_path / "rep01" / "g_mmpbsa").exists()      # stopped before the stage

    cfg = _config(tmp_path, text + "mmpbsa: {ligand_mask: ':LIG'}\n")
    calls = []
    monkeypatch.setattr(mmpbsa, "run_mmpbsa", lambda cfg, rundir, parm, traj, cif:
                        calls.append((Path(rundir).name, Path(traj), cif)) or {"results": "done"})
    out = pipeline.run_replicas(cfg, tmp_path)
    assert calls == [("rep01", (tmp_path / "md.nc").resolve(), None)]
    assert out["rep01"]["mmpbsa"] == {"results": "done"} and "production" not in ran_stages(tmp_path)
    summary = json.loads((tmp_path / "a_top" / "prepare_summary.json").read_text())
    assert summary["coordinates"][str(tmp_path / "md.nc")] == {"atoms": 6, "frames": 3}
    assert not (tmp_path / "a_top" / "complex.rst7").exists()

    # a trajectory kept in a_top would be moved away when prepare rewrites the directory
    inside = tmp_path / "a_top" / "md.nc"
    inside.write_bytes((tmp_path / "md.nc").read_bytes())
    cfg = _config(tmp_path, text.replace("md.nc", "a_top/md.nc") + "mmpbsa: {ligand_mask: ':LIG'}\n")
    with pytest.raises(ValueError, match="keep the input files outside a_top"):
        pipeline.run_replicas(cfg, tmp_path, force=True)
    assert inside.is_file()


def ran_stages(workdir: Path) -> set:
    return {p.name for p in (workdir / "rep01").iterdir() if p.is_dir()}


def test_ligand_mask_gives_the_masks_of_the_stripped_complex(tmp_path: Path) -> None:
    from mdflow.analysis import load_topology
    from mdflow.pdb import mmpbsa_masks_from_ligand_mask
    top = load_topology(_system(tmp_path))
    strip = ":WAT,Na+,Cl-"
    masks = mmpbsa_masks_from_ligand_mask(top, ":LIG", strip)
    assert masks["receptor_mask"] == ":1-2" and masks["ligand_mask"] == ":3-3"
    assert masks["n_solute_residues"] == 3
    assert mmpbsa_masks_from_ligand_mask(top, ":1", strip)["receptor_mask"] == ":2-3"
    for ligand, strip_mask, message in [
        (None, strip, "mmpbsa.ligand_mask is required"),
        (":XYZ", strip, "selects no atom"),
        (":WAT", strip, "which mmpbsa.strip_mask ':WAT,Na\\+,Cl-' removes"),
        (":1-3", strip, "no receptor is left"),
        (":LIG", ":WAT,Na+", "keeps the solvent or salt-ion residue 6 \\(Cl-\\)"),
    ]:
        with pytest.raises(ValueError, match=message):
            mmpbsa_masks_from_ligand_mask(top, ligand, strip_mask)


def test_unset_ligand_mask_keeps_earlier_mmpbsa_results_valid(tmp_path: Path) -> None:
    from mdflow import config, mmpbsa
    cfg = config._default_config()
    fingerprint = mmpbsa.inputs_fingerprint(cfg, tmp_path / "x.parm7", tmp_path / "md.nc")
    assert "ligand_mask" not in fingerprint["mmpbsa"]
    cfg["mmpbsa"]["ligand_mask"] = ":3"
    assert mmpbsa.inputs_fingerprint(cfg, tmp_path / "x.parm7", tmp_path / "md.nc")["mmpbsa"]["ligand_mask"] == ":3"


def test_submit_script_asks_only_for_the_tools_of_the_stages_that_run(tmp_path: Path) -> None:
    from mdflow.sites.runner import render_submit_script
    site = {"scheduler": "local", "ngpus": 1}
    args = (site, tmp_path, tmp_path / "system.yaml")
    built = render_submit_script(*args)
    assert "tleap not on PATH" in built and "pmemd.cuda" in built
    imported = render_submit_script(*args, build=False)
    assert "tleap not on PATH" not in imported and "pmemd.cuda" in imported
    analysis_only = render_submit_script(*args, build=False, skip=(
        "minimize", "equilibrate", "rest_pr", "pre_pr", "production"))
    assert "pmemd.cuda" not in analysis_only and "cpptraj not on PATH" not in analysis_only
    assert "ante-MMPBSA.py not on PATH" in analysis_only


def test_restrained_stages_alone_do_not_ask_for_cpptraj(tmp_path: Path) -> None:
    from mdflow.sites.runner import render_submit_script
    site = {"scheduler": "local", "ngpus": 1}
    for stage in ("rest_pr", "pre_pr"):
        script = render_submit_script(site, tmp_path, tmp_path / "system.yaml", stages=stage, to_stage=stage)
        assert "cpptraj not on PATH" not in script and "pmemd.cuda" in script
    for stage in ("equilibrate", "production"):
        script = render_submit_script(site, tmp_path, tmp_path / "system.yaml", stages=stage, to_stage=stage)
        assert "cpptraj not on PATH" in script


def test_default_masks_cover_the_solvent_names_of_the_topology(tmp_path: Path) -> None:
    from mdflow.defaults import DEFAULT_MIN
    from mdflow.pdb import solvent_mask, topology_residue_names
    default = DEFAULT_MIN["stage1"]["bellymask"]

    def mask(residues, given=default):
        n = len(residues)
        parm = tmp_path / "system.parm7"
        parm.unlink(missing_ok=True)
        assert topology_residue_names(_system(tmp_path, residues, [0.0] * n)) == residues
        return solvent_mask(topology_residue_names(parm), given, default)
    assert mask(["ALA", "WAT", "Na+", "Cl-"]) == default        # earlier runs keep their input files
    assert mask(["ALA", "HOH", "NA", "CL"]) == default + ",CL,HOH,NA"
    assert mask(["ALA", "WAT", "K+", "Cl-"]) == default + ",K+"
    assert mask(["ALA", "HOH", "NA", "CL"], ":HOH") == ":HOH"   # a mask of the user is not changed
    assert mask(["ALA", "LIG"]) == default                      # MM/PBSA of a dry system


def test_minimize_moves_the_solvent_of_an_outside_topology(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline
    _system(tmp_path, ["ALA", "ALA", "LIG", "HOH", "NA", "CL"])
    _restart(tmp_path / "system.rst7")
    _fake_engines(monkeypatch)
    cfg = _config(tmp_path, "replicas: 1\ninput: {parm7: system.parm7, rst7: system.rst7}\n")
    pipeline.run_replicas(cfg, tmp_path, to_stage="minimize")
    text = next(tmp_path.rglob("min1.in")).read_text()
    assert "bellymask=':WAT,Na+,Cl-,CL,HOH,NA'" in text
    dry = tmp_path / "dry"
    dry.mkdir()
    _system(dry, ["ALA", "LIG"], [0.0, 0.0])
    _restart(dry / "system.rst7", natom=2)
    cfg = _config(dry, "replicas: 1\ninput: {parm7: system.parm7, rst7: system.rst7}\n")
    with pytest.raises(ValueError, match="would move nothing"):
        pipeline.run_replicas(cfg, dry, to_stage="minimize")


def test_trajectory_without_times_is_accepted_from_outside_only(tmp_path: Path) -> None:
    from scipy.io import netcdf_file

    from mdflow.completion import trajectory_summary
    path = tmp_path / "notime.nc"
    with netcdf_file(str(path), "w") as nc:
        nc.createDimension("frame", None)
        nc.createDimension("atom", 2)
        nc.createDimension("spatial", 3)
        nc.createVariable("coordinates", "f4", ("frame", "atom", "spatial"))[:] = np.zeros((3, 2, 3))
    assert len(trajectory_summary(path, 2, need_time=False)) == 3
    with pytest.raises(ValueError, match="no native time records"):
        trajectory_summary(path, 2)


def test_velocity_record_follows_the_setting_in_use(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline, production
    _system(tmp_path)
    _restart(tmp_path / "moving.rst7", velocities=True)
    _fake_engines(monkeypatch)
    monkeypatch.setattr(production, "_concat_segments", lambda *a: None)
    text = ("replicas: 1\ninput: {parm7: system.parm7, rst7: moving.rst7, start: production%s}\n"
            "md: {production: {total_steps: 200, split_segments: 2}}\n")

    def recorded():
        data = json.loads((tmp_path / "a_top" / "prepare_summary.json").read_text())
        return [v["new_velocities"] for v in data["coordinates"].values()]
    pipeline.run_replicas(_config(tmp_path, text % ""), tmp_path, to_stage="prepare")
    assert recorded() == [False]
    pipeline.run_replicas(_config(tmp_path, text % ", coordinates_only: true"), tmp_path, to_stage="production")
    assert recorded() == [True]


def test_other_salt_ions_get_their_amber_names(tmp_path: Path) -> None:
    from mdflow.topology import _normalize_ions_and_water
    path = tmp_path / "ions.pdb"
    path.write_text("ATOM      1 K    K       1       0.000   0.000   0.000  1.00  0.00\n"
                    "ATOM      2 CL   CL      2       0.000   0.000   0.000  1.00  0.00\n")
    _normalize_ions_and_water(path, ("K+", "Cl-"))
    lines = path.read_text().splitlines()
    assert [(ln[12:16].strip(), ln[17:20].strip()) for ln in lines] == [("K+", "K+"), ("Cl-", "Cl-")]


def test_mcp_server_answers_over_stdio(tmp_path: Path) -> None:
    """A client process talks to `mdflow-mcp`, with either generation of the SDK."""
    pytest.importorskip("mcp")
    import asyncio
    import os
    import sys

    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client
    _system(tmp_path)
    (tmp_path / "md.nc").write_bytes(b"")
    _config(tmp_path, "replicas: 1\ninput: {parm7: system.parm7, trajectory: md.nc, start: mmpbsa}\n"
                      "mmpbsa: {ligand_mask: ':LIG'}\nhpc: {site: local}\n")
    server = StdioServerParameters(command=sys.executable, args=["-m", "mdflow.mcp.server"], env=dict(os.environ))

    async def talk():
        async with stdio_client(server) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            listed = await session.list_tools()
            script = await session.call_tool("render_submit_script", {"config_path": str(tmp_path / "system.yaml")})
            wrong = await session.call_tool("status", {})
            return listed, script, wrong
    listed, script, wrong = asyncio.run(asyncio.wait_for(talk(), 60))
    assert {t.name for t in listed.tools} >= {"status", "prepare", "run", "render_submit_script"}
    text = script.content[0].text
    assert "ante-MMPBSA.py not on PATH" in text
    assert "tleap not on PATH" not in text and "cpptraj not on PATH" not in text
    assert "config_path is required" in wrong.content[0].text or "config_path" in wrong.content[0].text
