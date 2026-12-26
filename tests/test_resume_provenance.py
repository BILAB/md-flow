"""Forced recomputation preserves outputs; reuse proves the full dependency chain."""
import json
from pathlib import Path

import numpy as np
import pytest

from mdflow import mdstage


def _chain(tmp_path):
    d = tmp_path / "c_eq"
    d.mkdir()
    parm, start = tmp_path / "complex.parm7", tmp_path / "start.rst7"
    parm.write_text("topology one")
    start.write_text("unchanged coordinates")
    stems = ["md1", "md2", "md3"]
    inputs = dict.fromkeys(stems, "unchanged settings")
    calls = []

    def run(cmd, cwd):
        stem = cmd[cmd.index("-o") + 1][:-4]
        calls.append(stem)
        (cwd / f"{stem}.out").write_text("Total wall time\n")
        (cwd / f"{stem}.rst7").write_text("old " + stem)
        (cwd / f"{stem}.nc").write_text("old trajectory " + stem)

    args = (d, stems, inputs, parm, start, ["fake"], run)
    mdstage.run_segments(*args, label="equilibrate")
    calls.clear()
    return args, calls


def test_unchanged_chain_reused_without_engine_calls(tmp_path):
    args, calls = _chain(tmp_path)
    before = {p.name: p.read_bytes() for p in args[0].iterdir() if p.is_file()}
    assert mdstage.run_segments(*args, label="equilibrate") == 3
    assert not calls
    assert {p.name: p.read_bytes() for p in args[0].iterdir() if p.is_file()} == before


def test_finished_chain_does_not_look_up_the_engine(tmp_path):
    """MM/PBSA on a machine without the MD engine: finished stages are only checked."""
    args, calls = _chain(tmp_path)

    def no_engine():
        raise RuntimeError("no pmemd on PATH")

    lazy = (*args[:5], no_engine, args[6])
    assert mdstage.run_segments(*lazy, label="equilibrate") == 3
    assert not calls
    (args[0] / "md3.out").unlink()          # an unfinished segment needs the engine
    with pytest.raises(RuntimeError, match="no pmemd on PATH"):
        mdstage.run_segments(*lazy, label="equilibrate")
    # a forced rerun stops on the missing engine before the old outputs are moved away
    kept = sorted(p.name for p in args[0].iterdir())
    with pytest.raises(RuntimeError, match="no pmemd on PATH"):
        mdstage.run_segments(*lazy, label="equilibrate", force=True)
    assert sorted(p.name for p in args[0].iterdir()) == kept


def test_only_latest_segment_record_is_used(tmp_path):
    args, calls = _chain(tmp_path)
    log = args[0] / "run_record.jsonl"
    log.write_text(json.dumps({"stem": "md2", "sha256": {"parm7": "obsolete", "start": "obsolete"}})
                   + "\n" + log.read_text())
    assert mdstage.run_segments(*args, label="equilibrate") == 3
    assert not calls


@pytest.mark.parametrize("damage", ["topology", "initial_start", "predecessor", "missing_log",
                                    "missing_segment", "missing_hash", "malformed", "bad_latest"])
def test_changed_or_unproven_chain_never_auto_reruns(tmp_path, damage):
    args, calls = _chain(tmp_path)
    d, _, _, parm, start, *_ = args
    log = d / "run_record.jsonl"
    if damage == "topology":
        parm.write_text("topology two")
    elif damage == "initial_start":
        start.write_text("other start")
    elif damage == "predecessor":
        (d / "md1.rst7").write_text("mutated predecessor")
    elif damage == "missing_log":
        log.unlink()
    else:
        records = [json.loads(line) for line in log.read_text().splitlines()]
        if damage == "missing_segment":
            records.pop(1)
        elif damage == "missing_hash":
            del records[1]["sha256"]["start"]
        elif damage == "malformed":
            records[1]["sha256"] = None
        elif damage == "bad_latest":
            records.append({"stem": "md1", "sha256": {"parm7": "obsolete", "start": "obsolete"}})
        log.write_text("\n".join(json.dumps(rec) for rec in records) + "\n")
    before = {p.name: p.read_bytes() for p in d.iterdir() if p.is_file()}
    with pytest.raises(RuntimeError, match="--from equilibrate --to equilibrate --force"):
        mdstage.run_segments(*args, label="equilibrate")
    assert not calls
    assert {p.name: p.read_bytes() for p in d.iterdir() if p.is_file()} == before


def test_force_interruption_after_first_segment_preserves_and_isolates_all_old_outputs(tmp_path):
    args, calls = _chain(tmp_path)
    d = args[0]
    (d / "md.nc").write_text("old joined trajectory")
    (d / "engine.log").write_text("old engine log")
    before = {p.name: p.read_bytes() for p in d.iterdir() if p.is_file()}
    original = args[-1]

    def interrupt(cmd, cwd):
        stem = cmd[cmd.index("-o") + 1][:-4]
        assert (cwd / mdstage.INCOMPLETE).is_file()
        if stem == "md2":
            raise KeyboardInterrupt("after new first segment")
        original(cmd, cwd)
        (cwd / f"{stem}.rst7").write_text("new " + stem)

    with pytest.raises(KeyboardInterrupt):
        mdstage.run_segments(*args[:-1], interrupt, force=True, label="equilibrate")
    archive = Path(json.loads((d / mdstage.INCOMPLETE).read_text())["archive"])
    assert all((archive / name).read_bytes() == data for name, data in before.items())
    assert not (d / "md2.out").exists() and not (d / "md3.rst7").exists() and not (d / "md.nc").exists()
    assert (d / "md1.rst7").read_text() == "new md1"
    calls.clear()
    with pytest.raises(RuntimeError, match="interrupted recomputation.*--from equilibrate"):
        mdstage.run_segments(*args, label="equilibrate")
    assert not calls
    mdstage.run_segments(*args, force=True, label="equilibrate")
    assert calls == ["md1", "md2", "md3"]
    assert not (d / mdstage.INCOMPLETE).exists()
    assert all((archive / name).read_bytes() == data for name, data in before.items())
    assert mdstage.run_segments(*args, label="equilibrate") == 3


def test_interruption_during_archive_is_blocked_before_any_engine_call(tmp_path, monkeypatch):
    args, calls = _chain(tmp_path)
    d = args[0]
    before = {p.name: p.read_bytes() for p in d.iterdir() if p.is_file()}
    replace = mdstage.os.replace

    def interrupt(source, target):
        if Path(target).parent.parent.name == ".previous":
            raise KeyboardInterrupt("archive interrupted")
        replace(source, target)

    monkeypatch.setattr(mdstage.os, "replace", interrupt)
    with pytest.raises(KeyboardInterrupt):
        mdstage.run_segments(*args, force=True, label="equilibrate")
    assert not calls and (d / mdstage.INCOMPLETE).exists()
    assert all((d / name).read_bytes() == data for name, data in before.items())
    with pytest.raises(RuntimeError, match="interrupted recomputation"):
        mdstage.run_segments(*args, label="equilibrate")


def _production(tmp_path, monkeypatch, split=3):
    import re
    from parmed.amber import Rst7, NetCDFTraj
    from test_analysis_sampling_report import _synthetic
    from test_review_fixes import write_segment
    from mdflow import production
    from mdflow.config import _default_config
    _synthetic(tmp_path)
    write_segment(tmp_path, "prior")
    cfg = _default_config()
    cfg["md"]["production"].update(total_steps=40 * split, split_segments=split, ntwx=10)
    state = {"offset": 0., "interrupt": None, "calls": []}

    def engine(cmd, d):
        stem = cmd[cmd.index("-o") + 1][:-4]
        if stem == state["interrupt"]:
            raise KeyboardInterrupt("after first native segment")
        text = (d / f"{stem}.in").read_text()
        start = Rst7.open(cmd[cmd.index("-c") + 1]).time
        steps = int(re.search(r"nstlim\s*=\s*(\d+)", text)[1])
        write_segment(d, stem, start=start, steps=steps)
        (d / f"{stem}.in").write_text(text)
        # Real readable artifacts with identical atom count/time but distinct coordinates.
        rst = Rst7.open(str(d / f"{stem}.rst7"))
        rst.coordinates = np.full((rst.natom, 3), state["offset"])
        rst.write(str(d / f"{stem}.rst7"))
        (d / f"{stem}.nc").unlink()
        traj = NetCDFTraj.open_new(str(d / f"{stem}.nc"), rst.natom, box=False)
        for i in range(steps // 10):
            traj.add_coordinates(np.full((rst.natom, 3), state["offset"]))
            traj.add_time(start + (i + 1) * .02)
        traj.close()
        state["calls"].append(stem)

    monkeypatch.setattr(production, "_run", engine)
    monkeypatch.setattr(production, "_engine", lambda cfg: ["synthetic-engine"])
    args = (cfg, tmp_path, tmp_path / "complex.parm7", tmp_path / "prior.rst7")
    production.run_production(*args)
    state["calls"].clear()
    return production, args, state


def test_production_force_never_mixes_old_native_or_joined_coordinates(tmp_path, monkeypatch):
    from mdflow.analysis import _nc
    from mdflow.pipeline import final_restart, _prod_traj
    prod, args, state = _production(tmp_path, monkeypatch)
    d = tmp_path / "f_pr"
    old = {p.name: p.read_bytes() for p in d.iterdir() if p.is_file()}
    state.update(offset=7., interrupt="md2")
    with pytest.raises(KeyboardInterrupt):
        prod.run_production(*args, force=True)
    assert state["calls"] == ["md1"]
    assert final_restart(args[0], tmp_path, "production") is None
    assert _prod_traj(d, args[0]) is None
    assert not (d / "md.nc").exists() and not (d / "md2.nc").exists()
    archive = Path(json.loads((d / mdstage.INCOMPLETE).read_text())["archive"])
    assert all((archive / name).read_bytes() == data for name, data in old.items())
    with pytest.raises(RuntimeError, match="--from production --to production --force"):
        prod.run_production(*args)
    state.update(interrupt=None, calls=[])
    prod.run_production(*args, force=True)
    assert state["calls"] == ["md1", "md2", "md3"]
    assert prod.production_complete(d, args[0]) and not (d / mdstage.INCOMPLETE).exists()
    with _nc(d / "md.nc") as variables:
        np.testing.assert_allclose(variables["coordinates"][:], 7.)
    assert all((archive / name).read_bytes() == data for name, data in old.items())
    state["calls"].clear()
    prod.run_production(*args)
    assert not state["calls"]


def test_join_of_segments_that_were_run_again_is_not_reused(tmp_path, monkeypatch):
    """A lost restart made the last segments run again; the join was then interrupted,
    and the next run took the old md.nc, whose times still matched, as finished."""
    from mdflow.analysis import _nc
    prod, args, state = _production(tmp_path, monkeypatch)
    d = tmp_path / "f_pr"
    (d / "md2.rst7").unlink()
    state["offset"] = 7.
    join = prod._concat_segments
    monkeypatch.setattr(prod, "_concat_segments", lambda *a: (_ for _ in ()).throw(RuntimeError("join killed")))
    with pytest.raises(RuntimeError, match="join killed"):
        prod.run_production(*args)
    assert state["calls"] == ["md2", "md3"] and not (d / "md.nc").exists()
    monkeypatch.setattr(prod, "_concat_segments", join)
    state["calls"].clear()
    prod.run_production(*args)
    assert not state["calls"] and prod.production_complete(d, args[0])
    with _nc(d / "md.nc") as variables:
        frames = variables["coordinates"][:]
    np.testing.assert_allclose(frames[:4], 0.)
    np.testing.assert_allclose(frames[4:], 7.)


@pytest.mark.parametrize("failure", ["engine", "native", "concat"])
def test_force_marker_survives_engine_native_and_concat_failure(tmp_path, monkeypatch, failure):
    prod, args, state = _production(tmp_path, monkeypatch)
    if failure == "engine":
        monkeypatch.setattr(prod, "_run", lambda *a: (_ for _ in ()).throw(RuntimeError("engine failed")))
    elif failure == "native":
        monkeypatch.setattr(prod, "_run", lambda *a: None)  # exit 0 without valid outputs
    else:
        monkeypatch.setattr(prod, "_concat_segments", lambda *a: (_ for _ in ()).throw(RuntimeError("concat failed")))
    with pytest.raises(RuntimeError):
        prod.run_production(*args, force=True)
    assert (tmp_path / "f_pr" / mdstage.INCOMPLETE).exists()
    with pytest.raises(RuntimeError, match="interrupted recomputation"):
        prod.run_production(*args)


def test_parameter_change_at_equal_atom_count_and_coordinates_is_rejected(tmp_path, monkeypatch):
    import parmed
    prod, args, state = _production(tmp_path, monkeypatch, split=1)
    parm = args[2]
    before = parmed.load_file(str(parm))
    coords = (tmp_path / "prior.rst7").read_bytes()
    before.atoms[0].mass += 1.
    before.save(str(parm), overwrite=True)
    assert len(parmed.load_file(str(parm)).atoms) == len(before.atoms)
    assert (tmp_path / "prior.rst7").read_bytes() == coords
    with pytest.raises(RuntimeError, match="topology hash.*--from production"):
        prod.run_production(*args)
    assert not state["calls"]


@pytest.mark.parametrize("damage", ["none", "min_topology", "eq_predecessor", "missing_record", "marker"])
def test_from_stage_validates_prerequisite_chain_without_running_it(tmp_path, monkeypatch, damage):
    from test_pipeline_guards import _fake_md_env
    from mdflow import pipeline
    cfg, calls = _fake_md_env(tmp_path, monkeypatch, restraints=False)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage="production")
    calls.clear()
    if damage == "min_topology":
        (tmp_path / "a_top/complex.parm7").write_text("new topology")
    elif damage == "eq_predecessor":
        (tmp_path / "c_eq/md1.rst7").write_text("other restart")
    elif damage == "missing_record":
        (tmp_path / "c_eq/run_record.jsonl").unlink()
    elif damage == "marker":
        (tmp_path / "c_eq" / mdstage.INCOMPLETE).write_text("{}")
    if damage == "none":
        pipeline.run_pipeline(cfg, tmp_path, from_stage="production", to_stage="production")
    else:
        stage = "minimize" if damage == "min_topology" else "equilibrate"
        with pytest.raises(RuntimeError, match=f"--from {stage} --to {stage} --force"):
            pipeline.run_pipeline(cfg, tmp_path, from_stage="production", to_stage="production", force=True)
    assert not calls


@pytest.mark.parametrize("stage,directory,first,second", [
    ("minimize", "b_min", "min1", "min2"),
    ("equilibrate", "c_eq", "md1", "md2"),
    ("rest_pr", "d_rest_pr", "md1", "md2"),
    ("pre_pr", "e_pre_pr", "md1", "md2"),
])
def test_each_stage_rejects_ordinary_resume_after_forced_interruption(
        tmp_path, monkeypatch, stage, directory, first, second):
    from test_pipeline_guards import _fake_md_env
    from mdflow import pipeline, minimize, equilibrate, restrained
    cfg, calls = _fake_md_env(tmp_path, monkeypatch, restraints=True)
    pipeline.run_pipeline(cfg, tmp_path, from_stage="minimize", to_stage=stage)
    d = tmp_path / directory
    old = {p.name: p.read_bytes() for p in d.iterdir() if p.is_file()}
    mod = {"minimize": minimize, "equilibrate": equilibrate,
           "rest_pr": restrained, "pre_pr": restrained}[stage]
    original = mod._run

    def interrupt(cmd, cwd):
        if cmd[cmd.index("-o") + 1] == f"{second}.out":
            raise KeyboardInterrupt("second segment")
        original(cmd, cwd)

    monkeypatch.setattr(mod, "_run", interrupt)
    with pytest.raises(KeyboardInterrupt):
        pipeline.run_pipeline(cfg, tmp_path, from_stage=stage, to_stage=stage, force=True)
    assert (d / f"{first}.rst7").is_file() and not (d / f"{second}.rst7").exists()
    archive = Path(json.loads((d / mdstage.INCOMPLETE).read_text())["archive"])
    assert all((archive / name).read_bytes() == data for name, data in old.items())
    assert pipeline.status(tmp_path, cfg)[stage] is False
    calls.clear()
    with pytest.raises(RuntimeError, match=f"--from {stage} --to {stage} --force"):
        pipeline.run_pipeline(cfg, tmp_path, from_stage=stage, to_stage=stage)
    assert not calls


@pytest.mark.parametrize("stop", ["build", "pdb", "rst7", "parm7"])
def test_forced_prepare_failure_blocks_next_run_and_preserves_previous_outputs(tmp_path, monkeypatch, stop):
    import types
    from mdflow import config, pipeline, topology
    cfg = config._default_config()
    cfg["_root"] = str(tmp_path)
    cfg["input"]["pdb"] = "input.pdb"
    (tmp_path / "input.pdb").write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00\nEND\n")
    a_top = tmp_path / "a_top"
    a_top.mkdir()
    for name in ("complex.parm7", "complex.rst7", "complex.pdb", "prepare_summary.json", "leap.log"):
        (a_top / name).write_text("old " + name)
    old = {p.name: p.read_bytes() for p in a_top.iterdir()}
    fake = types.ModuleType("parmed")
    fake.load_file = lambda *a: types.SimpleNamespace(
        save=lambda name, **k: Path(name).write_text("new"),
        box=[25.0, 25.0, 25.0, 90.0, 90.0, 90.0], coordinates=[[0, 0, 0]], residues=[], atoms=[])
    monkeypatch.setitem(__import__("sys").modules, "parmed", fake)
    monkeypatch.setattr(topology, "_evict_amber_parmed", lambda: None)
    monkeypatch.setattr(topology, "_gmx_exec", lambda: "gmx")
    monkeypatch.setattr(topology, "_grompp_before_ions", lambda cmd, cwd: topology._run(cmd, cwd=cwd))
    monkeypatch.setattr(topology, "_check_final_topology", lambda *a, **k: {"atoms": 1})
    monkeypatch.setattr(topology, "_read_restart", lambda path: types.SimpleNamespace(write=lambda name: None))

    def leap(script, cwd):
        if stop == "build":
            raise RuntimeError("controlled build failure")
        for ext in ("parm7", "rst7", "pdb"):
            (cwd / f"{'solvated' if script == 'leap1.in' else 'final'}.{ext}").write_text("new " + ext)

    def gmx(cmd, cwd, **kwargs):
        if "editconf" in cmd:
            (cwd / "ionized.pdb").write_bytes((tmp_path / "input.pdb").read_bytes())

    monkeypatch.setattr(topology, "_run_tleap", leap)
    monkeypatch.setattr(topology, "_run", gmx)
    replace = topology.os.replace

    def promotion(source, target):
        if Path(source).name == f"final.{stop}":
            raise KeyboardInterrupt("controlled promotion interruption")
        replace(source, target)

    monkeypatch.setattr(topology.os, "replace", promotion)
    with pytest.raises((RuntimeError, KeyboardInterrupt)):
        pipeline.run_pipeline(cfg, tmp_path, to_stage="prepare", force=True)
    assert (a_top / mdstage.INCOMPLETE).exists()
    archive = Path(json.loads((a_top / mdstage.INCOMPLETE).read_text())["archive"])
    assert all((archive / name).read_bytes() == data for name, data in old.items())
    assert pipeline.status(tmp_path, cfg)["prepare"] is False
    for first, last in (("prepare", "prepare"), ("minimize", "minimize")):
        with pytest.raises(RuntimeError, match="--from prepare --to prepare --force"):
            pipeline.run_pipeline(cfg, tmp_path, from_stage=first, to_stage=last)
    monkeypatch.setattr(topology.os, "replace", replace)
    stop = None
    pipeline.run_pipeline(cfg, tmp_path, to_stage="prepare", force=True)
    assert not (a_top / mdstage.INCOMPLETE).exists()
    assert (a_top / "complex.parm7").read_text() == "new parm7"
    assert all((archive / name).read_bytes() == data for name, data in old.items())
    pipeline.run_pipeline(cfg, tmp_path, to_stage="prepare")
