"""Stage-aware orchestrator.

Stages run in STAGES order, each from the previous stage's final restart. A stage
keeps segments that finished from the same inputs and resumes at the first
unfinished one; rest_pr and pre_pr are skipped when no restraints are configured.
"""
from __future__ import annotations

import json
import os
import shutil
import socket
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, List

from . import topology, minimize, equilibrate, restrained, production, mmpbsa, gate, runlog
from . import restraints as rlib
from .mdstage import INCOMPLETE, check_dependencies, check_incomplete
from .completion import (completed_prefix, eq_stems, pre_pr_stems, prod_stems,
                         redo_cmd, rest_pr_stems, stage_finished)


STAGES = ["prepare", "minimize", "equilibrate", "rest_pr", "pre_pr", "production", "mmpbsa"]

# directory names sort in execution order
STAGE_DIRS = {
    "prepare": "a_top", "minimize": "b_min", "equilibrate": "c_eq",
    "rest_pr": "d_rest_pr", "pre_pr": "e_pre_pr", "production": "f_pr", "mmpbsa": "g_mmpbsa",
}

SKIPPED = "skipped"


def skip_reason(cfg: Dict, stage: str) -> str | None:
    """Why `stage` does not run for this config, or None."""
    if stage not in ("rest_pr", "pre_pr"):
        return None
    if not rlib.has_restraints(cfg):
        return "no restraints configured"
    if not cfg["md"][stage].get("enabled", True):
        return f"md.{stage}.enabled is false"
    return None


def _eq_done(eq_dir: Path, cfg: Dict | None = None) -> Path | None:
    """Final restart of the equilibration, or None unless EVERY configured stage
    finished (its .out ends with pmemd's timing block). A restart appears every
    ntwr steps while pmemd is still running, so its presence proves nothing."""
    if (eq_dir / INCOMPLETE).exists():
        return None
    stems = eq_stems(cfg or {})
    if completed_prefix(eq_dir, stems) < len(stems):
        return None
    return eq_dir / f"{stems[-1]}.rst7"


def _prod_complete(d_pr: Path, cfg: Dict | None = None) -> bool:
    """Every planned segment and the joined md.nc pass native-content checks."""
    return not (d_pr / INCOMPLETE).exists() and production.production_complete(d_pr, cfg or {})


def _prod_traj(d_pr: Path, cfg: Dict | None = None) -> Path | None:
    return d_pr / "md.nc" if _prod_complete(d_pr, cfg) else None


def _prod_rst(d_pr: Path, cfg: Dict | None = None) -> Path | None:
    return d_pr / f"{prod_stems(cfg or {})[-1]}.rst7" if _prod_complete(d_pr, cfg) else None


def final_restart(cfg: Dict, rundir: Path, stage: str) -> Path | None:
    """The restart a finished `stage` hands to the next one, or None."""
    d = Path(rundir) / STAGE_DIRS[stage]
    if (d / INCOMPLETE).exists():
        return None
    if stage == "minimize":
        return d / "min2.rst7" if stage_finished(d, "min2") else None
    if stage == "equilibrate":
        return _eq_done(d, cfg)
    if stage == "production":
        return _prod_rst(d, cfg)
    stems = rest_pr_stems(cfg) if stage == "rest_pr" else pre_pr_stems(cfg)
    return d / f"{stems[-1]}.rst7" if completed_prefix(d, stems) == len(stems) else None


def run_pipeline(cfg: Dict, workdir: Path, from_stage: str = "prepare",
                 to_stage: str = "mmpbsa", force: bool = False,
                 rundir: Path | None = None) -> Dict:
    """Run `from_stage`..`to_stage`. a_top lives in `workdir`; the MD stages in
    `rundir` (default: `workdir`). What the run does goes to rundir/run.log and
    rundir/status.json (runlog.py), including the stage and the reason it failed."""
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    rundir = Path(rundir).resolve() if rundir else workdir
    rundir.mkdir(parents=True, exist_ok=True)
    track = runlog.Tracker(rundir)
    track.start(from_stage, to_stage, force)
    try:
        results = _run_pipeline(cfg, workdir, from_stage, to_stage, force, rundir, track)
    except (Exception, KeyboardInterrupt) as e:
        track.failed(e)
        raise
    track.done(results)
    return results


def _run_pipeline(cfg: Dict, workdir: Path, from_stage: str, to_stage: str, force: bool,
                  rundir: Path, track: runlog.Tracker) -> Dict:
    if from_stage not in STAGES:
        raise ValueError(f"from_stage must be one of {STAGES}")
    if to_stage not in STAGES:
        raise ValueError(f"to_stage must be one of {STAGES}")
    start = STAGES.index(from_stage)
    end = STAGES.index(to_stage)
    if start > end:
        raise ValueError(f"start stage {from_stage!r} follows end stage {to_stage!r}")

    a_top = workdir / "a_top"
    parm = a_top / "complex.parm7"
    rst = a_top / "complex.rst7"
    cif_or_pdb = a_top / "complex.cif"

    results: Dict[str, str | Dict] = {}

    if not (start == 0 and force):
        check_incomplete(a_top, stage="prepare")

    if start == 0:
        track.begin("prepare")
        if force or not parm.exists():
            results["prepare"] = topology.prepare_topology(cfg, workdir)
        else:
            topology.check_prepare_reuse(cfg, a_top)
            results["prepare"] = {"parm": str(parm), "rst": str(rst), "cif": str(cif_or_pdb)}
        track.end("prepare", results["prepare"])
    if end == 0:
        return results

    # When prepare was skipped, downstream stages still need parm7/rst7;
    # surface a clear error instead of letting tleap-less pmemd vomit.
    if not parm.exists() or not rst.exists():
        raise RuntimeError(
            f"prepare stage outputs missing in {a_top} ({parm.name}/{rst.name}); "
            f"run --from prepare first."
        )

    # Use the actual PDB supplied to LEaP: a CIF roundtrip can regroup repeated
    # chain IDs and move an interleaved cofactor ahead of the ligand.
    original_pdb = a_top / "complex_orig.pdb"
    if original_pdb.is_file():
        cif_or_pdb = original_pdb

    rep = int(rundir.name[3:]) if rundir.name.startswith("rep") and rundir.name[3:].isdigit() else 1
    runners = {
        "minimize": lambda prev: minimize.run_minimize(cfg, rundir, parm, prev, force=force),
        "equilibrate": lambda prev: equilibrate.run_equilibrate(cfg, rundir, parm, prev, cif_or_pdb,
                                                                force=force, replica=rep),
        "rest_pr": lambda prev: restrained.run_rest_pr(cfg, rundir, parm, prev, force=force, replica=rep),
        "pre_pr": lambda prev: restrained.run_pre_pr(cfg, rundir, parm, prev, force=force, replica=rep),
        "production": lambda prev: production.run_production(cfg, rundir, parm, prev, force=force,
                                                             replica=rep),
    }
    def _gate_passed() -> None:
        """Equilibration gate, checked once before the first post-eq stage runs."""
        if not cfg["md"]["gate"].get("enabled", True) or "gate" in results:
            return
        report = gate.run_gate(cfg, rundir, a_top)
        results["gate"] = "ACCEPT" if report["passed"] else "REJECT"
        track.gate(report)
        if not report["passed"]:
            failed = [k for k, v in report["criteria"].items() if v["pass"] is False]
            raise RuntimeError(
                f"equilibration gate rejected {rundir / 'c_eq'} ({', '.join(failed)}); see "
                f"c_eq/gate.json. Fix the model, or set md.gate.enabled: false to go on anyway.")

    prev = rst
    for stage in ("minimize", "equilibrate", "rest_pr", "pre_pr", "production"):
        idx = STAGES.index(stage)
        if idx > end:
            break
        reason = skip_reason(cfg, stage)
        if reason:
            if idx >= start:
                results[stage] = f"{SKIPPED}: {reason}"
                track.skipped(stage, reason)
            continue
        if idx >= start:
            if idx > STAGES.index("equilibrate"):
                _gate_passed()
            track.begin(stage)
            prev = runners[stage](prev)
            results[stage] = str(prev)
            track.end(stage, prev)
            continue
        # a stage before --from: it must have finished, since the next stage
        # continues from its restart (min2.rst7 has no velocities, a partial
        # equilibration is not an equilibration)
        d = rundir / STAGE_DIRS[stage]
        check_incomplete(d, stage=stage)
        fin = final_restart(cfg, rundir, stage)
        if fin is None:
            raise RuntimeError(
                f"--from {from_stage} needs a finished {stage} in "
                f"{rundir / STAGE_DIRS[stage]}; run that stage first or start earlier.")
        stems = {"minimize": ["min1", "min2"], "equilibrate": eq_stems(cfg),
                 "rest_pr": rest_pr_stems(cfg), "pre_pr": pre_pr_stems(cfg),
                 "production": prod_stems(cfg)}[stage]
        if completed_prefix(d, stems) != len(stems):
            raise RuntimeError(f"--from {from_stage} needs a finished {stage} in {d}; "
                               f"run {redo_cmd(stage)}.")
        check_dependencies(d, stems, parm, prev, stage=stage)
        prev = fin

    if end == STAGES.index("mmpbsa"):
        d_pr = rundir / STAGE_DIRS["production"]
        traj = _prod_traj(d_pr, cfg)
        if traj is None:
            raise RuntimeError(
                f"production in {d_pr} is not complete (every planned segment must "
                f"finish and be joined into md.nc); can't run mmpbsa"
            )
        # idempotent check: every requested decomp must have its DECOMP_*.dat,
        # not just the canonical RESULTS_MMPBSA.dat (which a stale run from
        # the pre-split implementation could have left behind alone).
        e_mm = rundir / STAGE_DIRS["mmpbsa"]
        decomp = cfg["mmpbsa"]["decomp"]
        suffix_map = {2: "PER_RESIDUE", 4: "PAIRWISE"}
        all_done = (e_mm / "RESULTS_MMPBSA.dat").exists() and all(
            (e_mm / f"DECOMP_MMPBSA_{suffix_map.get(d, f'DECOMP{d}')}.dat").exists()
            for d in decomp
        )
        method = cfg["mmpbsa"].get("method", "gb")
        header = "POISSON BOLTZMANN" if method == "pb" else "GENERALIZED BORN"
        if all_done and not force and header not in (
                e_mm / "RESULTS_MMPBSA.dat").read_text(errors="replace").upper():
            raise RuntimeError(f"{e_mm} holds results of another method than mmpbsa.method: "
                               f"{method}. To replace them run {redo_cmd('mmpbsa')}.")
        if all_done and not force:
            changed = mmpbsa.changed_inputs(e_mm, mmpbsa.inputs_fingerprint(cfg, parm, traj))
            if changed:
                raise RuntimeError(f"{e_mm} holds results made with other {', '.join(changed)} "
                                   f"than the current ones. To replace them run {redo_cmd('mmpbsa')}.")
        track.begin("mmpbsa")
        if force or not all_done:
            results["mmpbsa"] = mmpbsa.run_mmpbsa(cfg, rundir, parm, traj, cif_or_pdb)
        else:
            results["mmpbsa"] = str(e_mm / "RESULTS_MMPBSA.dat")
        track.end("mmpbsa", results["mmpbsa"])

    return results


def status(workdir: Path, cfg: Dict | None = None, rundir: Path | None = None) -> Dict[str, object]:
    """Per stage: True (finished), False, or 'skipped: <reason>'."""
    from . import config as cfgmod
    cfg = cfg or cfgmod._default_config()
    workdir = Path(workdir).resolve()
    rundir = Path(rundir).resolve() if rundir else workdir
    out: Dict[str, object] = {"prepare": (workdir / "a_top" / "complex.parm7").exists()
                              and not (workdir / "a_top" / INCOMPLETE).exists()}
    for stage in ("minimize", "equilibrate", "rest_pr", "pre_pr", "production"):
        reason = skip_reason(cfg, stage)
        out[stage] = f"{SKIPPED}: {reason}" if reason else final_restart(cfg, rundir, stage) is not None
        if stage == "equilibrate":
            g = rundir / "c_eq" / "gate.json"
            out["gate"] = json.loads(g.read_text())["passed"] if g.is_file() else None
    out["mmpbsa"] = (rundir / STAGE_DIRS["mmpbsa"] / "RESULTS_MMPBSA.dat").exists()
    return out


# ---------------------------------------------------------------------------
# replicas: a_top is shared, every replica runs minimize.. in its own repNN/
# ---------------------------------------------------------------------------

def replica_dirs(cfg: Dict, workdir: Path, replica: int | None = None) -> List[Path]:
    n = int(cfg.get("replicas", 1))
    if n < 1:
        raise ValueError(f"replicas must be >= 1, got {n}")
    if replica is not None:
        if not 1 <= int(replica) <= n:
            raise ValueError(f"replica {replica} is outside 1..{n} (replicas: {n})")
        return [Path(workdir) / f"rep{int(replica):02d}"]
    return [Path(workdir) / f"rep{r:02d}" for r in range(1, n + 1)]


@contextmanager
def _prepare_lock(a_top: Path, wait_s: float = 10.0, give_up_s: float = 7200.0):
    """One replica job builds a_top while the others wait for it; mkdir is atomic
    on NFS where flock can hang."""
    a_top.mkdir(parents=True, exist_ok=True)
    lock = a_top / ".prepare.lock"
    waited = 0.0
    while True:
        try:
            lock.mkdir()
            break
        except FileExistsError:
            if waited >= give_up_s:
                raise RuntimeError(f"{lock} held for over {give_up_s:.0f} s; if no prepare is "
                                   f"running, remove it and resubmit")
            time.sleep(wait_s)
            waited += wait_s
    try:
        (lock / "holder").write_text(f"{socket.gethostname()} {os.getpid()}\n")
        yield
    finally:
        shutil.rmtree(lock, ignore_errors=True)


def run_replicas(cfg: Dict, workdir: Path, from_stage: str = "prepare",
                 to_stage: str = "mmpbsa", force: bool = False,
                 replica: int | None = None) -> Dict:
    """prepare once in `workdir`, then from_stage..to_stage for each replica
    (or only `replica`) in workdir/repNN."""
    workdir = Path(workdir).resolve()
    if from_stage not in STAGES or to_stage not in STAGES:
        raise ValueError(f"stages must be among {STAGES}")
    results: Dict[str, object] = {}
    md_from = from_stage
    if from_stage == "prepare":
        with _prepare_lock(workdir / "a_top"):
            results.update(run_pipeline(cfg, workdir, "prepare", "prepare", force=force))
        if to_stage == "prepare":
            return results
        md_from = "minimize"
    for rd in replica_dirs(cfg, workdir, replica):
        results[rd.name] = run_pipeline(cfg, workdir, md_from, to_stage, force=force, rundir=rd)
    return results


def status_replicas(workdir: Path, cfg: Dict, replica: int | None = None) -> Dict[str, object]:
    workdir = Path(workdir).resolve()
    out: Dict[str, object] = {"prepare": (workdir / "a_top" / "complex.parm7").exists()
                              and not (workdir / "a_top" / INCOMPLETE).exists()}
    for rd in replica_dirs(cfg, workdir, replica):
        st = status(workdir, cfg, rundir=rd)
        st.pop("prepare")
        out[rd.name] = st
    return out


def gate_replicas(cfg: Dict, workdir: Path, replica: int | None = None) -> Dict[str, bool]:
    """Run the equilibration gate for each replica whose equilibration finished."""
    workdir = Path(workdir).resolve()
    out: Dict[str, bool] = {}
    for rd in replica_dirs(cfg, workdir, replica):
        if final_restart(cfg, rd, "equilibrate") is None:
            raise RuntimeError(f"{rd / 'c_eq'}: the equilibration has not finished")
        out[rd.name] = gate.run_gate(cfg, rd, workdir / "a_top")["passed"]
    return out
