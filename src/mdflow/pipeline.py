"""Stage-aware orchestrator.

Stages run in STAGES order, each from the previous stage's final restart. A stage
keeps segments that finished from the same inputs and resumes at the first
unfinished one; rest_pr and pre_pr are skipped when no restraints are configured.
With input.parm7 the stages before input.start are skipped: the input coordinates
(or, for start: mmpbsa, the input trajectory) feed that stage directly.
"""
from __future__ import annotations

from datetime import datetime, timezone
import errno
import json
import os
import shlex
import socket
import sys
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, List

from . import topology, minimize, equilibrate, restrained, production, mmpbsa, gate, runlog
from . import restraints as rlib
from .config import entry_stage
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
    entry = entry_stage(cfg)
    if stage in STAGE_DIRS and stage not in ("prepare", "mmpbsa") \
            and STAGES.index(stage) < STAGES.index(entry):
        return f"input.start is {entry}"
    if stage not in ("rest_pr", "pre_pr"):
        return None
    if not rlib.has_restraints(cfg):
        return "no restraints configured"
    if not cfg["md"][stage].get("enabled", True):
        return f"md.{stage}.enabled is false"
    return None


def script_options(cfg: Dict) -> Dict:
    """What a submit script needs to know to check only the tools of the stages that run."""
    return {"skip": tuple(s for s in STAGES if skip_reason(cfg, s)),
            "build": not cfg["input"].get("parm7"),
            "gate": cfg["md"]["gate"].get("enabled", True),
            "join": len(prod_stems(cfg)) > 1}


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


def _other_stage_count(cfg: Dict, d: Path, stage: str) -> str:
    """A hint for an equilibration that finished with another number of stages, as the seven NPT
    stages of earlier versions."""
    if stage != "equilibrate":
        return ""
    stems = eq_stems(cfg)
    done = completed_prefix(d, stems)
    if done < 2 or any(d.glob(f"{stems[done]}.*")):
        return ""
    return (f" It holds {done} finished stages, and system.yaml asks for {len(stems)}. If the equilibration was "
            f"complete, give the md.equilibrate.npt_steps and restraint_weights it ran with ({done - 1} NPT stages)")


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
    rep = int(rundir.name[3:]) if rundir.name.startswith("rep") and rundir.name[3:].isdigit() else 1
    # input.parm7: a system built elsewhere. It has no input structure, so no chain
    # IDs; its coordinates feed the stage input.start names (default: minimize).
    imported = bool(cfg["input"].get("parm7"))
    entry = entry_stage(cfg)
    cif_or_pdb = None if imported else a_top / "complex.cif"

    results: Dict[str, str | Dict] = {}
    if imported and end >= STAGES.index(entry):
        reason = skip_reason(cfg, entry)
        if reason:
            raise ValueError(f"input.start is {entry}, but that stage does not run ({reason})")
        if end == STAGES.index("mmpbsa") and not cfg["mmpbsa"].get("ligand_mask"):
            raise ValueError("mmpbsa.ligand_mask is required to run mmpbsa with input.parm7 (the "
                             "AMBER mask of the ligand residues, e.g. ':291'); or stop earlier "
                             "with --to production")

    if not (start == 0 and force):
        check_incomplete(a_top, stage="prepare")

    if start == 0:
        track.begin("prepare")
        if force or not parm.exists():
            build = topology.import_topology if imported else topology.prepare_topology
            results["prepare"] = build(cfg, workdir)
        else:
            topology.check_prepare_reuse(cfg, a_top)
            results["prepare"] = ({"parm": str(parm), "a_top": str(a_top)} if imported else
                                  {"parm": str(parm), "rst": str(a_top / "complex.rst7"),
                                   "cif": str(cif_or_pdb)})
        track.end("prepare", results["prepare"])
    if end == 0:
        return results

    # When prepare was skipped, downstream stages still need parm7/rst7;
    # surface a clear error instead of letting tleap-less pmemd vomit.
    rst = topology.input_coordinates(a_top, rep)
    if not parm.exists() or not (rst.exists() or entry == "mmpbsa"):
        raise RuntimeError(
            f"prepare stage outputs missing in {a_top} ({parm.name}/{rst.name}); "
            f"run --from prepare first."
        )

    # Use the actual PDB supplied to LEaP: a CIF roundtrip can regroup repeated
    # chain IDs and move an interleaved cofactor ahead of the ligand.
    if not imported:
        reference = topology.prepared_reference(a_top)
        if reference.is_file():
            cif_or_pdb = reference

    # new_vel: the stage starts from input.rst7 and draws new velocities
    runners = {
        "minimize": lambda prev, new_vel: minimize.run_minimize(cfg, rundir, parm, prev, force=force),
        "equilibrate": lambda prev, new_vel: equilibrate.run_equilibrate(
            cfg, rundir, parm, prev, cif_or_pdb, force=force, replica=rep),
        "rest_pr": lambda prev, new_vel: restrained.run_rest_pr(
            cfg, rundir, parm, prev, force=force, replica=rep, new_velocities=new_vel),
        "pre_pr": lambda prev, new_vel: restrained.run_pre_pr(
            cfg, rundir, parm, prev, force=force, replica=rep, new_velocities=new_vel),
        "production": lambda prev, new_vel: production.run_production(
            cfg, rundir, parm, prev, force=force, replica=rep, new_velocities=new_vel),
    }
    def _gate_passed() -> None:
        """Equilibration gate, checked once before the first post-eq stage runs."""
        if not cfg["md"]["gate"].get("enabled", True) or "gate" in results:
            return
        if STAGES.index(entry) > STAGES.index("equilibrate"):
            # equilibrated elsewhere: there is no c_eq to measure
            reason = f"input.start is {entry}"
            results["gate"] = f"{SKIPPED}: {reason}"
            track.skipped("gate", reason)
            return
        report = (gate.run_gate(cfg, rundir, a_top, rst) if entry == "equilibrate"
                  else gate.run_gate(cfg, rundir, a_top))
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
            new_vel = imported and stage == entry and topology.draws_velocities(cfg, rst, stage)
            track.begin(stage)
            prev = runners[stage](prev, new_vel)
            if imported and stage == entry:
                track.velocities(stage, new_vel)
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
                f"{rundir / STAGE_DIRS[stage]}; run that stage first or start earlier."
                + _other_stage_count(cfg, d, stage))
        stems = {"minimize": ["min1", "min2"], "equilibrate": eq_stems(cfg),
                 "rest_pr": rest_pr_stems(cfg), "pre_pr": pre_pr_stems(cfg),
                 "production": prod_stems(cfg)}[stage]
        if completed_prefix(d, stems) != len(stems):
            raise RuntimeError(f"--from {from_stage} needs a finished {stage} in {d}; "
                               f"run {redo_cmd(stage)}.")
        check_dependencies(d, stems, parm, prev, stage=stage, engine_name=cfg["md"].get("engine", "pmemd"))
        prev = fin

    if end == STAGES.index("mmpbsa"):
        d_pr = rundir / STAGE_DIRS["production"]
        traj = topology.input_trajectory(cfg, rep) if entry == "mmpbsa" else _prod_traj(d_pr, cfg)
        if traj is None:
            raise RuntimeError(
                f"production in {d_pr} is not complete (every planned segment must "
                f"finish and be joined into md.nc); can't run mmpbsa"
            )
        if not traj.is_file():
            raise FileNotFoundError(f"input.trajectory not found: {traj}")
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
            if changed is None and mmpbsa.trajectory_info(traj)[1]:
                changed = ["processing of the periodic trajectory"]     # no record: before molecules were made whole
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
            # no equilibration by mdflow (input.start after it): no gate either
            out["gate"] = out[stage] if reason else (
                json.loads(g.read_text())["passed"] if g.is_file() else None)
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


def _process_state(pid: int) -> tuple[str | None, str | None]:
    """Read the Linux process state and start tick when available."""
    try:
        fields = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
    except (FileNotFoundError, PermissionError, ProcessLookupError):
        return None, None
    return fields[0], fields[19]


def _owner_stopped(owner: Dict) -> bool:
    pid = owner["pid"]
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return True
    except PermissionError:
        return False
    state, start = _process_state(pid)
    return state == "Z" or bool(start and owner.get("start_tick") and start != owner["start_tick"])


def _lock_owner(holder: Path) -> Dict:
    text = holder.read_text()
    if holder.name == "holder":
        host, pid = text.split()
        return {"host": host, "pid": int(pid)}
    return json.loads(text)


@contextmanager
def _prepare_lock(a_top: Path, wait_s: float = 10.0, give_up_s: float = 7200.0):
    """One replica builds a_top while the others wait."""
    a_top.mkdir(parents=True, exist_ok=True)
    lock = a_top / ".prepare.lock"
    host, pid = socket.gethostname(), os.getpid()
    owner = {"host": host, "pid": pid, "started": datetime.now(timezone.utc).isoformat(),
             "start_tick": _process_state(pid)[1]}
    for key in ("PBS_JOBID", "SLURM_JOB_ID", "JOB_ID"):
        if os.environ.get(key):
            owner["job_id"] = os.environ[key]
            break
    deadline = time.monotonic() + give_up_s
    last_message = None
    # Publish the directory and its owner together. A nonempty lock cannot be replaced.
    with tempfile.TemporaryDirectory(dir=a_top.parent, prefix=".prepare-") as pending:
        pending = Path(pending)
        pending.chmod(a_top.stat().st_mode & 0o777)
        name = f"holder-{pending.name.removeprefix('.prepare-')}"
        (pending / name).write_text(json.dumps(owner) + "\n")
        while True:
            try:
                pending.rename(lock)
                break
            except OSError as exc:
                if exc.errno not in (errno.EEXIST, errno.ENOTEMPTY):
                    raise
            holder = next(lock.glob("holder*"), None)
            current = {}
            try:
                if holder is not None:
                    current = _lock_owner(holder)
            except FileNotFoundError:
                continue
            except (PermissionError, ValueError):
                pass
            if current.get("host") == host and _owner_stopped(current):
                # Delete only the owner we checked. Another process may already hold the lock.
                holder.unlink(missing_ok=True)
                continue
            details = (f"{current['host']} PID {current['pid']}" if current
                       else "an unknown process")
            if current.get("started"):
                details += f", started {current['started']}"
            if current.get("job_id"):
                details += f", job {current['job_id']}"
            message = (f"{lock} is held by {details}. After confirming prepare has stopped, "
                       f"run rm -r -- {shlex.quote(str(lock))}.")
            if message != last_message:
                print(f"[mdflow] Waiting: {message}", file=sys.stderr, flush=True)
                last_message = message
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise RuntimeError(f"Timed out waiting for prepare. {message}")
            time.sleep(min(remaining, wait_s))
        try:
            yield
        finally:
            (lock / name).unlink(missing_ok=True)
            try:
                lock.rmdir()
            except OSError as exc:
                if exc.errno not in (errno.ENOENT, errno.EEXIST, errno.ENOTEMPTY):
                    raise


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
    reason = skip_reason(cfg, "equilibrate")
    if reason:
        raise RuntimeError(f"the equilibration is not run by mdflow ({reason}), so there is "
                           f"nothing for the gate to check")
    for rd in replica_dirs(cfg, workdir, replica):
        if final_restart(cfg, rd, "equilibrate") is None:
            raise RuntimeError(f"{rd / 'c_eq'}: the equilibration has not finished")
        if entry_stage(cfg) == "equilibrate":
            reference = topology.input_coordinates(workdir / "a_top", int(rd.name[3:]))
            out[rd.name] = gate.run_gate(cfg, rd, workdir / "a_top", reference)["passed"]
        else:
            out[rd.name] = gate.run_gate(cfg, rd, workdir / "a_top")["passed"]
    return out
