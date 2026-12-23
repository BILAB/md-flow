"""Run a chain of pmemd segments in one stage directory.

Shared by equilibrate, rest_pr, pre_pr and production: each segment starts from
the previous one's restart, finished segments are kept when their inputs are
unchanged, and the run resumes at the first unfinished one.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import re
import shutil
import socket
import sys
import tempfile
from pathlib import Path
from typing import Callable, Dict, List

from . import __version__, render, runlog
from .completion import check_reuse, completed_prefix, redo_cmd, stage_finished

_STAGE_CODE = {"equilibrate": 1, "rest_pr": 2, "pre_pr": 3, "production": 4}


def segment_seed(cfg: Dict, replica: int, stage: str, index: int) -> int:
    """pmemd `ig` for segment `index` (1-based) of `stage` in `replica`.

    With md.seed set to a non-negative base, every segment gets its own fixed
    seed; otherwise -1 (pmemd draws one from the clock and prints it, see
    run_record.jsonl)."""
    base = (cfg.get("md") or {}).get("seed")
    if base is None or int(base) < 0:
        return -1
    return int(base) + 100000 * int(replica) + 1000 * _STAGE_CODE[stage] + int(index)


def _sha256(path: Path) -> str | None:
    if not path.is_file():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


_SEED_USED = re.compile(r"Setting random seed to\s+(\d+)")


def record_run(d: Path, stem: str, cmd: List[str], files: Dict[str, Path],
               *, engine_name: str | None = None) -> None:
    """Append what this segment actually ran with to d/run_record.jsonl."""
    out = (d / f"{stem}.out").read_text(errors="replace") if (d / f"{stem}.out").is_file() else ""
    m = _SEED_USED.search(out)
    ig = re.search(r"\big\s*=\s*(-?\d+)", (d / f"{stem}.in").read_text()) if (d / f"{stem}.in").is_file() else None
    rec = {
        "stem": stem,
        "finished": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "host": socket.gethostname(),
        "mdflow": __version__,
        "argv": cmd,
        "engine": shutil.which(cmd[0]) or cmd[0],
        "engine_name": engine_name,
        "ig": int(ig.group(1)) if ig else None,
        "seed_used": int(m.group(1)) if m else (int(ig.group(1)) if ig and int(ig.group(1)) >= 0 else None),
        "sha256": {name: _sha256(Path(p)) for name, p in files.items()},
    }
    with open(d / "run_record.jsonl", "a") as fh:
        fh.write(json.dumps(rec) + "\n")


INCOMPLETE = ".recompute_incomplete.json"


def check_incomplete(d: Path, *, stage: str) -> None:
    if (d / INCOMPLETE).exists():
        raise RuntimeError(f"{d}: interrupted recomputation; old outputs are archived. "
                           f"To redo this stage run {redo_cmd(stage)}.")


def begin_recompute(d: Path, *, stage: str, keep: set[str] | None = None) -> None:
    """Mark first, then rename old artifacts out of the active stage directory.

    A crash even halfway through archiving leaves the marker in place. The
    prepare lock and explicitly configured source files stay at their paths.
    """
    archive_root = d / ".previous"
    archive_root.mkdir(exist_ok=True)
    archive = Path(tempfile.mkdtemp(prefix="run-", dir=archive_root))
    excluded = {INCOMPLETE, ".previous", ".prepare.lock", *(keep or set())}
    old = [p for p in d.iterdir() if p.name not in excluded]
    record = json.dumps({"stage": stage, "started": datetime.datetime.now().astimezone().isoformat(),
                         "archive": str(archive), "artifacts": sorted(p.name for p in old)}, indent=2) + "\n"
    render.atomic_write_text(d / INCOMPLETE, record)
    render.atomic_write_text(archive / "archive_record.json", record)
    for p in old:
        os.replace(p, archive / p.name)


def finish_recompute(d: Path) -> None:
    (d / INCOMPLETE).unlink(missing_ok=True)


def _record_engine(record: dict, out: Path | None = None) -> str:
    if record.get("engine_name"):
        return record["engine_name"]
    argv = record.get("argv") or []
    if "mdflow.openmm_engine" in argv:
        return "openmm"
    for arg in [record.get("engine") or "", *argv]:
        name = Path(arg).name.lower().split(".")[0]
        if name in {"pmemd", "sander"}:
            return name
    if out is not None and out.is_file():
        with out.open(errors="replace") as stream:
            header = stream.read(4096).split("File Assignments:", 1)[0]
        if "OpenMM engine" in header:
            return "openmm"
        match = re.search(r"^\s*Amber\s+\S+\s+(SANDER|PMEMD)\b|"
                          r"^\|\s+Executable path:.*?\b(sander|pmemd)\b", header, re.I | re.M)
        if match:
            return (match[1] or match[2]).lower()
    return "unknown"


def check_dependencies(d: Path, stems: List[str], parm: Path, start: Path, *,
                       stage: str, engine_name: str | None = None) -> None:
    """Require the latest record of every reused segment to prove its inputs."""
    if not stems:
        return
    try:
        records = {}
        for line in (d / "run_record.jsonl").read_text().splitlines():
            rec = json.loads(line)
            if not isinstance(rec, dict) or not isinstance(rec.get("sha256"), dict):
                raise ValueError("malformed run record")
            records[rec["stem"]] = rec
        topology_hash = _sha256(Path(parm))
        for i, stem in enumerate(stems):
            predecessor = Path(start) if i == 0 else d / f"{stems[i - 1]}.rst7"
            rec = records[stem]
            if engine_name is not None:
                previous = _record_engine(rec, d / f"{stem}.out")
                if engine_name != previous:
                    remedy = ("Use a new output directory." if previous == "unknown" else
                              f"Use a new output directory or set md.engine: {previous}.")
                    raise RuntimeError(f"{stem}: recorded engine is {previous}, but md.engine is "
                                       f"{engine_name}. {remedy}")
            hashes = rec["sha256"]
            if not topology_hash or hashes.get("parm7") != topology_hash:
                raise ValueError(f"{stem}: topology hash is missing or differs")
            start_hash = _sha256(predecessor)
            if not start_hash or hashes.get("start") != start_hash:
                raise ValueError(f"{stem}: starting-coordinate hash is missing or differs from {predecessor.name}")
            if "imaged_start" in hashes and hashes["imaged_start"] != _sha256(d / f"{stem}.imaged.rst7"):
                raise ValueError(f"{stem}: imaged starting-coordinate hash is missing or differs")
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise RuntimeError(f"{d}: cannot reuse {stage}: missing, ambiguous or changed run provenance "
                           f"({exc}). To redo this stage run {redo_cmd(stage)}.") from exc


def run_segments(d: Path, stems: List[str], inputs: Dict[str, str], parm: Path,
                 start_rst: Path, engine: List[str] | Callable[[], List[str]],
                 run: Callable[[List[str], Path], None],
                 *, force: bool = False, aux: Dict[str, str] | None = None,
                 ref: bool = False, label: str = "stage", validate: Callable = stage_finished,
                 finalize: Callable[[int], None] | None = None,
                 engine_name: str | None = None) -> int:
    """Run `stems` in order in `d`; return how many were already finished.

    `inputs` maps each stem to its rendered .in text; `aux` maps every other file
    the stems read (disang.rst, dist3.rst, ...) to its text. `ref` passes each
    segment's starting coordinates as the positional-restraint reference.
    `engine` is the argv prefix, or a function returning it that is called only
    when a segment has to run: a finished stage is then checked on a machine
    without the MD engine (MM/PBSA on another host than the MD).
    """
    aux = aux or {}
    if force:
        if callable(engine) and stems:
            engine = engine()       # a missing engine stops the rerun before the old outputs move
        begin_recompute(d, stage=label)
    else:
        check_incomplete(d, stage=label)
    n_done = 0 if force else completed_prefix(d, stems, check=validate)
    if n_done:
        print(f"[mdflow] {label}: {n_done}/{len(stems)} segments already finished",
              flush=True, file=sys.stderr)
    check_dependencies(d, stems[:n_done], parm, start_rst, stage=label, engine_name=engine_name)
    check_reuse(d, stems[:n_done], inputs, aux, stage=label)
    for name, text in aux.items():
        render.atomic_write_text(d / name, text)
    for i in range(n_done, len(stems)):
        stem = stems[i]
        if callable(engine):
            engine = engine()
        rst_in = start_rst if i == 0 else d / f"{stems[i - 1]}.rst7"
        coordinates = rst_in
        reference = rst_in if ref else None
        if (ref or aux) and _record_engine({"argv": engine}) in {"sander", "pmemd"}:
            from .restraints import image_amber_restraints
            coordinates, reference = image_amber_restraints(
                parm, rst_in, inputs[stem], d, stem, reference)
        render.atomic_write_text(d / f"{stem}.in", inputs[stem])
        cmd = [*engine, "-O", "-i", f"{stem}.in", "-o", f"{stem}.out",
               "-p", str(parm), "-c", str(coordinates)]
        if ref:
            cmd += ["-ref", str(reference)]
        cmd += ["-r", f"{stem}.rst7", "-x", f"{stem}.nc", "-inf", f"{stem}.info"]
        runlog.segment(d.parent, "segment_start", label, stem)
        run(cmd, d)
        if not validate(d, stem):
            raise RuntimeError(f"{stem}: the MD engine exited 0 but output/restart/trajectory "
                               "failed completion validation")
        record_run(d, stem, cmd, {"in": d / f"{stem}.in", "parm7": Path(parm), "start": Path(rst_in),
                                  "rst7": d / f"{stem}.rst7",
                                  **({"imaged_start": coordinates} if coordinates != rst_in else {}),
                                  **{name: d / name for name in aux}}, engine_name=engine_name)
        runlog.segment(d.parent, "segment_done", label, stem)
    if finalize is not None:
        finalize(n_done)
    finish_recompute(d)
    return n_done
