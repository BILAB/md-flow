"""run.log and status.json: what a run is doing, for whoever watches it.

Each run directory (repNN/, or the work directory for prepare) gets
- run.log, appended one JSON object per line: `ts`, `event`, `stage` and the fields of the
  event (pipeline_start, stage_start, segment_start, segment_done, stage_done, stage_skipped,
  gate, failed, interrupted, pipeline_done);
- status.json, rewritten at every change: `state` (running | failed | done), `stage`,
  `segment`, `updated`, `host`, `pid`, and `error` when the run failed.

A run killed from outside (walltime, node loss) cannot say so: its status.json stays
`running` with an old `updated` and no process behind `pid` on `host`. mdflow takes no decision
from these files, and a failure to write them is a warning, never a failed run.
"""
from __future__ import annotations

import datetime
import json
import os
import socket
import sys
from pathlib import Path
from typing import Any, Dict

LOG = "run.log"
STATUS = "status.json"
_warned = False


def _now() -> str:
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def _warn(what: str, err: Exception) -> None:
    global _warned
    if not _warned:
        _warned = True
        print(f"[mdflow] warning: cannot write {what}: {err}", flush=True, file=sys.stderr)


def event(rundir: Path, name: str, stage: str | None = None, **fields: Any) -> None:
    """Append one event to rundir/run.log."""
    rec: Dict[str, Any] = {"ts": _now(), "event": name}
    if stage:
        rec["stage"] = stage
    rec.update(fields)
    try:
        with open(Path(rundir) / LOG, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec, default=str) + "\n")
    except OSError as e:
        _warn(LOG, e)


def status(rundir: Path, state: str, stage: str | None = None, **fields: Any) -> None:
    """Rewrite rundir/status.json."""
    rec: Dict[str, Any] = {"state": state, "stage": stage, "updated": _now(),
                           "host": socket.gethostname(), "pid": os.getpid()}
    rec.update(fields)
    path = Path(rundir) / STATUS
    tmp = path.with_suffix(".json.tmp")
    try:
        tmp.write_text(json.dumps(rec, indent=2, default=str) + "\n", encoding="utf-8")
        os.replace(tmp, path)
    except OSError as e:
        _warn(STATUS, e)


def segment(rundir: Path, name: str, stage: str, stem: str) -> None:
    """A segment of an MD stage starts or finishes."""
    event(rundir, name, stage, segment=stem)
    status(rundir, "running", stage, segment=stem)


class Tracker:
    """The events of one run_pipeline call on one run directory."""

    def __init__(self, rundir: Path):
        self.rundir = Path(rundir)
        self.stage: str | None = None

    def start(self, from_stage: str, to_stage: str, force: bool) -> None:
        from . import __version__
        event(self.rundir, "pipeline_start", from_stage=from_stage, to_stage=to_stage,
              force=force, mdflow=__version__)
        status(self.rundir, "running")

    def begin(self, stage: str) -> None:
        self.stage = stage
        event(self.rundir, "stage_start", stage)
        status(self.rundir, "running", stage)

    def end(self, stage: str, result: Any) -> None:
        event(self.rundir, "stage_done", stage, result=result)

    def velocities(self, stage: str, drawn: bool) -> None:
        """What the first stage after input.rst7 did, written by the run that did it."""
        event(self.rundir, "velocities", stage, source="drawn" if drawn else "input.rst7")

    def skipped(self, stage: str, reason: str) -> None:
        event(self.rundir, "stage_skipped", stage, reason=reason)

    def gate(self, report: Dict) -> None:
        self.stage = "gate"
        failed = {k: (v.get("reasons") or v.get("note") or True)
                  for k, v in report["criteria"].items() if v["pass"] is False}
        event(self.rundir, "gate", "equilibrate", result="ACCEPT" if report["passed"] else "REJECT",
              failed=failed)

    def failed(self, exc: BaseException) -> None:
        interrupted = isinstance(exc, KeyboardInterrupt)
        error = {"type": type(exc).__name__, "message": str(exc)[:2000]}
        seg = None
        try:        # the segment that was running, from the last status of this stage
            last = json.loads((self.rundir / STATUS).read_text())
            seg = last.get("segment") if last.get("stage") == self.stage else None
        except (OSError, ValueError):
            pass
        event(self.rundir, "interrupted" if interrupted else "failed", self.stage,
              segment=seg, error=error)
        status(self.rundir, "failed", self.stage, segment=seg, error=error)

    def done(self, results: Dict) -> None:
        event(self.rundir, "pipeline_done", results=list(results))
        status(self.rundir, "done", self.stage)
