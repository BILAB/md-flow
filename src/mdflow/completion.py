"""Decide whether a pmemd or sander run finished, from the run's own output.

pmemd rewrites the restart every `ntwr` steps while it is still running, so a
restart on disk says nothing about completion; the timing block the engine
prints at the very end of a successful run does.
"""
from __future__ import annotations

from pathlib import Path
import re
from typing import Callable, Dict, List

from . import defaults

# Last block of every successful run: pmemd (serial, MPI, CUDA; MD and
# minimisation; MPI builds print "Master Total wall time"), and sander, whose
# timing block ends with "Run   done at" instead.
DONE_MARKERS = ("Total wall time", "Run   done at")
_TAIL_BYTES = 16384


def pmemd_finished(out_path: str | Path) -> bool:
    p = Path(out_path)
    if not p.is_file():
        return False
    with open(p, "rb") as fh:
        size = fh.seek(0, 2)
        fh.seek(max(0, size - _TAIL_BYTES))
        tail = fh.read().decode("utf-8", "replace")
    return any(m in tail for m in DONE_MARKERS)


def stage_finished(dirpath: str | Path, stem: str) -> bool:
    """`stem`.out carries the timing block and `stem`.rst7 is non-empty."""
    d = Path(dirpath)
    rst = d / f"{stem}.rst7"
    return pmemd_finished(d / f"{stem}.out") and rst.is_file() and rst.stat().st_size > 0


def completed_prefix(dirpath: str | Path, stems: List[str],
                     check: Callable = stage_finished) -> int:
    """How many of `stems`, counted from the first, finished in order."""
    n = 0
    for stem in stems:
        if not check(dirpath, stem):
            break
        n += 1
    return n


def trajectory_summary(path: Path, natoms: int, expected_frames: int | None = None,
                       need_time: bool = True):
    """Read actual NetCDF records, including filled/truncated/nonfinite coordinates.

    Returns the time of each frame. Without `need_time` (MM/PBSA of a trajectory from
    elsewhere, which counts frames) the times are not checked, since a converted
    trajectory may have none and one joined from several runs may start over; the
    frame numbers are returned."""
    import numpy as np
    from .analysis import _nc
    with _nc(path) as variables:
        coordinates = variables.get("coordinates")
        if coordinates is None or coordinates.shape[1:] != (natoms, 3):
            raise ValueError(f"Trajectory atom count does not match restart/topology: {path}")
        count = coordinates.shape[0]
        if not count or (expected_frames is not None and count != expected_frames):
            raise ValueError(f"Trajectory frame count {count} differs from expected {expected_frames}: {path}")
        for start in range(0, count, 128):
            xyz = np.asanyarray(coordinates[start:start + 128])
            if np.ma.is_masked(xyz) or not np.isfinite(xyz).all():
                raise ValueError(f"Invalid trajectory coordinates: {path}")
        if not need_time:
            return np.arange(1, count + 1, dtype=float)
        if "time" not in variables:
            raise ValueError(f"Trajectory has no native time records: {path}")
        times = np.asarray(variables["time"][:], dtype=float).copy()
        if times.shape != (count,) or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
            raise ValueError(f"Invalid trajectory time records: {path}")
    return times


def check_production_segment(directory: Path, stem: str, parm: Path | None = None):
    """Require the requested final MD step, restart and every expected native frame."""
    import numpy as np
    from .topology import _evict_amber_parmed
    _evict_amber_parmed()
    from parmed.amber import Rst7
    directory = Path(directory)
    if not stage_finished(directory, stem):
        raise ValueError(f"{stem}: missing final timing block or restart")
    text = (directory / f"{stem}.in").read_text()
    settings = {}
    for key in ("nstlim", "ntwx", "dt"):
        match = re.search(rf"\b{key}\s*=\s*([-+0-9.eEdD]+)", text, re.I)
        if match is None:
            raise ValueError(f"{stem}: no {key} in production input")
        settings[key] = float(match[1].replace("D", "e").replace("d", "e"))
    steps, stride, dt = int(settings["nstlim"]), int(settings["ntwx"]), settings["dt"]
    if steps <= 0 or stride <= 0 or dt <= 0:
        raise ValueError(f"{stem}: production has no expected trajectory frames")
    output = (directory / f"{stem}.out").read_text(errors="replace")
    if re.search(r"^\s*(?:Error:|ERROR\b|FATAL\b)", output, re.M):
        raise ValueError(f"{stem}: MD output reports an error")
    final = re.findall(r"NSTEP\s*=\s*(\d+)\s+TIME\(PS\)\s*=\s*([-+0-9.eE]+)", output)
    if not final or int(final[-1][0]) != steps:
        raise ValueError(f"{stem}: final NSTEP differs from requested {steps}")
    restart = Rst7.open(str(directory / f"{stem}.rst7"))
    xyz = np.asarray(restart.coordinates)
    if not np.isfinite(xyz).all():
        raise ValueError(f"{stem}: nonfinite restart coordinates")
    if parm is not None:
        import parmed
        if restart.natom != len(parmed.load_file(str(parm)).atoms):
            raise ValueError(f"{stem}: restart/topology atom count differs")
    times = trajectory_summary(directory / f"{stem}.nc", restart.natom, steps // stride)
    end_time = float(final[-1][1])
    if restart.time is not None and not np.isclose(restart.time, end_time, atol=1e-3, rtol=1e-7):
        raise ValueError(f"{stem}: restart time differs from final output time")
    expected_times = end_time - steps * dt + np.arange(1, len(times) + 1) * stride * dt
    if not np.allclose(times, expected_times, atol=1e-3, rtol=1e-7):
        raise ValueError(f"{stem}: native trajectory times are discontinuous or incomplete")
    return times, restart.natom


def production_segment_finished(directory: Path, stem: str) -> bool:
    try:
        check_production_segment(directory, stem)
    except (OSError, ValueError, KeyError, TypeError, IndexError):
        return False
    return True


def eq_stems(cfg: Dict) -> List[str]:
    eq = (cfg.get("md") or {}).get("equilibrate") or defaults.DEFAULT_EQUIL
    return [f"md{i}" for i in range(1, 2 + len(eq.get("npt_steps", defaults.DEFAULT_EQUIL["npt_steps"])))]


def _section(cfg: Dict, name: str, default: Dict) -> Dict:
    return (cfg.get("md") or {}).get(name) or default


def segment_stems(n_seg: int) -> List[str]:
    """`md` for a single segment, else md1..mdN."""
    n_seg = max(1, int(n_seg))
    return ["md"] if n_seg == 1 else [f"md{i}" for i in range(1, n_seg + 1)]


def prod_stems(cfg: Dict) -> List[str]:
    return segment_stems(_section(cfg, "production", defaults.DEFAULT_PROD).get("split_segments", 1))


def rest_pr_stems(cfg: Dict) -> List[str]:
    return segment_stems(_section(cfg, "rest_pr", defaults.DEFAULT_REST_PR).get("split_segments", 1))


def pre_pr_stems(cfg: Dict) -> List[str]:
    scale = _section(cfg, "pre_pr", defaults.DEFAULT_PRE_PR).get("scale", defaults.DEFAULT_PRE_PR["scale"])
    return [f"md{i}" for i in range(1, len(scale) + 1)]


def redo_cmd(stage: str) -> str:
    """The command that redoes one stage. `--force` redoes every stage of the --from..--to
    range for every replica, and --from defaults to prepare, so a bare `--force` redoes it all."""
    return (f"`mdflow run -c system.yaml --from {stage} --to {stage} --force` (add `--replica N` for one replica; "
            f"a bare `--force` redoes every stage from prepare, for every replica)")


def check_reuse(dirpath: str | Path, stems_done: List[str], new_inputs: Dict[str, str],
                aux: Dict[str, str] | None = None, *, stage: str) -> None:
    """Refuse to build on finished stages that ran from different inputs than the
    current system.yaml renders: comparing today's config with today's files
    cannot show what an old run used, but the .in (and restraint files such as
    disang.rst, given in `aux`) it ran with can."""
    if not stems_done:
        return
    d = Path(dirpath)
    changed = [f"{s}.in" for s in stems_done
               if not (d / f"{s}.in").is_file() or (d / f"{s}.in").read_text() != new_inputs[s]]
    for name, text in (aux or {}).items():
        old = d / name
        if (old.read_text() if old.is_file() else "") != text:
            changed.append(name)
    if changed:
        raise RuntimeError(
            f"{d}: finished stage(s) ran with different inputs than system.yaml now gives "
            f"({', '.join(changed)}). To redo this stage run {redo_cmd(stage)}, or restore the "
            f"settings they were run with.")
