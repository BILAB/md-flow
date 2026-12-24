"""f_pr stage: production MD with optional segmentation.

If `production.split_segments` > 1, the run is split into N chained segments
(md1 → md2 → … → mdN). Each segment has its own .in / .nc / .rst7 / .info
and reads the previous segment's restart. Useful for walltime-limited
queues that cannot complete the full production run in a single job.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List

from . import render, restraints as rlib
from .completion import (prod_stems, check_production_segment,
                         production_segment_finished, trajectory_summary)
from .mdstage import run_segments, segment_seed
from .restrained import restart_flags, stage_temp


def _run(cmd: List[str], cwd: Path) -> None:
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    subprocess.run(cmd, cwd=str(cwd), check=True,
                   stdout=sys.stderr, stderr=sys.stderr)


# Engine choice is owned by equilibrate._engine so the two stages cannot drift;
# it returns an argv LIST (mpirun -np N pmemd.MPI on the CPU path), spliced below.
from .equilibrate import _engine  # noqa: E402


def _segment_steps(total: int, n_seg: int) -> List[int]:
    """Distribute `total` MD steps across n_seg segments as evenly as possible."""
    if n_seg <= 1:
        return [total]
    base = total // n_seg
    rem = total - base * n_seg
    return [base + (1 if i < rem else 0) for i in range(n_seg)]


def run_production(cfg: Dict, workdir: Path, parm: Path, prev_rst: Path,
                   force: bool = False, replica: int = 1, new_velocities: bool = False) -> Path:
    """Run the production segments in order. Unless `force`, segments whose pmemd
    run already finished are kept and the run resumes at the first unfinished one.
    `new_velocities`: the first segment draws velocities instead of reading them
    from `prev_rst` (a stage entered from input.rst7)."""
    workdir = Path(workdir).resolve()
    d_pr = workdir / "f_pr"
    d_pr.mkdir(parents=True, exist_ok=True)

    pr = cfg["md"]["production"]
    # S1: production is unrestrained unless md.production.restraints is true
    has_rst = rlib.has_restraints(cfg) and bool(pr.get("restraints", False))
    aux = {"disang.rst": rlib.disang_text(cfg["restraints"]["distance"], parm)} if has_rst else {}
    nmropt = 1 if has_rst else 0

    stems = prod_stems(cfg)
    steps = _segment_steps(pr["total_steps"], len(stems))

    common = dict(
        dt=pr["dt"], cut=pr["cut"], gamma_ln=pr["gamma_ln"], barostat=pr["barostat"],
        ntpr=pr["ntpr"], ntwx=pr["ntwx"], ntwr=pr["ntwr"],
        temp=stage_temp(cfg, pr),
        tol=pr["tol"], dsum_tol=pr["dsum_tol"],
        nmropt=nmropt, disang="disang.rst",
        dumpfreq=pr.get("dumpfreq", pr["ntwx"]),
    )

    inputs = {stem: render.render("pr.in.j2", {**common, "nstlim": n,
                                               **restart_flags(new_velocities and k == 1),
                                               "dumpave": f"{stem}_dist.dat",
                                               "ig": segment_seed(cfg, replica, "production", k)})
              for k, (stem, n) in enumerate(zip(stems, steps), start=1)}
    def finalize(n_done: int) -> None:
        if len(stems) > 1 and (force or n_done < len(stems) or not production_complete(d_pr, cfg)):
            _concat_segments(d_pr, parm, stems)
        if not production_complete(d_pr, cfg):
            raise RuntimeError(f"{d_pr}: production failed final native/concatenation checks")

    def run_segment(cmd: List[str], cwd: Path) -> None:
        # md.nc was joined from the segments as they were. Its times would still match
        # a segment that is run again, so it goes before the segment changes.
        if len(stems) > 1:
            (d_pr / "md.nc").unlink(missing_ok=True)
        _run(cmd, cwd)

    run_segments(d_pr, stems, inputs, parm, prev_rst, lambda: _engine(cfg), run_segment,
                          force=force, aux=aux, label="production",
                          validate=lambda d, s: _validate_segment(d, s, parm), finalize=finalize,
                          engine_name=cfg["md"].get("engine", "pmemd"))
    return d_pr / f"{stems[-1]}.rst7"


def _validate_segment(directory: Path, stem: str, parm: Path) -> bool:
    try:
        check_production_segment(directory, stem, parm)
    except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
        print(f"[mdflow] {stem}: {exc}", file=sys.stderr)
        return False
    return True


def _joined_times(directory: Path, stems: List[str], joined: Path):
    import numpy as np
    native = [check_production_segment(directory, stem) for stem in stems]
    if len({natoms for _, natoms in native}) != 1:
        raise ValueError("Production segments have different atom counts")
    times = np.concatenate([time for time, _ in native])
    if np.any(np.diff(times) <= 0):
        raise ValueError("Production segment times overlap or run backwards")
    actual = trajectory_summary(joined, native[0][1], len(times))
    if not np.allclose(actual, times, atol=1e-3, rtol=1e-7):
        raise ValueError("Joined production trajectory times differ from native segments")


def production_complete(directory: Path, cfg: Dict) -> bool:
    stems = prod_stems(cfg)
    try:
        if len(stems) == 1:
            return production_segment_finished(directory, stems[0])
        _joined_times(directory, stems, directory / "md.nc")
    except (OSError, ValueError, KeyError, TypeError, IndexError):
        return False
    return True


def _concat_segments(d_pr: Path, parm: Path, stems: List[str]) -> None:
    """Join the segments, in segment order, into md.nc for e_mmpbsa. Written to a
    temporary name first so a crash cannot leave a partial md.nc behind."""
    if not shutil.which("cpptraj"):
        raise RuntimeError(f"cpptraj is required to join {len(stems)} production segments "
                           f"into f_pr/md.nc, and none is on PATH")
    from .analysis import run_cpptraj
    with tempfile.TemporaryDirectory(prefix=".concat-", dir=d_pr) as tmp:
        alias = Path(tmp) / "topology.parm7"
        alias.symlink_to(parm.resolve())
        commands = [f"parm {alias.parent.name}/{alias.name}", *[f"trajin {stem}.nc" for stem in stems],
                    "trajout md.nc.part netcdf"]
        run_cpptraj("cpptraj", d_pr, commands, "concat.cpptraj")
    _joined_times(d_pr, stems, d_pr / "md.nc.part")
    os.replace(d_pr / "md.nc.part", d_pr / "md.nc")
