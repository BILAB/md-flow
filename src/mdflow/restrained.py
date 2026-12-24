"""d_rest_pr and e_pre_pr stages of the default procedure.

rest_pr: NPT at the full strength of the configured restraints and without
positional restraints, chained in segments from the end of equilibration.
pre_pr: release ladder; rung i multiplies every rk2/rk3 by `scale[i]` and starts
from the previous rung. Both are skipped when no restraints are configured.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path
from typing import Dict, List

from . import render, restraints as rlib
from .completion import pre_pr_stems, rest_pr_stems
from .mdstage import run_segments, segment_seed


def _run(cmd: List[str], cwd: Path) -> None:
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    subprocess.run(cmd, cwd=str(cwd), check=True, stdout=sys.stderr, stderr=sys.stderr)


def stage_temp(cfg: Dict, section: Dict) -> float:
    """A stage's temperature: its own `temp`, else the equilibration target."""
    t = section.get("temp")
    return float(t) if t is not None else float(cfg["md"]["equilibrate"]["temp_final"])


def restart_flags(new_velocities: bool) -> Dict:
    """Continue the run in the starting restart (irest=1, ntx=5), or read only its
    coordinates and draw velocities at the stage temperature (irest=0, ntx=1)."""
    return {"irest": 0, "ntx": 1} if new_velocities else {"irest": 1, "ntx": 5}


def _common(cfg: Dict, sec: Dict, title: str, new_velocities: bool = False) -> Dict:
    return dict(
        title=title, dt=sec["dt"], cut=sec["cut"], gamma_ln=sec["gamma_ln"],
        barostat=sec["barostat"], ntpr=sec["ntpr"], ntwx=sec["ntwx"], ntwr=sec["ntwr"],
        temp=stage_temp(cfg, sec), tol=sec["tol"], dsum_tol=sec["dsum_tol"],
        nmropt=1, dumpfreq=sec.get("dumpfreq", sec["ntwx"]), **restart_flags(new_velocities),
    )


def run_rest_pr(cfg: Dict, rundir: Path, parm: Path, start_rst: Path,
                force: bool = False, replica: int = 1, new_velocities: bool = False) -> Path:
    """`new_velocities`: the first segment draws velocities instead of reading
    them from `start_rst` (a stage entered from input.rst7)."""
    from .equilibrate import _engine
    from .production import _segment_steps
    d = Path(rundir).resolve() / "d_rest_pr"
    d.mkdir(parents=True, exist_ok=True)
    sec = cfg["md"]["rest_pr"]
    stems = rest_pr_stems(cfg)
    steps = _segment_steps(sec["total_steps"], len(stems))
    title = "restrained NPT (rest_pr), no positional restraints"
    inputs = {stem: render.render("pr.in.j2", {**_common(cfg, sec, title, new_velocities and k == 1),
                                               "nstlim": n, "disang": "disang.rst",
                                               "dumpave": f"{stem}_dist.dat",
                                               "ig": segment_seed(cfg, replica, "rest_pr", k)})
              for k, (stem, n) in enumerate(zip(stems, steps), start=1)}
    aux = {"disang.rst": rlib.disang_text(cfg["restraints"]["distance"], parm)}
    run_segments(d, stems, inputs, parm, start_rst, lambda: _engine(cfg), _run,
                 force=force, aux=aux, label="rest_pr", engine_name=cfg["md"].get("engine", "pmemd"))
    return d / f"{stems[-1]}.rst7"


def run_pre_pr(cfg: Dict, rundir: Path, parm: Path, start_rst: Path,
               force: bool = False, replica: int = 1, new_velocities: bool = False) -> Path:
    from .equilibrate import _engine
    d = Path(rundir).resolve() / "e_pre_pr"
    d.mkdir(parents=True, exist_ok=True)
    sec = cfg["md"]["pre_pr"]
    stems = pre_pr_stems(cfg)
    base = rlib.disang_text(cfg["restraints"]["distance"], parm)
    inputs, aux = {}, {}
    for i, (stem, factor) in enumerate(zip(stems, sec["scale"]), start=1):
        aux[f"dist{i}.rst"] = rlib.scale_disang(base, float(factor))
        inputs[stem] = render.render("pr.in.j2", {
            **_common(cfg, sec, f"release rung {i}: restraints x {factor} (pre_pr)",
                      new_velocities and i == 1),
            "nstlim": sec["steps_per_rung"], "disang": f"dist{i}.rst",
            "dumpave": f"{stem}_dist.dat", "ig": segment_seed(cfg, replica, "pre_pr", i)})
    run_segments(d, stems, inputs, parm, start_rst, lambda: _engine(cfg), _run,
                 force=force, aux=aux, label="pre_pr", engine_name=cfg["md"].get("engine", "pmemd"))
    return d / f"{stems[-1]}.rst7"
