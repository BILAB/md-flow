"""b_min stage: two-step minimization (solvent only → full)."""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List

from . import pdb as pdblib
from . import render
from . import restraints as rlib
from .completion import check_reuse, completed_prefix, stage_finished
from .config import is_set
from .mdstage import (begin_recompute, check_dependencies, check_incomplete,
                      finish_recompute, record_run)


def _run(cmd: List[str], cwd: Path) -> None:
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    subprocess.run(cmd, cwd=str(cwd), check=True,
                   stdout=sys.stderr, stderr=sys.stderr)


def _pmemd_mpi(cfg: Dict | None = None) -> List[str]:
    """Build the `mpirun -np N pmemd.MPI` invocation (sander.MPI with md.engine: sander;
    the OpenMM engine with md.engine: openmm)."""
    if ((cfg or {}).get("md") or {}).get("engine") == "openmm":
        from .openmm_engine import engine_argv
        return engine_argv(cfg)
    sander = ((cfg or {}).get("md") or {}).get("engine") == "sander"
    binary = "sander.MPI" if sander else "pmemd.MPI"
    if not (shutil.which(binary) and shutil.which("mpirun")):
        if sander and shutil.which("sander"):
            return ["sander"]          # AmberTools builds without MPI ship only the serial sander
        from .equilibrate import PMEMD_HINT
        raise RuntimeError(f"{binary} or mpirun not on PATH." + ("" if sander else f" {PMEMD_HINT}"))
    np = os.environ.get("MDFLOW_MPI_NP")
    if np is None:
        try:
            import multiprocessing
            np = str(max(1, multiprocessing.cpu_count() // 2))
        except Exception:
            np = "4"
    return ["mpirun", "-np", np, binary]


_FINAL = re.compile(r"FINAL RESULTS.*?NSTEP\s+ENERGY\s+RMS\s+GMAX.*?\n\s*(\d+)\s+(\S+)\s+(\S+)\s+(\S+)",
                    re.S)


def final_results(out_path: Path) -> Dict | None:
    """NSTEP / ENERGY / RMS / GMAX from the FINAL RESULTS block of a pmemd
    minimisation output, or None when the block is absent."""
    m = _FINAL.search(Path(out_path).read_text(errors="replace")) if Path(out_path).is_file() else None
    if not m:
        return None
    return {"nstep": int(m.group(1)), "energy": float(m.group(2)),
            "rms": float(m.group(3)), "gmax": float(m.group(4))}


def _report(b_min: Path, stages: Dict[str, int]) -> Dict:
    """Say whether each minimisation converged or stopped at maxcyc. Display
    only; mdflow does not judge the gradient."""
    summary = {}
    for stem, maxcyc in stages.items():
        res = final_results(b_min / f"{stem}.out")
        if res is None:
            continue
        res.update(maxcyc=maxcyc, stopped_at_maxcyc=res["nstep"] >= maxcyc)
        summary[stem] = res
        note = (f"stopped at maxcyc={maxcyc} before converging" if res["stopped_at_maxcyc"]
                else f"converged in {res['nstep']} of {maxcyc} cycles")
        print(f"[mdflow] {stem}: {note} (RMS {res['rms']:.4g}, GMAX {res['gmax']:.4g} "
              f"kcal/mol/A)", flush=True, file=sys.stderr)
    render.atomic_write_text(b_min / "min_summary.json", json.dumps(summary, indent=2) + "\n")
    return summary


def run_minimize(cfg: Dict, workdir: Path, parm: Path, rst: Path,
                 force: bool = False) -> Path:
    """min1 (solvent only) then min2 (full). Unless `force`, a minimisation that
    already finished from the same inputs is kept."""
    workdir = Path(workdir).resolve()
    b_min = workdir / "b_min"
    b_min.mkdir(parents=True, exist_ok=True)

    has_rst = rlib.has_restraints(cfg)
    aux = {"disang.rst": rlib.disang_text(cfg["restraints"]["distance"], parm)} if has_rst else {}

    nmropt = 1 if has_rst else 0
    common = {"nmropt": nmropt, "disang": "disang.rst", "dumpave": "dist.dat"}

    s1 = dict(cfg["md"]["minimize"]["stage1"])
    plain_mask = s1["bellymask"]
    if int(s1["ibelly"]) == 1:
        # with every atom fixed, stage 1 would pass without relaxing the solvent
        solvent = pdblib.solvent_residues(parm)
        chosen = is_set(cfg, "md", "minimize", "stage1", "bellymask")
        if not chosen and solvent and not any(solvent):
            raise ValueError(f"{parm} has no water or salt-ion residue that mdflow knows, so the first "
                             f"minimisation would move nothing. Set md.minimize.stage1.bellymask to the "
                             f"solvent, or md.minimize.stage1.ibelly: 0")
        if not chosen:
            s1["bellymask"] = pdblib.solvent_mask(parm, s1["bellymask"])
    s2 = cfg["md"]["minimize"]["stage2"]

    def min1_input(bellymask: str) -> str:
        return render.render("min1.in.j2", {
            **common,
            "maxcyc": s1["maxcyc"], "ncyc": s1["ncyc"], "nstlim": s1["nstlim"],
            "ntpr": s1["ntpr"], "ntwr": s1["ntwr"],
            "ibelly": s1["ibelly"], "bellymask": bellymask,
        })
    inputs = {
        "min1": min1_input(s1["bellymask"]),
        "min2": render.render("min2.in.j2", {
            **common,
            "maxcyc": s2["maxcyc"], "ncyc": s2["ncyc"], "nstlim": s2["nstlim"],
            "ntpr": s2["ntpr"], "ntwr": s2["ntwr"],
        }),
    }
    stems = ["min1", "min2"]
    if force:
        begin_recompute(b_min, stage="minimize")
    else:
        check_incomplete(b_min, stage="minimize")
    n_done = 0 if force else completed_prefix(b_min, stems)
    earlier = min1_input(plain_mask)
    if n_done and earlier != inputs["min1"] and (b_min / "min1.in").is_file() \
            and (b_min / "min1.in").read_text() == earlier:
        # finished before the default mask followed the topology; min2 then moved every atom
        print(f"[mdflow] min1: kept, although it ran with bellymask {plain_mask!r} and held the rest of the "
              f"solvent still (now {s1['bellymask']!r})", flush=True, file=sys.stderr)
        inputs["min1"] = earlier
    engine_name = cfg["md"].get("engine", "pmemd")
    check_dependencies(b_min, stems[:n_done], parm, rst, stage="minimize", engine_name=engine_name)
    check_reuse(b_min, stems[:n_done], inputs, aux, stage="minimize")
    for name, text in aux.items():
        render.atomic_write_text(b_min / name, text)

    # looked up only when a minimisation has to run (see mdstage.run_segments)
    pm = _pmemd_mpi(cfg) if n_done < 2 else []
    for i in range(n_done, 2):
        stem = stems[i]
        start = rst if stem == "min1" else b_min / "min1.rst7"
        coords = start
        if has_rst and engine_name != "openmm":
            coords, _ = rlib.image_amber_restraints(parm, start, inputs[stem], b_min, stem)
        coords_arg = "min1.rst7" if stem == "min2" and coords == start else str(coords)
        render.atomic_write_text(b_min / f"{stem}.in", inputs[stem])
        cmd = pm + ["-O", "-i", f"{stem}.in", "-o", f"{stem}.out",
                    "-p", str(parm), "-c", coords_arg,
                    "-r", f"{stem}.rst7", "-inf", f"{stem}.info"]
        _run(cmd, cwd=b_min)
        if not stage_finished(b_min, stem):
            raise RuntimeError(f"{stem}: the MD engine exited 0 but {stem}.out has no final timing "
                               f"block or {stem}.rst7 is empty")
        record_run(b_min, stem, cmd,
                   {"in": b_min / f"{stem}.in", "parm7": Path(parm),
                    "start": start, **({"imaged_start": coords} if coords != start else {}),
                    "rst7": b_min / f"{stem}.rst7", **{n: b_min / n for n in aux}}, engine_name=engine_name)

    _report(b_min, {"min1": s1["maxcyc"], "min2": s2["maxcyc"]})
    if n_done == 2 and (b_min / "min2.pdb").is_file():
        finish_recompute(b_min)
        return b_min / "min2.rst7"

    # ambpdb writes a real PDB file → file handle; only stderr to MCP-stderr.
    with open(b_min / "min2.pdb", "w") as fh:
        subprocess.run(["ambpdb", "-p", str(parm), "-c", "min2.rst7"],
                       cwd=str(b_min), stdout=fh, stderr=sys.stderr, check=True)
    finish_recompute(b_min)
    return b_min / "min2.rst7"
