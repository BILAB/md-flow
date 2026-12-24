"""c_eq stage: NVT heat-up followed by N NPT stages with descending restraint
weights. Lengths and weights are config-driven."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List

from . import render, pdb as pdblib, restraints as rlib
from .mdstage import run_segments, segment_seed


def _run(cmd: List[str], cwd: Path) -> None:
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    subprocess.run(cmd, cwd=str(cwd), check=True,
                   stdout=sys.stderr, stderr=sys.stderr)


PMEMD_HINT = ("pmemd is distributed separately from AmberTools (free for non-commercial "
              "use, https://ambermd.org/GetAmber.php); source its amber.sh. Without a GPU, "
              "set MDFLOW_FORCE_CPU=1 for pmemd.MPI, or md.engine: sander for AmberTools' sander")


def _cpu_engine(serial: str, parallel: str) -> List[str] | None:
    np = os.environ.get("MDFLOW_MPI_NP")
    if np and shutil.which(parallel) and shutil.which("mpirun"):
        return ["mpirun", "-np", np, parallel]
    return [serial] if shutil.which(serial) else None


def _engine(cfg: Dict | None = None) -> List[str]:
    """The MD engine argv: pmemd.cuda_SPFP / pmemd.cuda, or on CPU (MDFLOW_FORCE_CPU)
    `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` (serial pmemd without MDFLOW_MPI_NP).
    md.engine: sander uses AmberTools' sander (sander.MPI with MDFLOW_MPI_NP) and
    is never chosen implicitly, since it is much slower. md.engine: openmm runs the
    same inputs with OpenMM (mdflow.openmm_engine; md.openmm picks the platform)."""
    if ((cfg or {}).get("md") or {}).get("engine", "pmemd") == "openmm":
        from .openmm_engine import engine_argv
        return engine_argv(cfg)
    if ((cfg or {}).get("md") or {}).get("engine", "pmemd") == "sander":
        eng = _cpu_engine("sander", "sander.MPI")
        if eng is None:
            raise RuntimeError("md.engine is sander but sander is not on PATH; source AmberTools' amber.sh")
        return eng
    if os.environ.get("MDFLOW_FORCE_CPU"):
        eng = _cpu_engine("pmemd", "pmemd.MPI")
    else:
        eng = next(([b] for b in ("pmemd.cuda_SPFP", "pmemd.cuda") if shutil.which(b)), None)
    if eng is None:
        raise RuntimeError(f"no pmemd {'(CPU)' if os.environ.get('MDFLOW_FORCE_CPU') else '(CUDA)'} "
                           f"on PATH. {PMEMD_HINT}")
    return eng


def run_equilibrate(cfg: Dict, workdir: Path, parm: Path, prev_rst: Path,
                    cif_or_pdb: Path | None, force: bool = False, replica: int = 1) -> Path:
    """Run md1..mdN. Unless `force`, stages whose pmemd run already finished are
    kept and the run resumes at the first unfinished stage. `cif_or_pdb` is the
    input structure, or None for a topology that has none (input.parm7)."""
    workdir = Path(workdir).resolve()
    c_eq = workdir / "c_eq"
    c_eq.mkdir(parents=True, exist_ok=True)

    eq = cfg["md"]["equilibrate"]
    # The mask template names n_SOLUTE_residues, so count only non-solvent
    # residues: crystal waters carried in the input would otherwise extend the
    # mask over waters and, after tleap renumbering, the first ions. Solvent
    # follows the solute in every tleap-written topology, so `:1-{n}` stays contiguous.
    n_solute = (pdblib.solute_residue_count(cif_or_pdb) if cif_or_pdb is not None
                else pdblib.parm_solute_residue_count(parm))
    pdblib.check_solute_prefix(parm, n_solute)
    restraint_mask = eq["restraint_mask_template"].format(n_solute_residues=n_solute)
    print(f"[mdflow] equilibrate: {n_solute} solute residues -> restraintmask '{restraint_mask}'",
          flush=True, file=sys.stderr)

    has_rst = rlib.has_restraints(cfg)
    aux = {"disang.rst": rlib.disang_text(cfg["restraints"]["distance"], parm)} if has_rst else {}

    nmropt = 1 if has_rst else 0

    weights = list(eq["restraint_weights"])
    npt_steps = list(eq["npt_steps"])
    if len(weights) != 1 + len(npt_steps):
        raise ValueError(
            f"restraint_weights ({len(weights)}) must equal 1 + len(npt_steps) "
            f"({1 + len(npt_steps)})"
        )

    common = dict(
        dt=eq["dt"], cut=eq["cut"], gamma_ln=eq["gamma_ln"], barostat=eq["barostat"],
        ntpr=eq["ntpr"], ntwx=eq["ntwx"], ntwr=eq["ntwr"],
        restraint_mask=restraint_mask,
        nmropt=nmropt, disang="disang.rst",
        # AMBER creates the DUMPAVE file only when a DUMPFREQ weight change is
        # present; without it the restrained coordinate has no trace at all.
        # Trace at the trajectory frequency so the two line up.
        dumpfreq=eq.get("dumpfreq", eq["ntwx"]),
    )

    def stage(n):
        """Settings of a stage of n steps; each one writes at least once."""
        return {**common, "nstlim": n,
                **{key: min(common[key], n) for key in ("ntpr", "ntwx", "ntwr", "dumpfreq")}}

    # md1 = NVT heat, md2..mdN = NPT
    inputs = [render.render("eq_nvt.in.j2", {
        **stage(eq["nvt_steps"]),
        "temp_init": eq["temp_init"], "temp_final": eq["temp_final"],
        "restraint_wt": weights[0], "dumpave": "md1_dist.dat",
        "ig": segment_seed(cfg, replica, "equilibrate", 1),
        "comment": f"Heat (NVT) {eq['temp_init']}K -> {eq['temp_final']}K",
    })]
    for i, (n, w) in enumerate(zip(npt_steps, weights[1:]), start=2):
        inputs.append(render.render("eq_npt.in.j2", {
            **stage(n), "temp": eq["temp_final"], "restraint_wt": w,
            "dumpave": f"md{i}_dist.dat", "comment": f"Equilibrate NPT stage {i}",
            "ig": segment_seed(cfg, replica, "equilibrate", i),
        }))

    n_stages = 1 + len(npt_steps)
    stems = [f"md{i}" for i in range(1, n_stages + 1)]
    # -ref: each stage restrains positions to the structure it starts from
    n_done = run_segments(c_eq, stems, dict(zip(stems, inputs)), parm, prev_rst, lambda: _engine(cfg),
                          _run, force=force, aux=aux, ref=True, label="equilibrate",
                          engine_name=(cfg.get("md") or {}).get("engine", "pmemd"))

    # discard equilibration trajectories unless the config asks to keep them
    # for inspection — only the final restart matters for the pipeline itself
    if not eq.get("keep_trajectories", False):
        for i in range(1, n_stages + 1):
            nc = c_eq / f"md{i}.nc"
            if nc.exists():
                nc.unlink()

    last = c_eq / f"md{n_stages}.rst7"
    if n_done == n_stages and (c_eq / f"md{n_stages}.pdb").is_file():
        return last
    with open(c_eq / f"md{n_stages}.pdb", "w") as fh:
        subprocess.run(["ambpdb", "-p", str(parm), "-c", f"md{n_stages}.rst7"],
                       cwd=str(c_eq), stdout=fh, stderr=sys.stderr, check=True)
    return last
