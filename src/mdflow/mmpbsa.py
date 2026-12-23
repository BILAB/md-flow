"""g_mmpbsa stage: MM/PBSA with optional per-residue + pairwise decomposition."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List

from . import render, pdb as pdblib
from .analysis import load_topology
from .defaults import DEFAULT_MMPBSA


def _run(cmd: List[str], cwd: Path) -> None:
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    subprocess.run(cmd, cwd=str(cwd), check=True,
                   stdout=sys.stderr, stderr=sys.stderr)


_INPUTS_RECORD = "mmpbsa_inputs.json"


def inputs_fingerprint(cfg: Dict, parm: Path, traj: Path) -> Dict:
    """What a finished MM/PBSA run depends on: every `mmpbsa` setting, the
    solvated topology and the trajectory (size and mtime; hashing a joined
    production trajectory would read all of it)."""
    def stat(p: Path) -> List[int]:
        if not Path(p).exists():
            return []
        st = Path(p).stat()
        return [st.st_size, st.st_mtime_ns]
    # an unset ligand_mask stays out, so that results made before the key existed still match
    settings = {k: v for k, v in cfg["mmpbsa"].items() if not (k == "ligand_mask" and v is None)}
    return {"mmpbsa": json.loads(json.dumps(settings, sort_keys=True, default=str)),
            "parm7": stat(parm), "trajectory": [Path(traj).name, *stat(traj)]}


def changed_inputs(e_mm: Path, fingerprint: Dict) -> List[str] | None:
    """Names of the inputs that differ from those the results in `e_mm` were made
    with; None when no record exists (results written before it was kept)."""
    record = Path(e_mm) / _INPUTS_RECORD
    if not record.is_file():
        return None
    old = json.loads(record.read_text())
    return [k for k in fingerprint if old.get(k) != fingerprint[k]]


def _mpi_invocation(max_ranks: int | None = None) -> List[str]:
    """Build `mpirun -np N MMPBSA.py.MPI`. If `max_ranks` is given, cap the
    rank count at it — MMPBSA.py.MPI raises `Must have at least as many
    frames as processors` when ranks exceed available frames.
    AmberTools on conda-forge (25 and later) is built without MPI and ships only
    the serial MMPBSA.py, which is used when MMPBSA.py.MPI or mpirun is missing."""
    if not (shutil.which("MMPBSA.py.MPI") and shutil.which("mpirun")):
        if not shutil.which("MMPBSA.py"):
            raise RuntimeError("neither MMPBSA.py.MPI nor MMPBSA.py is on PATH; "
                               "source AmberTools' amber.sh")
        print("[mdflow] mmpbsa: MMPBSA.py.MPI or mpirun not on PATH; running the serial "
              "MMPBSA.py", flush=True, file=sys.stderr)
        return ["MMPBSA.py"]
    np = os.environ.get("MDFLOW_MPI_NP")
    if np is None:
        try:
            import multiprocessing
            np = str(max(1, multiprocessing.cpu_count() // 2))
        except Exception:
            np = "4"
    n = max(1, int(np))
    if max_ranks is not None:
        n = max(1, min(n, int(max_ranks)))
    return ["mpirun", "-np", str(n), "MMPBSA.py.MPI"]


_DECOMP_SUFFIX = {2: "PER_RESIDUE", 4: "PAIRWISE"}


def trajectory_frames(traj: Path) -> int:
    """Number of frames in an AMBER NetCDF trajectory."""
    from .topology import _evict_amber_parmed
    _evict_amber_parmed()
    from parmed.amber import NetCDFTraj  # type: ignore
    return int(NetCDFTraj.open_old(str(traj)).frame)


def frame_range(mb: Dict, n_traj: int) -> tuple[int, int, int]:
    """(startframe, endframe, interval) checked against the trajectory; an
    endframe of None means its last frame. The endframe returned is the last
    frame that is read (startframe + a multiple of interval): MMPBSA.py of
    AmberTools 25 counts (endframe - startframe) / interval + 1 frames without
    rounding, deals one frame too many to the MPI ranks when that is not a whole
    number, and the GB pass stops on the rank left with none."""
    start = int(mb.get("startframe") or 1)
    end = n_traj if mb.get("endframe") is None else int(mb["endframe"])
    interval = int(mb.get("interval", 1))
    if interval < 1 or start < 1 or start > end or end > n_traj:
        raise ValueError(f"mmpbsa frames {start}..{end} (interval {interval}) do not fit a "
                         f"trajectory of {n_traj} frames")
    return start, start + (end - start) // interval * interval, interval


def run_mmpbsa(cfg: Dict, workdir: Path, parm: Path, traj: Path,
               cif_or_pdb: Path | None) -> Dict[str, str]:
    """`cif_or_pdb` is the input structure whose chains name receptor and ligand,
    or None for a topology that has none (input.parm7: mmpbsa.ligand_mask)."""
    workdir = Path(workdir).resolve()
    e_mm = workdir / "g_mmpbsa"
    e_mm.mkdir(parents=True, exist_ok=True)

    top = load_topology(parm)
    mb = {**cfg["mmpbsa"]}
    mb["strip_mask"] = pdblib.solvent_mask(pdblib.topology_residue_names(parm), mb["strip_mask"],
                                           DEFAULT_MMPBSA["strip_mask"])
    if cif_or_pdb is None:
        masks = pdblib.mmpbsa_masks_from_ligand_mask(top, mb.get("ligand_mask"), mb["strip_mask"])
    else:
        masks = pdblib.derive_mmpbsa_masks(
            cif_or_pdb,
            receptor_chains=mb.get("receptor_chains"),
            ligand_chains=mb.get("ligand_chains"),
            receptor_extra_resnames=mb.get("receptor_extra"),
            topology=top, strip_mask=mb["strip_mask"],
        )

    method = mb.get("method", "gb")
    if method not in ("gb", "pb"):
        raise ValueError(f"mmpbsa.method must be gb or pb, got {method!r}")
    pb = mb.get("pb") or {}
    # ante-MMPBSA: strip waters/ions, then split off ligand and receptor. It refuses
    # to overwrite its outputs, and a rerun may need other radii (GB vs PB), so the
    # topologies of a previous run are rebuilt.
    radii = pb.get("radii", "mbondi") if method == "pb" else mb.get("radii", "mbondi3")
    for name in ("complex.parm7", "receptor.parm7", "ligand.parm7"):
        (e_mm / name).unlink(missing_ok=True)
    # RESULTS_MMPBSA.dat marks a finished run; an interrupted rerun must not leave it
    # next to a mix of old and new per-pass files. The files of a decomposition that
    # is no longer requested go too, so that only this run's passes remain.
    for suffix in {*_DECOMP_SUFFIX.values(), *(_DECOMP_SUFFIX.get(d, f"DECOMP{d}") for d in mb["decomp"])}:
        (e_mm / f"RESULTS_MMPBSA_{suffix}.dat").unlink(missing_ok=True)
        (e_mm / f"DECOMP_MMPBSA_{suffix}.dat").unlink(missing_ok=True)
    (e_mm / "RESULTS_MMPBSA.dat").unlink(missing_ok=True)
    (e_mm / _INPUTS_RECORD).unlink(missing_ok=True)
    _run(["ante-MMPBSA.py", "-p", str(parm),
          "-s", mb["strip_mask"],
          "-c", "complex.parm7", "--radii", radii], cwd=e_mm)

    _run(["ante-MMPBSA.py", "-p", "complex.parm7",
          "-n", masks["ligand_mask"],
          "-l", "ligand.parm7", "-r", "receptor.parm7",
          "--radii", radii], cwd=e_mm)

    start, end, interval = frame_range(mb, trajectory_frames(traj))
    print(f"[mdflow] mmpbsa: frames {start}..{end} every {interval}", flush=True, file=sys.stderr)
    base_ctx = dict(
        startframe=start, endframe=end, interval=interval,
        verbose=mb["verbose"], keep_files=mb["keep_files"],
        receptor_mask=masks["receptor_mask"], ligand_mask=masks["ligand_mask"],
        strip_mask=mb["strip_mask"], igb=mb["igb"], saltcon=mb["saltcon"],
        method=method, **{k: v for k, v in pb.items() if k != "radii"},
    )

    # MMPBSA.py.MPI fails with "Must have at least as many frames as
    # processors" when ranks > frames. Cap accordingly.
    n_frames = (end - start) // interval + 1
    mpi = _mpi_invocation(max_ranks=n_frames)
    outputs: Dict[str, str] = {}
    for idecomp in mb["decomp"]:
        suffix = _DECOMP_SUFFIX.get(idecomp, f"DECOMP{idecomp}")
        in_name = f"mmpbsa_{suffix.lower()}.in"
        # write per-pass copies of RESULTS / DECOMP so the second pass
        # cannot silently invalidate the first.
        results_name = f"RESULTS_MMPBSA_{suffix}.dat"
        decomp_name = f"DECOMP_MMPBSA_{suffix}.dat"
        render.render_to("mmpbsa.in.j2",
                         {**base_ctx, "idecomp": idecomp},
                         e_mm / in_name)
        _run(mpi + ["-O", "-i", in_name,
                    "-o", results_name,
                    "-do", decomp_name,
                    "-sp", str(parm),
                    "-cp", "complex.parm7",
                    "-rp", "receptor.parm7",
                    "-lp", "ligand.parm7",
                    "-y", str(traj)], cwd=e_mm)
        header = "POISSON BOLTZMANN" if method == "pb" else "GENERALIZED BORN"
        if header not in (e_mm / results_name).read_text(errors="replace").upper():
            raise RuntimeError(f"{e_mm / results_name} has no '{header}' section although "
                               f"mmpbsa.method is {method}")
        outputs[f"results_{suffix.lower()}"] = str(e_mm / results_name)
        outputs[f"decomp_{suffix.lower()}"] = str(e_mm / decomp_name)
    # canonical "RESULTS_MMPBSA.dat" is a copy of the last pass's results
    # (kept for backward compatibility with downstream parsers).
    last_suffix = _DECOMP_SUFFIX.get(mb["decomp"][-1], f"DECOMP{mb['decomp'][-1]}")
    shutil.copy2(e_mm / f"RESULTS_MMPBSA_{last_suffix}.dat",
                 e_mm / "RESULTS_MMPBSA.dat")
    render.atomic_write_text(e_mm / _INPUTS_RECORD,
                             json.dumps(inputs_fingerprint(cfg, parm, traj), indent=2) + "\n")
    outputs["results"] = str(e_mm / "RESULTS_MMPBSA.dat")
    outputs["g_mmpbsa"] = str(e_mm)
    outputs["method"] = method
    return outputs
