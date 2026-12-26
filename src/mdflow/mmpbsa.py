"""g_mmpbsa stage: MM/PBSA with optional per-residue + pairwise decomposition."""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List

from . import render, pdb as pdblib
from .analysis import AnalysisError, _nc, imaging_commands, load_topology, parse_mmpbsa, run_cpptraj, trajectory_has_box
from .config import is_set


def _run(cmd: List[str], cwd: Path) -> None:
    """Run `cmd`, pass its output on to stderr, and attach the output to the error if it fails."""
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    seen: List[str] = []
    with subprocess.Popen(cmd, cwd=str(cwd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, errors="replace") as proc:
        for line in proc.stdout:
            sys.stderr.write(line)
            seen.append(line)
    if proc.returncode:
        raise subprocess.CalledProcessError(proc.returncode, cmd, output="".join(seen))


_INPUTS_RECORD = "mmpbsa_inputs.json"
# How frames of a periodic trajectory are prepared. A change of the method changes this text, so
# that results of the former method are not taken for current ones.
PERIODIC_PROCESSING = "bonds repaired, molecules imaged around the complex"


def strip_mask(cfg: Dict, parm: Path) -> str:
    """mmpbsa.strip_mask of system.yaml, or the default for the solvent of this topology.
    Without spaces, which mean nothing in a mask but end it for ante-MMPBSA.py and cpptraj."""
    mask = "".join(cfg["mmpbsa"]["strip_mask"].split())
    if is_set(cfg, "mmpbsa", "strip_mask") or not Path(parm).is_file():
        return mask
    return pdblib.solvent_mask(parm, mask)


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
    settings["strip_mask"] = strip_mask(cfg, parm)
    out = {"mmpbsa": json.loads(json.dumps(settings, sort_keys=True, default=str)),
           "parm7": stat(parm), "trajectory": [Path(traj).name, *stat(traj)]}
    if Path(traj).is_file() and trajectory_info(traj)[1]:
        out["processing"] = PERIODIC_PROCESSING
    return out


def changed_inputs(e_mm: Path, fingerprint: Dict) -> List[str]:
    """Names of the inputs that differ from those the results in `e_mm` were made with. Results without
    a record, written before it was kept, are only checked for the processing of periodic frames."""
    record = Path(e_mm) / _INPUTS_RECORD
    old = json.loads(record.read_text()) if record.is_file() else {k: v for k, v in fingerprint.items() if k != "processing"}
    if "processing" in fingerprint and "processing" not in old and _repaired_frames(e_mm):
        old["processing"] = PERIODIC_PROCESSING
    return [k for k in fingerprint if old.get(k) != fingerprint[k]]


def _repaired_frames(e_mm: Path) -> bool:
    """Whether the cpptraj input that a run left behind is the present one: mdflow 0.1.0 repaired the
    frames, but did not record it."""
    script = Path(e_mm) / "mmpbsa_image.in"
    lines = script.read_text().splitlines() if script.is_file() else []
    wanted = imaging_commands()
    return any(lines[i:i + len(wanted)] == wanted for i in range(len(lines)))


def finished(e_mm: Path, cfg: Dict) -> bool:
    """Whether `e_mm` holds a binding energy and every requested decomposition. A result of another
    model than mmpbsa.method counts, so that the caller can refuse it."""
    names = [f"DECOMP_MMPBSA_{_DECOMP_SUFFIX.get(d, f'DECOMP{d}')}.dat" for d in cfg["mmpbsa"]["decomp"]]
    return bool(result_methods(e_mm)) and all((Path(e_mm) / n).is_file() for n in names)


def result_methods(e_mm: Path) -> List[str]:
    """The models (gb, pb) for which RESULTS_MMPBSA.dat holds a binding energy."""
    out = []
    for method in ("gb", "pb"):
        try:
            parse_mmpbsa(Path(e_mm) / "RESULTS_MMPBSA.dat", method)
        except (OSError, AnalysisError):
            continue
        out.append(method)
    return out


def _mpi_problem() -> str | None:
    """Why MMPBSA.py.MPI cannot be used here, or None. It needs mpi4py built for the
    mpirun on PATH; the AmberTools of conda-forge has the script without mpi4py."""
    script = shutil.which("MMPBSA.py.MPI")
    if not (script and shutil.which("mpirun")):
        return "MMPBSA.py.MPI or mpirun not on PATH"
    with open(script, errors="replace") as handle:
        interpreter = handle.readline().removeprefix("#!").split()
    probe = "from mpi4py import MPI; print('ranks', MPI.COMM_WORLD.Get_size())"
    try:
        proc = subprocess.run(["mpirun", "-np", "2", *interpreter, "-c", probe],
                              capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.TimeoutExpired):
        return "mpirun did not start"
    if proc.returncode or "ranks 2" not in proc.stdout.split("\n"):
        return "mpi4py is missing or belongs to another MPI than mpirun"
    return None


def _mpi_invocation(max_ranks: int | None = None) -> List[str]:
    """Build `mpirun -np N MMPBSA.py.MPI`. If `max_ranks` is given, cap the
    rank count at it — MMPBSA.py.MPI raises `Must have at least as many
    frames as processors` when ranks exceed available frames. Without a working
    MPI version the serial MMPBSA.py is used."""
    problem = _mpi_problem()
    if problem:
        if not shutil.which("MMPBSA.py"):
            raise RuntimeError("neither MMPBSA.py.MPI nor MMPBSA.py is on PATH; "
                               "source AmberTools' amber.sh")
        print(f"[mdflow] mmpbsa: {problem}; running the serial MMPBSA.py", flush=True, file=sys.stderr)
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


def trajectory_info(traj: Path) -> tuple[int, bool]:
    """Frame count and periodic box availability of an AMBER NetCDF trajectory."""
    with _nc(Path(traj)) as variables:
        return int(variables["coordinates"].shape[0]), trajectory_has_box(variables)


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


def _run_mmpbsa_py(cmd: List[str], e_mm: Path, method: str) -> None:
    """Run MMPBSA.py and check that its results hold the requested model."""
    try:
        _run(cmd, cwd=e_mm)
    except subprocess.CalledProcessError as exc:
        bad = sorted(set(re.findall(r"bad atom type:\s*(\S+)", exc.output or "")))
        if not bad:
            raise
        raise RuntimeError(f"sander has no surface parameters for the atom type(s) {', '.join(bad)}, which the "
                           f"GB energy decomposition needs. In system.yaml set mmpbsa.decomp: [] for the binding "
                           f"energy without a decomposition, or mmpbsa.method: pb") from exc
    results = e_mm / cmd[cmd.index("-o") + 1]
    try:
        parse_mmpbsa(results, method)
    except (OSError, AnalysisError) as exc:
        raise RuntimeError(f"{results} holds no binding energy of the {method} model: {exc}") from exc


def run_mmpbsa(cfg: Dict, workdir: Path, parm: Path, traj: Path,
               cif_or_pdb: Path | None) -> Dict[str, str]:
    """`cif_or_pdb` is the input structure whose chains name receptor and ligand,
    or None for a topology that has none (input.parm7). mmpbsa.ligand_mask takes the
    place of the chains in either case."""
    workdir = Path(workdir).resolve()
    e_mm = workdir / "g_mmpbsa"
    e_mm.mkdir(parents=True, exist_ok=True)

    top = load_topology(parm)
    mb = {**cfg["mmpbsa"], "strip_mask": strip_mask(cfg, parm)}
    if cif_or_pdb is None or mb.get("ligand_mask"):
        masks = pdblib.mmpbsa_masks_from_ligand_mask(top, mb.get("ligand_mask"), mb["strip_mask"])
    else:
        masks = pdblib.derive_mmpbsa_masks(
            cif_or_pdb,
            receptor_chains=mb.get("receptor_chains"),
            ligand_chains=mb.get("ligand_chains"),
            receptor_extra_resnames=mb.get("receptor_extra"),
            topology=top, strip_mask=mb["strip_mask"],
        )

    if masks.get("kept"):
        print(f"[mdflow] mmpbsa: ions and water that stay in the complex: {'; '.join(masks['kept'])}. "
              f"If they are bulk solvent, add their names to mmpbsa.strip_mask", flush=True, file=sys.stderr)

    method = mb.get("method", "gb")
    if method not in ("gb", "pb"):
        raise ValueError(f"mmpbsa.method must be gb or pb, got {method!r}")
    frames, has_box = trajectory_info(traj)
    start, end, interval = frame_range(mb, frames)
    n_frames = (end - start) // interval + 1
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
    with tempfile.TemporaryDirectory(prefix="input_", dir=e_mm) as temporary:
        inputs = Path(temporary)
        (inputs / "solvated.parm7").symlink_to(parm.resolve())
        (inputs / "source.nc").symlink_to(traj.resolve())
        solvated_name = f"{inputs.name}/solvated.parm7"
        trajectory_name = f"{inputs.name}/source.nc"
        _run(["ante-MMPBSA.py", "-p", solvated_name,
              "-s", mb["strip_mask"],
              "-c", "complex.parm7", "--radii", radii], cwd=e_mm)

        _run(["ante-MMPBSA.py", "-p", "complex.parm7",
              "-n", masks["ligand_mask"],
              "-l", "ligand.parm7", "-r", "receptor.parm7",
              "--radii", radii], cwd=e_mm)

        print(f"[mdflow] mmpbsa: frames {start}..{end} every {interval}", flush=True, file=sys.stderr)
        solvated = ["-sp", solvated_name]
        if has_box:
            repaired = f"{inputs.name}/whole.nc"
            run_cpptraj("cpptraj", e_mm, [f"parm {solvated_name}",
                                          f"trajin {trajectory_name} {start} {end} {interval}",
                                          *imaging_commands(), f"strip {mb['strip_mask']}",
                                          f"trajout {repaired} netcdf nobox"], "mmpbsa_image")
            trajectory_name = repaired
            solvated = []        # these frames hold the complex only
            start, end, interval = 1, n_frames, 1
        base_ctx = dict(
            startframe=start, endframe=end, interval=interval,
            verbose=mb["verbose"], keep_files=mb["keep_files"],
            receptor_mask=masks["receptor_mask"], ligand_mask=masks["ligand_mask"],
            strip_mask=mb["strip_mask"], igb=mb["igb"], saltcon=mb["saltcon"],
            method=method, **{k: v for k, v in pb.items() if k != "radii"},
        )

        # MMPBSA.py.MPI fails with "Must have at least as many frames as
        # processors" when ranks > frames. Cap accordingly.
        mpi = _mpi_invocation(max_ranks=n_frames)
        outputs: Dict[str, str] = {}
        if not mb["decomp"]:
            render.render_to("mmpbsa.in.j2", {**base_ctx, "idecomp": 0}, e_mm / "mmpbsa.in")
            _run_mmpbsa_py(mpi + ["-O", "-i", "mmpbsa.in", "-o", "RESULTS_MMPBSA.dat.part",
                                  *solvated, "-cp", "complex.parm7", "-rp", "receptor.parm7",
                                  "-lp", "ligand.parm7", "-y", trajectory_name], e_mm, method)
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
            _run_mmpbsa_py(mpi + ["-O", "-i", in_name,
                                  "-o", results_name,
                                  "-do", decomp_name,
                                  *solvated,
                                  "-cp", "complex.parm7",
                                  "-rp", "receptor.parm7",
                                  "-lp", "ligand.parm7",
                                  "-y", trajectory_name], e_mm, method)
            outputs[f"results_{suffix.lower()}"] = str(e_mm / results_name)
            outputs[f"decomp_{suffix.lower()}"] = str(e_mm / decomp_name)
        # canonical "RESULTS_MMPBSA.dat" is a copy of the last pass's results
        # (kept for backward compatibility with downstream parsers).
        if mb["decomp"]:
            last_suffix = _DECOMP_SUFFIX.get(mb["decomp"][-1], f"DECOMP{mb['decomp'][-1]}")
            shutil.copy2(e_mm / f"RESULTS_MMPBSA_{last_suffix}.dat",
                         e_mm / "RESULTS_MMPBSA.dat")
        else:
            os.replace(e_mm / "RESULTS_MMPBSA.dat.part", e_mm / "RESULTS_MMPBSA.dat")
    render.atomic_write_text(e_mm / _INPUTS_RECORD,
                             json.dumps(inputs_fingerprint(cfg, parm, traj), indent=2) + "\n")
    outputs["results"] = str(e_mm / "RESULTS_MMPBSA.dat")
    outputs["g_mmpbsa"] = str(e_mm)
    outputs["method"] = method
    return outputs
