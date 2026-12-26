"""a_top stage: prepare AMBER parm7/rst7 from CIF/PDB.

Pipeline:
  1. CIF → PDB (gemmi)
  2. insert_ter against original PDB (source sequence and explicit boundaries)
  3. tleap solvate → solvated.parm7 / .rst7
  4. parmed → solvated.gro / .top  (for gmx genion)
  5. gmx genion to add ions at target salt concentration
  6. gmx editconf → ionized.pdb
  7. resname / NA / CL fixups for AMBER
  8. insert_ter (chain boundaries from the original PDB)
  9. tleap re-load (no solvate, just box) → final.parm7 / .rst7, checked, then
     renamed to complex.parm7 / .rst7 / .pdb

complex.parm7 therefore exists only for a topology that passed the final check;
the pipeline skips `prepare` on its presence.

Requires `tleap`, `gmx` on PATH and `parmed` python module.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

from . import pdb as pdblib
from . import render
from .completion import redo_cmd
from .defaults import SALT_IONS
from .mdstage import begin_recompute, check_incomplete, finish_recompute


def _evict_amber_parmed() -> None:
    """AMBER 24 ships a `parmed` that breaks under numpy 2.x. If the user's
    conda env provides a working parmed, evict the AMBER copy from sys.path
    and sys.modules so our `import parmed` lands on the conda version.

    Looks for paths under `$AMBERHOME` only — does nothing if AMBERHOME is
    unset (in that case the user has not sourced amber.sh, so the AMBER
    parmed cannot be on sys.path either), or if it is this interpreter's own
    prefix, as with AmberTools from conda-forge, where evicting it would take
    the environment's site-packages and standard library with it."""
    amber = os.environ.get("AMBERHOME")
    if not amber:
        return
    amber = os.path.realpath(amber)
    def under(p: str) -> bool:
        return p == amber or p.startswith(amber + os.sep)

    if under(os.path.realpath(sys.prefix)):
        return
    sys.path[:] = [p for p in sys.path if not under(os.path.realpath(p or "."))]
    for m in list(sys.modules):
        mod = sys.modules.get(m)
        f = getattr(mod, "__file__", None) or ""
        if isinstance(f, str) and f and under(os.path.realpath(f)):
            del sys.modules[m]


def _run(cmd: List[str], cwd: Path | None = None, env: Dict[str, str] | None = None,
         input_str: str | None = None) -> None:
    # write progress / child stdout to STDERR so we don't corrupt the MCP
    # JSON-RPC frame on stdout when running under the MCP server.
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    subprocess.run(cmd, cwd=str(cwd) if cwd else None, env=env,
                   input=input_str, text=True, check=True,
                   stdout=sys.stderr, stderr=sys.stderr)


_LEAP_EXIT = re.compile(r"Exiting LEaP: Errors = (\d+)")


def _run_tleap(script: str, cwd: Path) -> None:
    """Run tleap and fail on any LEaP error. tleap exits 0 even when it could not
    type an atom, and then writes an empty parm7."""
    print(f"[mdflow] $ tleap -f {script}", flush=True, file=sys.stderr)
    proc = subprocess.run(["tleap", "-f", script], cwd=str(cwd), text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    sys.stderr.write(proc.stdout)
    m = _LEAP_EXIT.findall(proc.stdout)
    if proc.returncode != 0 or not m or int(m[-1]) != 0:
        tail = "\n".join(proc.stdout.splitlines()[-15:])
        raise RuntimeError(f"tleap -f {script} in {cwd} reported errors "
                           f"(exit {proc.returncode}, Errors = {m[-1] if m else '?'}):\n{tail}")


def salt_ion(name: str, sign: int) -> Tuple[str, str, str]:
    """(genion name, LEaP residue name, LEaP atom name) of `solvent.ion_pos` / `ion_neg`."""
    key = str(name).strip().rstrip("+-").upper()
    key = {"I": "IOD"}.get(key, key)
    if SALT_IONS.get(key, (0,))[0] != sign:
        which = "ion_pos" if sign > 0 else "ion_neg"
        known = ", ".join(k for k, v in SALT_IONS.items() if v[0] == sign)
        raise ValueError(f"solvent.{which}: {name!r} is not one of the monovalent ions that prepare adds "
                         f"({known}). Build a system with other salt elsewhere and give it as input.parm7")
    return (key, *SALT_IONS[key][1:])


def _image_distance_when_turned(top, vectors) -> float | None:
    """Shortest distance between two images of the solute in its worst orientation: the smallest
    width of the box less the largest diameter of the solute (heavy atoms)."""
    import numpy as np
    from scipy.spatial import ConvexHull, QhullError
    from scipy.spatial.distance import pdist
    if getattr(top, "coordinates", None) is None:
        return None
    heavy = [a.idx for r in top.residues if not pdblib.is_solvent(r.name, n_atoms=len(r.atoms))
             for a in r.atoms if getattr(a, "atomic_number", 0) > 1]
    if len(heavy) < 2:
        return None
    xyz = np.asarray(top.coordinates).reshape(-1, 3)[heavy]
    try:
        xyz = xyz[ConvexHull(xyz).vertices]
    except (QhullError, ValueError):
        pass
    a, b, c = np.asarray(vectors, dtype=float)
    volume = abs(np.linalg.det(np.array([a, b, c])))
    width = min(volume / np.linalg.norm(np.cross(u, v)) for u, v in ((a, b), (b, c), (a, c)))
    return float(width - pdist(xyz).max())


def _check_final_topology(parm: Path, rst: Path, cfg: Dict, n_disulfides: int = 0,
                          *, box=None, initial_ions=(0, 0)) -> Dict:
    """Read the finished topology back and fail on what a silently skipped step
    leaves behind: an empty file, a non-neutral system, no salt ions, a declared
    disulfide that is missing or bonds two distant sulfur atoms."""
    if not parm.is_file() or parm.stat().st_size == 0:
        raise RuntimeError(f"{parm} is missing or empty after the final tleap")
    _evict_amber_parmed()
    import parmed as pmd  # type: ignore
    import numpy as np
    from parmed.geometry import box_lengths_and_angles_to_vectors

    top = pmd.load_file(str(parm), str(rst))
    if box is not None:
        for path, actual in ((parm, pmd.load_file(str(parm)).box), (rst, _read_restart(rst).box)):
            if actual is None or not np.allclose(actual, box, rtol=0, atol=1e-6):
                raise RuntimeError(f"{path.name}: box differs from the GROMACS ion placement box")
    charge = sum(a.charge for a in top.atoms)
    names = [r.name for r in top.residues]
    single_atoms = [r.name for r in top.residues if len(r.atoms) == 1]
    pos, neg = (salt_ion(cfg["solvent"][k], q)[1] for k, q in (("ion_pos", 1), ("ion_neg", -1)))
    vectors = box_lengths_and_angles_to_vectors(*top.box).value_in_unit(pmd.unit.angstrom)
    volume = abs(np.linalg.det(vectors))
    mass = sum(at.mass for at in top.atoms)
    summary = {
        "atoms": len(top.atoms), "residues": len(top.residues),
        "net_charge": round(float(charge), 4),
        "box_A": [round(float(x), 3) for x in top.box[:3]],
        "density_g_cm3": round(float(mass / (6.02214076e-1 * volume)), 4),
        pos: single_atoms.count(pos), neg: single_atoms.count(neg), "WAT": names.count("WAT"),
    }
    # the box as it will be after the equilibration, at about 1 g/cm3
    turned = _image_distance_when_turned(top, np.asarray(vectors) * min(1.0, summary["density_g_cm3"]) ** (1 / 3))
    if turned is not None:
        summary["image_distance_when_turned_A"] = round(turned, 1)
    if n_disulfides:
        ss = [b for b in top.bonds if b.atom1.name == b.atom2.name == "SG"]
        xyz = np.asarray(top.coordinates)
        lengths = [float(np.linalg.norm(xyz[b.atom1.idx] - xyz[b.atom2.idx])) for b in ss]
        summary["disulfides"] = len(ss)
        if len(ss) != n_disulfides or max(lengths, default=0.0) > 2.5:
            raise RuntimeError(f"final topology has {len(ss)} S-S bond(s) (lengths "
                               f"{[round(x, 2) for x in lengths]} A) but the input declares "
                               f"{n_disulfides} disulfide(s) of at most 2.5 A")
    print(f"[mdflow] prepare: {summary}", flush=True, file=sys.stderr)
    # The same neutrality bound as the equilibration gate (|q| < 1e-3).
    if abs(charge) >= 1e-3:
        raise RuntimeError(f"final topology is not neutral (net charge {charge:.4f}); "
                           f"genion -neutral did not take effect, or the charges of a "
                           f"custom residue do not sum to an integer")
    salt = cfg["solvent"]["ion_concentration"]
    expected_pairs = volume * salt * 6.02214076e-4
    pairs = min(summary[pos] - initial_ions[0], summary[neg] - initial_ions[1])
    # genion rounds to the nearest number in single precision, so only a value next to .5 may go either way
    margin = 1e-4 * max(1.0, expected_pairs)
    if not int(expected_pairs - margin + 0.5) <= pairs <= int(expected_pairs + margin + 0.5):
        raise RuntimeError(f"solvent.ion_concentration: {salt} M requires {expected_pairs:.0f} "
                           f"added {pos}/{neg} pairs in this box. The topology has {pairs}")
    return summary


def _grompp_before_ions(cmd: List[str], cwd: Path) -> None:
    """GROMACS warns about a net charge, which genion is about to neutralize. Any other warning
    means that the system is not read as LEaP wrote it."""
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    proc = subprocess.run(cmd, cwd=str(cwd), text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    sys.stderr.write(proc.stdout)
    warnings = re.findall(r"^WARNING \d+[^\n]*\n(.*?)(?=\n\s*\n|\Z)", proc.stdout, re.S | re.M)
    others = [" ".join(w.split()) for w in warnings if "system with net charge" not in " ".join(w.split())]
    if proc.returncode or others:
        raise RuntimeError("gmx grompp does not accept the solvated system before the ions are placed: "
                           + ("; ".join(others) or "see its output above"))


def _close_box(top) -> None:
    """Shrink the box to the atoms and remove the water that then overlaps at the faces.

    solvateBox leaves about 3 A of empty space between periodic images. The density is then
    about 0.8 g/cm3, and pmemd on a GPU can stop in the first NPT run because the box shrinks
    too much.
    """
    import numpy as np

    xyz = np.asarray(top.coordinates).reshape(-1, 3)
    box = np.ptp(xyz, axis=0)
    water = [r for r in top.residues if r.name == "WAT"]
    oxygen = xyz[[r.atoms[0].idx for r in water]] - xyz.min(axis=0)
    removed: set = set()
    for axis in range(3):
        opposite = np.flatnonzero(oxygen[:, axis] > box[axis] - 2.5)
        for i in np.flatnonzero(oxygen[:, axis] < 2.5):
            if i not in removed:
                d = oxygen[opposite] - oxygen[i]
                d -= box * np.round(d / box)
                removed.update(opposite[(d ** 2).sum(axis=1) < 2.5 ** 2])
    if removed:
        top.strip(":" + ",".join(str(water[k].idx + 1) for k in sorted(removed)))
    top.box = [*box, 90.0, 90.0, 90.0]


def _gmx_exec() -> str:
    """Pick the gmx binary: env override, then PATH, else error."""
    if "GMX" in os.environ:
        return os.environ["GMX"]
    for cand in ("gmx", "gmx_mpi"):
        if shutil.which(cand):
            return cand
    raise RuntimeError(
        "gromacs `gmx` not on PATH; set $GMX or load the gromacs module."
    )


def _sed_inplace(path: Path, pairs: List[tuple]) -> None:
    from .render import atomic_write_text
    text = path.read_text()
    for old, new in pairs:
        text = text.replace(old, new)
    atomic_write_text(path, text)


# AMBER OPC water box uses resname/atomname triplet (WAT, O, H1, H2). Other
# resname conventions (SOL/HOH) and ion names from gmx need normalization.
_ION_RENAMES = {
    "NA": ("Na+", "Na+"),  # gmx (uppercase) → AMBER
    "Na": ("Na+", "Na+"),  # gmx (capitalized) → AMBER
    "CL": ("Cl-", "Cl-"),
    "Cl": ("Cl-", "Cl-"),
}
_WATER_RENAMES = {"SOL": "WAT", "HOH": "WAT"}


def _normalize_ions_and_water(pdb_path: Path, salt: Tuple[Tuple[str, str, str], ...] = ()) -> None:
    """Rewrite ATOM records column-aware: ion atom-name + resname → the names of the
    LEaP units (Na+/Cl-, and those of `salt` as `salt_ion` gives them); SOL → WAT. Idempotent."""
    renames = {**{name: (atom, residue) for name, residue, atom in salt}, **_ION_RENAMES}
    out: List[str] = []
    with open(pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 27:
                resname = line[17:20].strip()
                if resname in renames:
                    new_atom, new_res = renames[resname]
                    line = line[:12] + f"{new_atom:^4s}" + line[16] + f"{new_res:>3s}" + line[20:]
                elif resname in _WATER_RENAMES:
                    new_res = _WATER_RENAMES[resname]
                    line = line[:17] + f"{new_res:>3s}" + line[20:]
            out.append(line)
    from .render import atomic_write_text
    atomic_write_text(pdb_path, "".join(out))


def _sha256(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def prepared_reference(directory: Path) -> Path:
    """Original structure for source residue identities, including older builds."""
    cif = directory / "complex.cif"
    summary = directory / "prepare_summary.json"
    if (directory / "residue_map.json").is_file():
        return cif
    if cif.is_file() and summary.is_file():
        original_hash = json.loads(summary.read_text()).get("built_from", {}).get("input_sha256")
        if original_hash == _sha256(cif):
            return cif
    return directory / "complex_orig.pdb"


def prepare_fingerprint(cfg: Dict) -> Dict:
    """What a_top was built from: the forcefield and solvent settings and the
    contents of the input structure and custom parameter files; for input.parm7,
    the contents of the topology and of the coordinates."""
    if cfg["input"].get("parm7"):
        from .config import input_files
        return {"parm7_sha256": _sha256(input_files(cfg, "parm7")[0]),
                "rst7_sha256": [_sha256(p) for p in input_files(cfg, "rst7")]}
    root = Path(cfg["_root"])

    def _resolve(entry: str) -> Path:
        p = Path(entry).expanduser()
        return p if p.is_absolute() else (root / p).resolve()

    ff = cfg["forcefield"]
    return {
        "forcefield": {k: v for k, v in ff.items() if k not in ("custom_prep", "custom_frcmod")},
        "solvent": dict(cfg["solvent"]),
        "input_sha256": _sha256(_resolve(cfg["input"]["pdb"])),
        "custom_sha256": {Path(e).name: _sha256(_resolve(e))
                          for key in ("custom_prep", "custom_frcmod") for e in ff[key]},
    }


def check_prepare_reuse(cfg: Dict, a_top: Path) -> None:
    """Refuse to reuse a_top built from other settings or files than system.yaml
    now names. A topology without a recorded fingerprint (prebuilt, or built by
    an older mdflow) is used as is, with a warning."""
    check_incomplete(a_top, stage="prepare")
    summary = a_top / "prepare_summary.json"
    if not summary.is_file():
        print(f"[mdflow] WARNING: {summary} not found; cannot check that a_top matches "
              f"system.yaml", file=sys.stderr)
        return
    recorded = json.loads(summary.read_text()).get("built_from")
    if recorded is None:
        return
    now = prepare_fingerprint(cfg)
    changed = [k for k in now if recorded.get(k) != now[k]]
    if changed:
        raise RuntimeError(
            f"{a_top} was built from different {', '.join(changed)} than system.yaml now "
            f"gives. To rebuild it run {redo_cmd('prepare')}, or restore the old settings.")


# ---------------------------------------------------------------------------
# input.parm7: a system built elsewhere is checked and copied, not built
# ---------------------------------------------------------------------------

def input_coordinates(a_top: Path, replica: int = 1) -> Path:
    """The coordinates the first MD stage of `replica` starts from: its own
    complex.repNN.rst7 when input.rst7 lists one file per replica, else complex.rst7."""
    own = Path(a_top) / f"complex.rep{int(replica):02d}.rst7"
    return own if own.is_file() else Path(a_top) / "complex.rst7"


def input_trajectory(cfg: Dict, replica: int = 1) -> Path:
    """The trajectory `input.trajectory` names for `replica` (start: mmpbsa)."""
    from .config import input_files
    files = input_files(cfg, "trajectory")
    _refuse_equal_trajectories(files)
    return files[int(replica) - 1] if len(files) > 1 else files[0]


def _refuse_equal_trajectories(files: List[Path]) -> None:
    """The same frames under two names are not two samples. The coordinates decide, because a
    copy with another title or another time origin differs as a file."""
    for i, a in enumerate(files):
        for b in files[:i]:
            if a.is_file() and b.is_file() and _same_frames(a, b):
                raise ValueError(f"input.trajectory: {b} and {a} hold the same data. The same trajectory "
                                 f"counted twice is not a second sample; for one trajectory set replicas: 1")


def _same_frames(a: Path, b: Path) -> bool:
    import numpy as np

    from .analysis import _nc
    if a.samefile(b):
        return True
    try:
        with _nc(a) as first, _nc(b) as second:
            x, y = first["coordinates"], second["coordinates"]
            if x.shape != y.shape:
                return False
            # two runs differ in the first frame, so a copy alone is read to the end
            return all(np.array_equal(x[k:k + 50], y[k:k + 50]) for k in range(0, x.shape[0], 50))
    except (OSError, KeyError, TypeError, ValueError):
        return False                       # not a readable trajectory: reported where it is read


def _parm7_flags(parm: Path) -> set:
    flags = set()
    with open(parm, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                flags.add(line.split()[1])
    return flags


def _read_restart(path: Path):
    _evict_amber_parmed()
    from parmed.amber import Rst7  # type: ignore
    try:
        return Rst7.open(str(path))
    except Exception as exc:
        raise ValueError(f"{path}: not an AMBER restart or coordinate file ({exc})") from exc


def _restart_info(path: Path) -> Dict:
    """Atom count, box and whether velocities are present, for an ASCII or NetCDF restart."""
    rst = _read_restart(path)
    return {"atoms": int(rst.natom), "velocities": bool(rst.hasvels),
            "box": [float(x) for x in rst.box] if rst.hasbox else None}


def _same_restart_state(a, b) -> bool:
    import numpy as np

    if a.natom != b.natom or a.hasbox != b.hasbox or not b.hasvels:
        return False

    def ascii_restart(restart):
        with open(restart.filename, "rb") as stream:
            return not stream.read(4).startswith((b"CDF", b"\x89HDF"))

    # ASCII restarts store coordinates, box and scaled velocities to seven decimals.
    precision = 5.00001e-8 if ascii_restart(a) != ascii_restart(b) else 0.0
    return (np.allclose(a.coordinates, b.coordinates, atol=precision, rtol=0)
            and np.allclose(a.velocities, b.velocities, atol=precision * 20.455, rtol=0)
            and (not a.hasbox or np.allclose(a.box, b.box, atol=precision, rtol=0)))


def draws_velocities(cfg: Dict, rst: Path, stage: str) -> bool:
    """Whether `stage`, entered from the input coordinates `rst`, draws new
    velocities (irest=0, ntx=1) instead of continuing the run saved in the file
    (irest=1, ntx=5): with input.coordinates_only, or when the file holds none.
    minimize and equilibrate never read velocities.

    One restart with velocities for several replicas would start them all from
    the same coordinates and velocities, which is refused."""
    from .config import VELOCITY_STAGES, input_files
    if stage not in VELOCITY_STAGES:
        return False
    if cfg["input"].get("coordinates_only") or not _restart_info(rst)["velocities"]:
        return True
    n = int(cfg.get("replicas", 1))
    if n > 1 and len(input_files(cfg, "rst7")) == 1:
        raise ValueError(
            f"{rst} holds velocities and is the only input.rst7 for replicas: {n}, so every "
            f"replica would start from the same coordinates and velocities. Give one restart per "
            f"replica as a list, set input.coordinates_only: true to draw new velocities for each "
            f"replica, or set replicas: 1")
    if n > 1:
        # by content, among the files of these replicas, or their copies in a_top: the
        # settings may have changed after prepare
        files = input_files(cfg, "rst7")
        if Path(rst).resolve() not in files:
            files = [input_coordinates(Path(rst).parent, r) for r in range(1, n + 1)]
        state = _read_restart(rst)
        same = sum(_same_restart_state(state, _read_restart(p)) for p in files if p.is_file())
        if same > 1:
            raise ValueError(
                f"{rst} holds velocities and is listed {same} times in input.rst7, so those replicas "
                f"would start from the same coordinates and velocities. Give each replica its own "
                f"restart, or set input.coordinates_only: true to draw new velocities for each replica")
    return False


def _check_imported(cfg: Dict, parm: Path, rsts: List[Path], trajs: List[Path]) -> Dict:
    """Fail on what would otherwise surface in a later stage, or not at all: a
    force field mdflow has not been validated with, a topology and coordinates of
    different systems, no periodic box, a net charge, one restart with velocities
    for several replicas of a stage that continues a run."""
    from .config import VELOCITY_STAGES, entry_stage
    if not parm.is_file() or parm.stat().st_size == 0:
        raise FileNotFoundError(f"input.parm7 is missing or empty: {parm}")
    flags = _parm7_flags(parm)
    if "CTITLE" in flags or any(f.startswith("CHARMM_") for f in flags):
        raise ValueError(f"{parm} is a CHARMM-format (chamber) topology. mdflow is validated with the "
                         f"AMBER force fields only and does not run it")
    if any(f.startswith("AMOEBA_") for f in flags):
        raise ValueError(f"{parm} is an AMOEBA topology, which mdflow does not run")
    if "POINTERS" not in flags:
        raise ValueError(f"{parm} is not an AMBER parm7 (no %FLAG POINTERS)")
    _evict_amber_parmed()
    import parmed as pmd  # type: ignore
    top = pmd.load_file(str(parm))
    natom = len(top.atoms)
    charge = float(sum(a.charge for a in top.atoms))
    names = [r.name for r in top.residues]
    n_solute = pdblib.parm_solute_residue_count(parm)
    start = entry_stage(cfg)
    summary: Dict = {"input": "parm7", "atoms": natom, "residues": len(names),
                     "solute_residues": n_solute, "net_charge": round(charge, 4),
                     "WAT": names.count("WAT"), "start": start, "coordinates": {}}
    for src in rsts:
        if not src.is_file():
            raise FileNotFoundError(f"input.rst7 not found: {src}")
        info = _restart_info(src)
        if info["atoms"] != natom:
            raise ValueError(f"{src} has {info['atoms']} atoms, {parm.name} has {natom}: they are "
                             f"not the same system")
        if info["box"] is None:
            raise ValueError(f"{src} has no box. mdflow runs periodic systems only; solvate the "
                             f"system and save the coordinates with the box")
        if start in VELOCITY_STAGES:
            draws_velocities(cfg, src, start)       # refuses replicas that would all start the same
        summary["coordinates"][str(src)] = info      # by path: replicas may share a file name
    _refuse_equal_trajectories(trajs)
    for src in trajs:
        if not src.is_file():
            raise FileNotFoundError(f"input.trajectory not found: {src}")
        from .completion import trajectory_summary
        summary["coordinates"][str(src)] = {"atoms": natom, "frames": len(trajectory_summary(src, natom, need_time=False))}
    # The same neutrality bound as prepare's own topology and the equilibration gate.
    if abs(charge) >= 1e-3:
        raise ValueError(f"{parm} is not neutral (net charge {charge:.4f}). Add counter-ions when "
                         f"building the system")
    if start in ("minimize", "equilibrate"):
        pdblib.check_solute_prefix(parm, n_solute)
    return summary


def import_topology(cfg: Dict, workdir: Path) -> Dict[str, str]:
    """prepare for input.parm7: check the system built elsewhere and copy it to
    {workdir}/a_top/complex.parm7 and complex.rst7 (complex.repNN.rst7 when
    input.rst7 lists one file per replica). Nothing is built or changed."""
    from .config import input_files
    workdir = Path(workdir).resolve()
    a_top = workdir / "a_top"
    a_top.mkdir(parents=True, exist_ok=True)
    parm = input_files(cfg, "parm7")[0]
    rsts = input_files(cfg, "rst7")
    trajs = input_files(cfg, "trajectory")
    for src in [parm, *rsts, *trajs]:
        if a_top in src.parents:
            raise ValueError(f"{src} lies in {a_top}, which prepare rewrites; keep the input files "
                             f"outside a_top")
    summary = _check_imported(cfg, parm, rsts, trajs)
    summary["source"] = {"parm7": str(parm), "rst7": [str(p) for p in rsts],
                         "trajectory": [str(p) for p in trajs]}
    summary["built_from"] = prepare_fingerprint(cfg)
    print(f"[mdflow] prepare: imported {summary}", flush=True, file=sys.stderr)

    begin_recompute(a_top, stage="prepare")
    targets = (["complex.rst7"] if len(rsts) == 1
               else [f"complex.rep{i:02d}.rst7" for i in range(1, len(rsts) + 1)])
    for src, name in zip(rsts, targets):
        shutil.copy2(src, a_top / name)
    if rsts:
        # for looking up residue indices; the stages read the parm7 and rst7 only
        _evict_amber_parmed()
        import parmed as pmd  # type: ignore
        pmd.load_file(str(parm), xyz=str(rsts[0])).save(str(a_top / "complex.pdb"), overwrite=True)
    render.atomic_write_text(a_top / "prepare_summary.json", json.dumps(summary, indent=2) + "\n")
    shutil.copy2(parm, a_top / "final.parm7")
    os.replace(a_top / "final.parm7", a_top / "complex.parm7")   # parm7 last: its presence marks success
    finish_recompute(a_top)
    return {"parm": str(a_top / "complex.parm7"),
            "rst": [str(a_top / name) for name in targets],
            "a_top": str(a_top)}


ResKey = Tuple[str, int, str]          # (auth chain, residue number, insertion code)


def _cif_disulfides(src: Path) -> List[Tuple[ResKey, ResKey]]:
    """Cys SG - Cys SG pairs of the mmCIF struct_conn disulf records."""
    import gemmi
    st = gemmi.read_structure(str(src))
    pairs = []
    for c in st.connections:
        if c.type != gemmi.ConnectionType.Disulf:
            continue
        ends = (c.partner1, c.partner2)
        if any(p.atom_name != "SG" or p.res_id.name not in ("CYS", "CYX") for p in ends):
            raise ValueError(f"{src}: disulf record {c.name} does not join two Cys SG atoms "
                             f"({ends[0]} - {ends[1]}); resolve it before preparation")
        pairs.append(tuple((p.chain_name, p.res_id.seqid.num, p.res_id.seqid.icode.strip())
                           for p in ends))
    return pairs


def _pdb_disulfides(lines: List[str]) -> List[Tuple[ResKey, ResKey]]:
    """Residue pairs of the PDB SSBOND records (columns of the PDB format)."""
    pairs = []
    for line in lines:
        if not line.startswith("SSBOND"):
            continue
        line = line.ljust(36)
        a = (line[15].strip(), int(line[17:21]), line[21].strip())
        b = (line[29].strip(), int(line[31:35]), line[35].strip())
        pairs.append((a, b))
    return pairs


def _check_input_connections(src: Path) -> List[Tuple[ResKey, ResKey]]:
    """Return the Cys-Cys disulfides of the input, which prepare bonds with tleap.
    Any other explicit inter-residue bond (covale, LINK, inter-residue CONECT) is rejected."""
    if src.suffix.lower() in (".cif", ".mmcif"):
        import gemmi
        block = gemmi.cif.read_file(str(src)).sole_block()
        kinds = [str(v).lower() for v in block.find_values("_struct_conn.conn_type_id")]
        unsupported = [v for v in kinds if v == "covale"]
        disulfides = _cif_disulfides(src) if "disulf" in kinds else []
    else:
        lines = src.read_text(errors="replace").splitlines()
        unsupported = []
        disulfides = _pdb_disulfides(lines)
        # LINK does not encode a reliable distinction between coordination and
        # covalent bonds. Resolve such inputs before topology generation.
        unsupported += ["LINK" for line in lines
                        if line.startswith("LINK  ")]
        residues = {int(line[6:11]): line[17:27] for line in lines
                    if line.startswith(('ATOM  ', 'HETATM'))}
        atom_names = {int(line[6:11]): line[12:16].strip() for line in lines
                      if line.startswith(('ATOM  ', 'HETATM'))}
        ss_res = {frozenset(pair) for pair in disulfides}
        for line in lines:
            if not line.startswith('CONECT'):
                continue
            serials = [int(line[i:i + 5]) for i in range(6, len(line), 5)
                       if line[i:i + 5].strip()]
            if len(serials) < 2 or any(serial not in residues for serial in serials):
                raise ValueError(f'{src}: invalid CONECT atom references')
            for other in serials[1:]:
                if residues[other] == residues[serials[0]]:
                    continue
                # a CONECT that restates an SSBOND (SG - SG) is the declared disulfide
                pair = frozenset(_res_key_of_field(residues[s]) for s in (serials[0], other))
                if not (atom_names[serials[0]] == atom_names[other] == "SG" and pair in ss_res):
                    unsupported.append('CONECT')
    if unsupported:
        raise ValueError(
            f"{src}: {len(unsupported)} explicit inter-residue connection(s) "
            f"({', '.join(sorted(set(unsupported)))}) cannot be preserved by prepare. "
            "Use an externally prepared, bond-validated AMBER topology; do not remove "
            "the connection records just to bypass this check. Metal coordination "
            "and covalent bonds must be resolved explicitly."
        )
    _refuse_undeclared_disulfides(src, disulfides)
    return disulfides


def _refuse_undeclared_disulfides(src: Path, declared: List[Tuple[ResKey, ResKey]]) -> None:
    """Two Cys at the distance of a bond, without a record: LEaP would protonate both and the
    MD would push them apart."""
    import gemmi
    known = {frozenset(pair) for pair in declared}
    sulfur = []
    for chain in next(iter(gemmi.read_structure(str(src))), ()):
        for residue in chain:
            if residue.name in ("CYS", "CYX"):
                key = (chain.name, residue.seqid.num, residue.seqid.icode.strip())
                sulfur += [(key, atom.pos, atom.altloc) for atom in residue if atom.name == "SG"]
    # two alternate locations of different names are never there together
    close = sorted({(a, b) if a < b else (b, a) for i, (a, x, p) in enumerate(sulfur) for b, y, q in sulfur[:i]
                    if a != b and x.dist(y) < 2.5 and frozenset((a, b)) not in known
                    and (p == q or "\0" in (p, q))})
    if close:
        shown = ", ".join("-".join(f"{c}:{n}{i}" for c, n, i in pair) for pair in close)
        raise ValueError(f"{src}: the SG atoms of Cys {shown} are closer than 2.5 A, but no disulfide is declared. "
                         "Add an SSBOND record (PDB) or a disulf record of struct_conn (mmCIF), or separate them "
                         "if they are reduced")


def _res_key_of_field(field: str) -> ResKey:
    """ResKey from PDB columns 18-27 (resName, chainID, resSeq, iCode)."""
    field = field.ljust(10)
    return (field[4].strip(), int(field[5:9]), field[9].strip())


def _leap_input(pdb_path: Path, ss_bonds: List[Tuple[int, int]]) -> str:
    """Name of the PDB that tleap loads. `bond mol.N` addresses a residue by its PDB number, which
    is ambiguous with insertion codes or repeated numbers; with disulfides, tleap reads a copy whose
    residues are numbered 1, 2, ... in file order (the indices of _apply_disulfides). Past 9999 the
    numbers wrap; tleap then resolves mol.N to the first residue, the solute."""
    if not ss_bonds:
        return pdb_path.name
    out, prev, n = [], None, 0
    for line in pdb_path.read_text().splitlines(keepends=True):
        if line.startswith(("ATOM  ", "HETATM")):
            if line[17:27] != prev:
                n += 1
                prev = line[17:27]
            line = line[:22] + f"{(n - 1) % 9999 + 1:4d} " + line[27:]
        out.append(line)
    dst = pdb_path.with_name(pdb_path.stem + "_leap.pdb")
    dst.write_text("".join(out))
    return dst.name


def _apply_disulfides(pdb_path: Path, disulfides: List[Tuple[ResKey, ResKey]],
                      source_keys: Dict[ResKey, ResKey] | None = None) -> List[Tuple[int, int]]:
    """Rename the bonded Cys of `pdb_path` to CYX (dropping HG) and return each pair as the
    1-based residue indices tleap gives the solute when it loads this file."""
    if not disulfides:
        return []
    wanted = {k for pair in disulfides for k in pair}
    found, other_names, out = set(), {}, []
    for line in pdb_path.read_text().splitlines(keepends=True):
        if line.startswith(("ATOM  ", "HETATM")):
            key = _res_key_of_field(line[17:27])
            if source_keys is not None:
                key = source_keys[key]
            if key in wanted:
                if line[17:20] not in ("CYS", "CYX"):
                    other_names[key] = line[17:20]
                else:
                    found.add(key)
                    if line[12:16].strip() == "HG":
                        continue
                    line = line[:17] + "CYX" + line[20:]
        out.append(line)
    missing = sorted(wanted - found)
    if missing:
        if missing[0] in other_names:
            raise ValueError(f"input.pdb disulfide residue {missing[0]} is {other_names[missing[0]]}, not Cys")
        raise ValueError(f"{pdb_path}: disulfide residue(s) {missing} not found in the structure")
    pdb_path.write_text("".join(out))
    return _disulfide_indices(pdb_path, disulfides, source_keys)


def _disulfide_indices(pdb_path: Path, disulfides: List[Tuple[ResKey, ResKey]],
                       source_keys: Dict[ResKey, ResKey] | None = None) -> List[Tuple[int, int]]:
    """Each pair as the 1-based indices of its CYX residues in this file, counted as `_leap_input` does."""
    if not disulfides:
        return []
    index: Dict[ResKey, int] = {}
    prev, n = None, 0
    for line in pdb_path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[17:27] != prev:
            prev = line[17:27]
            n += 1
            if line[17:20] == "CYX":
                key = _res_key_of_field(prev)
                key = source_keys.get(key, key) if source_keys is not None else key
                if key in index and any(key in pair for pair in disulfides):
                    raise ValueError(f"input.pdb disulfide residue {key} is ambiguous. "
                                     "Use distinct residue numbers or insertion codes.")
                index[key] = n
    missing = sorted({k for pair in disulfides for k in pair} - set(index))
    if missing:
        raise RuntimeError(f"{pdb_path}: the disulfide residue(s) {missing} are not in this file as CYX")
    return [(index[a], index[b]) for a, b in disulfides]


def prepare_topology(cfg: Dict, workdir: Path) -> Dict[str, str]:
    """Produce {workdir}/a_top/{complex.pdb,complex.parm7,complex.rst7,complex.cif}.

    `cfg` is the merged config dict; `workdir` is the per-system root dir.
    """
    workdir = Path(workdir).resolve()
    a_top = workdir / "a_top"
    a_top.mkdir(parents=True, exist_ok=True)

    # 0. copy / convert input structure to a_top
    src = Path(cfg["input"]["pdb"])
    if not src.is_absolute():
        src = (Path(cfg["_root"]) / src).resolve()
    if not src.exists():
        raise FileNotFoundError(f"input structure missing: {src}")
    disulfides = _check_input_connections(src)
    ions = (salt_ion(cfg["solvent"]["ion_pos"], 1), salt_ion(cfg["solvent"]["ion_neg"], -1))

    # Configured inputs inside a_top are sources, not disposable stage artifacts.
    keep = set()
    for entry in [str(src), *cfg["forcefield"]["custom_prep"], *cfg["forcefield"]["custom_frcmod"]]:
        source = Path(entry).expanduser()
        source = source if source.is_absolute() else Path(cfg["_root"]) / source
        try:
            keep.add(source.resolve().relative_to(a_top).parts[0])
        except ValueError:
            pass
    begin_recompute(a_top, stage="prepare", keep=keep)

    canonical_cif = a_top / "complex.cif"
    canonical_pdb = a_top / "complex.pdb"
    source_keys = None
    if src.suffix.lower() in pdblib.CIF_SUFFIXES:
        if src.resolve() != canonical_cif.resolve():
            shutil.copy2(src, canonical_cif)
        source_keys = pdblib.cif_to_pdb(canonical_cif, canonical_pdb, for_leap=True)
    else:
        shutil.copy2(src, canonical_pdb)
        # write a placeholder CIF for downstream chain-counting
        try:
            import gemmi  # type: ignore
            st = gemmi.read_structure(str(canonical_pdb))
            st.write_minimal_pdb(str(a_top / ".sanity.pdb"))
            doc = st.make_mmcif_document()
            doc.write_file(str(canonical_cif))
        except Exception:
            shutil.copy2(canonical_pdb, canonical_cif)

    # 0b. Cys of the declared disulfides -> CYX; tleap bonds them by residue index (step 4, 9)
    ss_bonds = _apply_disulfides(canonical_pdb, disulfides, source_keys)

    # 1. snapshot original solute layout for TER reinsertion
    original_pdb = a_top / ("leap_source.pdb" if source_keys is not None else "complex_orig.pdb")
    shutil.copy2(canonical_pdb, original_pdb)

    # 2. first TER pass — fix any tleap-friendly TER placements
    pdblib.insert_ter_against_reference(original_pdb, canonical_pdb, canonical_pdb,
                                       sequence_source=src, source_keys=source_keys)

    # 3. copy custom force-field files into a_top
    ff = cfg["forcefield"]
    cfg_root = Path(cfg["_root"])
    staged: Dict[str, Path] = {}
    for key in ("custom_prep", "custom_frcmod"):
        for entry in ff[key]:
            p = Path(entry).expanduser()
            if not p.is_absolute():
                p = (cfg_root / p).resolve()
            if not p.is_file():
                raise FileNotFoundError(f"forcefield.{key} entry {entry!r} not found (looked at {p})")
            if staged.setdefault(p.name, p.resolve()) != p.resolve():
                raise ValueError(f"forcefield custom files {str(staged[p.name])!r} and {str(p)!r} "
                                 f"share the name {p.name!r}; they are copied into a_top/ by name, "
                                 f"so rename one of them")
            dst = a_top / p.name
            if dst.resolve() != p.resolve():      # an entry may already point into a_top/
                shutil.copy2(p, dst)

    # 4. tleap solvate
    leap_ctx = {
        "ff_protein": ff["protein"],
        "ff_water": ff["water"],
        "ff_general": ff["general"],
        "water_box": ff["water_box"],
        "water_frcmod": ff["water_frcmod"],
        "ions_frcmod": ff["ions_frcmod"],
        "extra_atom_types": ff["extra_atom_types"],
        "custom_prep": [Path(p).name for p in ff["custom_prep"]],
        "custom_frcmod": [Path(p).name for p in ff["custom_frcmod"]],
        "buffer_A": cfg["solvent"]["buffer_A"],
        "pdb_in": _leap_input(a_top / "complex.pdb", ss_bonds),
        "parm_out": "solvated.parm7",
        "rst_out": "solvated.rst7",
        "pdb_out": "solvated.pdb",
        "ss_bonds": ss_bonds,
    }
    leap1 = a_top / "leap1.in"
    render.render_to("leap_solvate.in.j2", leap_ctx, leap1)
    _run_tleap("leap1.in", a_top)

    # 5. final box, then parmed → gro/top
    _evict_amber_parmed()
    import parmed as pmd  # type: ignore
    amber = pmd.load_file(str(a_top / "solvated.parm7"), str(a_top / "solvated.rst7"))
    _close_box(amber)
    amber.save(str(a_top / "solvated.gro"), overwrite=True)
    amber.save(str(a_top / "solvated.top"), overwrite=True)

    _sed_inplace(a_top / "solvated.top", [("WAT", "SOL")])

    # 6. gmx grompp + genion
    gmx = _gmx_exec()
    ions_mdp = a_top / "ions.mdp"
    shutil.copy2(render.package_static("ions.mdp"), ions_mdp)
    _grompp_before_ions([gmx, "grompp", "-f", "ions.mdp", "-c", "solvated.gro", "-p",
                         "solvated.top", "-o", "ions.tpr", "-maxwarn", "1"], a_top)
    salt = cfg["solvent"]["ion_concentration"]
    # Pass uppercase ion names so the PDB columns are case-stable across gmx
    # versions; AMBER expects 'Na+' / 'Cl-' which we substitute in step 7.
    pname, nname = ions[0][0], ions[1][0]
    _run([gmx, "genion", "-s", "ions.tpr", "-o", "ionized.gro",
          "-p", "solvated.top", "-neutral", "-conc", str(salt),
          "-pname", pname, "-nname", nname,
          "-seed", "1"], cwd=a_top, input_str="SOL\n")
    ion_box = pmd.load_file(str(a_top / "ionized.gro")).box
    _run([gmx, "editconf", "-f", "ionized.gro", "-o", "ionized.pdb"], cwd=a_top)

    # 7. AMBER-friendly atom & residue names: NA/Na → Na+, CL/Cl → Cl-,
    # SOL/HOH → WAT. Column-aware to survive different gmx output conventions.
    _normalize_ions_and_water(a_top / "ionized.pdb", ions)

    # 8. Restore source sequence breaks and explicit TER before the second tleap.
    # Use the solute PDB snapshot as the reference, NOT the gemmi-written CIF:
    # gemmi collapses many same-resname HETATM (e.g. crystal waters in one chain)
    # to a single auth_seq_id, which makes Bio.PDB's MMCIFParser raise
    # "Atom O defined twice". A second pass that placed TER by per-chain residue
    # counts is gone: Bio.PDB merges a chain's hetero residues listed after another
    # chain into that chain, which moved the count boundary into the next chain.
    pdblib.insert_ter_against_reference(original_pdb, a_top / "ionized.pdb",
                                        a_top / "ionized.pdb", sequence_source=src, source_keys=source_keys)

    # 9. second tleap in the box of step 5; outputs are checked
    # before they take the complex.* names the pipeline keys on. Water between two
    # chains of the input now follows the solute, so the Cys have new indices.
    ss_bonds = _disulfide_indices(a_top / "ionized.pdb", disulfides, source_keys)
    leap2 = a_top / "leap2.in"
    render.render_to("leap_resolvate.in.j2", {
        **leap_ctx, "ss_bonds": ss_bonds, "box_lengths": ion_box[:3],
        "pdb_in": _leap_input(a_top / "ionized.pdb", ss_bonds), "parm_out": "final.parm7",
        "rst_out": "final.rst7", "pdb_out": "final.pdb"}, leap2)
    _run_tleap("leap2.in", a_top)
    # saveAmberParm shifts the coordinates, while savePDB keeps the input frame.
    final_rst = a_top / "final.rst7"
    restart = _read_restart(final_rst)
    restart.coordinates = pmd.load_file(str(a_top / "final.pdb")).coordinates
    restart.write(str(final_rst))
    initial_ions = tuple(sum(r.name == name and len(r.atoms) == 1 for r in amber.residues)
                         for _, name, _ in ions)
    summary = _check_final_topology(a_top / "final.parm7", final_rst, cfg,
                                    n_disulfides=len(ss_bonds), box=ion_box, initial_ions=initial_ions)
    if source_keys is not None:
        sources = pdblib.topology_residue_sources(pmd.load_file(str(a_top / "final.parm7")), canonical_cif)
        mapping = [dict(residue, topology_index=index) for index, residue in sources.items()]
        render.atomic_write_text(a_top / "residue_map.json", json.dumps(mapping, indent=2) + "\n")
    summary["built_from"] = prepare_fingerprint(cfg)
    render.atomic_write_text(a_top / "prepare_summary.json", json.dumps(summary, indent=2) + "\n")
    for ext in ("pdb", "rst7", "parm7"):        # parm7 last: its presence marks success
        os.replace(a_top / f"final.{ext}", a_top / f"complex.{ext}")
    finish_recompute(a_top)

    return {
        "parm": str(a_top / "complex.parm7"),
        "rst": str(a_top / "complex.rst7"),
        "pdb": str(a_top / "complex.pdb"),
        "cif": str(canonical_cif),
        "a_top": str(a_top),
    }
