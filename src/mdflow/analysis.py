"""Reproducible, topology-indexed analysis of AMBER trajectories.

Coordinates are imaged and fitted by cpptraj. PCA is an unweighted NumPy SVD
of one pooled, fitted atom set; its mean and basis are shared by all replicas.
All atom and native-frame indices in manifests are one-based.
"""
from __future__ import annotations

from contextlib import contextmanager
import csv
import hashlib
import json
import operator
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
import yaml

from .topology import _evict_amber_parmed


class AnalysisError(ValueError):
    """An input or scientific output failed validation."""


OPS = {"<": operator.lt, "<=": operator.le, ">": operator.gt, ">=": operator.ge}
MASK_KEYS = ("fit", "protein_rmsd", "substrate_rmsd", "rmsf", "pca", "snapshot")


def file_hash(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _integer(value, name: str, minimum: int = 1) -> int:
    if type(value) is not int or value < minimum:
        raise AnalysisError(f"{name} must be an integer >= {minimum}")
    return value


def _number(value, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not np.isfinite(value):
        raise AnalysisError(f"{name} must be a finite number")
    return float(value)


def _path(base: Path, value) -> Path:
    if not isinstance(value, str) or not value or "\x00" in value:
        raise AnalysisError("Each input path must be a nonempty string")
    result = (base / value).resolve()
    if not result.is_file():
        raise AnalysisError(f"Input file does not exist: {result}")
    return result


def _text(value, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise AnalysisError(f"{name} must be explicit and nonempty")
    return value


def load_topology(path: Path):
    _evict_amber_parmed()
    from parmed.amber import AmberParm
    top = AmberParm(str(path))
    if not top.atoms:
        raise AnalysisError("Topology contains no atoms")
    return top


def atom_indices(topology, mask: str) -> list[int]:
    # No whitespace, quoting or command delimiters can reach cpptraj's parser.
    if not isinstance(mask, str) or not re.fullmatch(r"[A-Za-z0-9_:@!&|=+*?(),.%/\-]+", mask):
        raise AnalysisError(f"Use a nonempty, single-token static Amber mask: {mask!r}")
    from parmed.amber.mask import AmberMask
    try:
        indices = [i for i, selected in enumerate(AmberMask(topology, mask).Selection()) if selected]
    except Exception as exc:
        raise AnalysisError(f"Invalid Amber mask {mask!r}: {exc}") from exc
    if not indices:
        raise AnalysisError(f"Mask selects no atoms: {mask}")
    return indices


@contextmanager
def _nc(path: Path):
    """Use ParmEd's NetCDF backend without its eager whole-trajectory copy."""
    _evict_amber_parmed()
    from parmed.amber import NetCDFTraj
    reader = NetCDFTraj(str(path), "r")
    try:
        yield reader._ncfile.variables
    finally:
        reader.close()


def _coordinates(path: Path) -> np.ndarray:
    with _nc(path) as variables:
        coords = np.asarray(variables["coordinates"][:], dtype=float).copy()
    if coords.ndim != 3 or coords.shape[-1] != 3 or not np.isfinite(coords).all():
        raise AnalysisError(f"Invalid coordinates: {path}")
    return coords


def _window(path: Path, segment: dict, natoms: int,
            fit_indices: list[int]) -> tuple[list[int], list[float]]:
    start = _integer(segment.get("start"), "trajectory.start")
    end = _integer(segment.get("end"), "trajectory.end")
    stride = _integer(segment.get("stride"), "trajectory.stride")
    origin = _number(segment.get("time_origin_ps"), "time_origin_ps")
    dt = _number(segment.get("frame_interval_ps"), "frame_interval_ps")
    if dt <= 0 or start > end:
        raise AnalysisError("Invalid trajectory time interval or frame window")
    frames = list(range(start, end + 1, stride))
    times = [origin + (frame - 1) * dt for frame in frames]
    with _nc(path) as variables:
        coords = variables.get("coordinates")
        if coords is None or len(coords.shape) != 3 or coords.shape[1:] != (natoms, 3):
            raise AnalysisError(f"Trajectory/topology atom mismatch: {path}")
        if end > coords.shape[0]:
            raise AnalysisError(f"Requested end frame {end} exceeds {coords.shape[0]}: {path}")
        if not {"cell_lengths", "cell_angles"}.issubset(variables):
            raise AnalysisError(f"Periodic imaging requires cell lengths and angles: {path}")
        for index, time in zip(frames, times):
            if not np.isfinite(coords[index - 1]).all():
                raise AnalysisError(f"Nonfinite coordinates: {path}, frame {index}")
            fit = np.asarray(coords[index - 1])[fit_indices]
            if np.linalg.matrix_rank(fit - fit.mean(axis=0)) < 2:
                raise AnalysisError(f"Collinear trajectory fit atoms: {path}, frame {index}")
            lengths = np.asarray(variables["cell_lengths"][index - 1])
            angles = np.asarray(variables["cell_angles"][index - 1])
            if (not np.isfinite(lengths).all() or (lengths <= 0).any()
                    or not np.isfinite(angles).all() or (angles <= 0).any() or (angles >= 180).any()):
                raise AnalysisError(f"Invalid periodic box: {path}, frame {index}")
            if "time" in variables:
                native_time = float(variables["time"][index - 1])
                if not np.isfinite(native_time) or not np.isclose(native_time, time, atol=1e-3, rtol=1e-7):
                    raise AnalysisError(f"Native/configured time mismatch: {path}, frame {index}")
    return frames, times


def _reference_coords(path: Path, frame: int, natoms: int, *, require_box: bool = False) -> np.ndarray:
    with path.open("rb") as stream:
        magic = stream.read(4)
    if magic.startswith(b"CDF") or magic == b"\x89HDF":
        with _nc(path) as variables:
            var = variables["coordinates"]
            if len(var.shape) == 3:
                if var.shape[1:] != (natoms, 3) or frame > var.shape[0]:
                    raise AnalysisError("Reference frame/topology atom mismatch")
                coords = np.array(var[frame - 1], dtype=float)
                box_index = frame - 1
            else:
                if frame != 1:
                    raise AnalysisError("A restart reference has only frame 1")
                coords = np.array(var[:], dtype=float)
                box_index = None
            if require_box:
                if not {"cell_lengths", "cell_angles"}.issubset(variables):
                    raise AnalysisError("Reference imaging requires explicit periodic box data")
                lengths = np.array(variables["cell_lengths"][:] if box_index is None
                                   else variables["cell_lengths"][box_index])
                angles = np.array(variables["cell_angles"][:] if box_index is None
                                  else variables["cell_angles"][box_index])
                if (not np.isfinite(lengths).all() or (lengths <= 0).any()
                        or not np.isfinite(angles).all() or (angles <= 0).any()
                        or (angles >= 180).any()):
                    raise AnalysisError("Reference periodic box is invalid")
    else:
        if frame != 1:
            raise AnalysisError("A restart reference has only frame 1")
        from parmed.amber import Rst7
        restart = Rst7.open(str(path))
        coords = np.asarray(restart.coordinates, dtype=float).reshape(-1, 3)
        if require_box and (restart.box is None or not np.isfinite(restart.box).all()
                            or np.any(np.asarray(restart.box) <= 0)):
            raise AnalysisError("Reference imaging requires a valid explicit periodic box")
    if coords.shape != (natoms, 3) or not np.isfinite(coords).all():
        raise AnalysisError("Reference coordinates/topology atom mismatch or nonfinite coordinates")
    return coords


def run_cpptraj(executable: str, directory: Path, commands: list[str], stem: str) -> None:
    """Run fixed local filenames, retain input/log, and catch cpptraj's zero-exit errors."""
    script = directory / f"{stem}.in"
    log = directory / f"{stem}.log"
    script.write_text("\n".join(commands + ["run", "quit", ""]), encoding="utf-8")
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    with log.open("w", encoding="utf-8") as stream:
        process = subprocess.run([executable, "-i", script.name], cwd=directory,
                                 stdout=stream, stderr=subprocess.STDOUT, env=env, check=False)
    output = log.read_text(errors="replace")
    if process.returncode or re.search(r"^\s*(?:Error:|Error occurred)", output, re.M):
        raise RuntimeError(f"cpptraj failed (exit {process.returncode}); see {log}\n"
                           + "\n".join(output.splitlines()[-12:]))


def _table(path: Path, rows: int, columns: int) -> np.ndarray:
    try:
        values = np.loadtxt(path, comments="#", ndmin=2)
    except (OSError, ValueError) as exc:
        raise AnalysisError(f"Missing or malformed cpptraj output: {path}") from exc
    if values.shape != (rows, columns) or not np.isfinite(values).all():
        raise AnalysisError(f"cpptraj output shape/finite-value failure: {path}: {values.shape}")
    return values


def _nac_criteria(observations: dict[str, np.ndarray], criteria) -> np.ndarray:
    """AND within one atom-pair channel; exact boundaries, no implicit tolerance."""
    if not isinstance(criteria, list) or not criteria:
        raise AnalysisError("nac.criteria must contain at least one explicit criterion")
    result = None
    for criterion in criteria:
        if not isinstance(criterion, dict):
            raise AnalysisError("Each NAC criterion must be a mapping")
        name, op = criterion.get("observable"), criterion.get("op")
        if name not in observations or op not in OPS:
            raise AnalysisError(f"Unknown NAC observable/operator: {name!r}, {op!r}")
        value = _number(criterion.get("value"), "NAC boundary")
        values = np.asarray(observations[name], dtype=float)
        if values.ndim != 1 or not np.isfinite(values).all():
            raise AnalysisError(f"NAC observable is not a finite framewise array: {name}")
        hit = OPS[op](values, value)
        if result is not None and result.shape != hit.shape:
            raise AnalysisError("NAC observables have different frame counts")
        result = hit if result is None else result & hit
    return result


def evaluate_nac_channels(observations: dict[str, np.ndarray], definition: dict) -> dict[str, np.ndarray]:
    """One flat conjunction, or explicitly named alternative atom-pair channels."""
    _text(definition.get("source"), "nac.source")
    if "any_of" not in definition:
        return {"all": _nac_criteria(observations, definition.get("criteria"))}
    if "criteria" in definition:
        raise AnalysisError("Use nac.criteria or nac.any_of, not both")
    alternatives = definition["any_of"]
    if not isinstance(alternatives, list) or not alternatives:
        raise AnalysisError("nac.any_of requires a nonempty list of named channels")
    channels = {}
    for alternative in alternatives:
        if not isinstance(alternative, dict) or "any_of" in alternative:
            raise AnalysisError("Each NAC channel must contain an id and flat criteria")
        name = alternative.get("id")
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name in channels:
            raise AnalysisError("NAC channel IDs must be unique simple names")
        hit = _nac_criteria(observations, alternative.get("criteria"))
        if channels and hit.shape != next(iter(channels.values())).shape:
            raise AnalysisError("NAC channels have different frame counts")
        channels[name] = hit
    return channels


def evaluate_nac(observations: dict[str, np.ndarray], definition: dict) -> np.ndarray:
    """OR across explicit channels; overlapping hits count once per frame."""
    return np.logical_or.reduce(list(evaluate_nac_channels(observations, definition).values()))


def block_summary(values, size: int) -> dict:
    """Descriptive contiguous blocks; incomplete final block is explicit, never a CI."""
    _integer(size, "block_size_frames")
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or values.size == 0 or not np.isfinite(values).all():
        raise AnalysisError("Block summaries require a nonempty finite vector")
    blocks = [{"start_index": start + 1, "end_index": min(start + size, len(values)),
               "frames": len(values[start:start + size]),
               "mean": float(values[start:start + size].mean()),
               "complete": start + size <= len(values)} for start in range(0, len(values), size)]
    return {"frames": len(values), "mean": float(values.mean()), "min": float(values.min()),
            "max": float(values.max()), "block_size_frames": size, "blocks": blocks,
            "uncertainty": "Not estimated; frames and block means may be correlated."}


def common_pca(coordinates: np.ndarray, components: int) -> tuple[dict, np.ndarray]:
    coordinates = np.asarray(coordinates, dtype=float)
    _integer(components, "pca.components")
    if coordinates.ndim != 3 or coordinates.shape[2] != 3 or not np.isfinite(coordinates).all():
        raise AnalysisError("PCA requires finite fitted (frame, atom, xyz) coordinates")
    flat = coordinates.reshape(len(coordinates), -1)
    if len(flat) < 2 or components > min(len(flat) - 1, flat.shape[1]):
        raise AnalysisError("PCA component count exceeds sample/coordinate dimensions")
    mean = flat.mean(axis=0)
    centered = flat - mean
    _, singular, basis = np.linalg.svd(centered, full_matrices=False)
    # Fix arbitrary signs by the largest-magnitude loading. Degenerate eigenspaces
    # can still rotate between BLAS implementations; eigenvalues remain comparable.
    for vector in basis:
        if vector[np.argmax(np.abs(vector))] < 0:
            vector *= -1
    eigenvalues = singular ** 2 / (len(flat) - 1)
    total = float(eigenvalues.sum())
    basis = basis[:components]
    model = {"mean": mean.tolist(), "basis": basis.tolist(),
             "eigenvalues_A2": eigenvalues[:components].tolist(),
             "explained_fraction": (eigenvalues[:components] / total).tolist() if total > 0
             else [0.0] * components,
             "covariance_denominator": len(flat) - 1, "weighting": "equal frames, unweighted atoms",
             "zero_variance": total == 0,
             "note": "One pooled mean/basis; degenerate eigenspaces are not uniquely oriented."}
    return model, centered @ basis.T


def parse_mmpbsa(path: Path, method: str) -> dict:
    """Parse MMPBSA.py binding summaries, preserving reported error column labels."""
    if method not in {"pb", "gb"}:
        raise AnalysisError("MM/PBSA method must be pb or gb")
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if re.search(r"INCONSISTENCIES EXIST WITHIN INTERNAL POTENTIAL|^\s*ERROR:", text, re.I | re.M):
        raise AnalysisError("MM/PBSA output reports an error or inconsistent internal energies")
    unit = re.search(r"\b(kcal/(?:mole|mol)|kJ/(?:mole|mol))\b", text, re.I)
    if not unit:
        raise AnalysisError("MM/PBSA result has no recognized energy units")
    heading = "POISSON BOLTZMANN" if method == "pb" else "GENERALIZED BORN"
    sections = list(re.finditer(r"^\s*(POISSON BOLTZMANN|GENERALIZED BORN)\s*:\s*$", text, re.I | re.M))
    selected = [i for i, match in enumerate(sections) if match.group(1).upper() == heading]
    if len(selected) != 1:
        raise AnalysisError(f"MM/PBSA needs exactly one {heading} result section")
    i = selected[0]
    section = text[sections[i].end():sections[i + 1].start() if i + 1 < len(sections) else len(text)]
    if not re.search(r"Differences\s*\(\s*Complex\s*-\s*Receptor\s*-\s*Ligand\s*\)", section, re.I):
        raise AnalysisError("MM/PBSA binding-difference header is missing")
    if not re.search(r"Energy\s+Component\s+Average\s+Std\.?\s*Dev", section, re.I):
        raise AnalysisError("MM/PBSA average/deviation column header is missing")
    rows = re.findall(r"^\s*DELTA\s+TOTAL\s+([^\n]+)", section, re.M | re.I)
    if len(rows) != 1:
        raise AnalysisError("MM/PBSA needs exactly one DELTA TOTAL row")
    try:
        numbers = [float(token.replace("D", "E").replace("d", "e")) for token in rows[0].split()]
    except ValueError as exc:
        raise AnalysisError("Invalid MM/PBSA DELTA TOTAL numbers") from exc
    if len(numbers) not in (2, 3) or not np.isfinite(numbers).all() or any(v < 0 for v in numbers[1:]):
        raise AnalysisError("Invalid MM/PBSA binding values/deviations")
    return {"status": "parsed", "method": method, "units": unit.group(),
            "delta_total_mean": numbers[0], "reported_std_dev": numbers[1],
            "reported_std_error": numbers[2] if len(numbers) == 3 else None,
            "error_interpretation": "Reported by MMPBSA.py; not corrected for frame correlation.",
            "result_sha256": file_hash(path)}


def _mmpbsa(config: dict | None, base: Path, top, replica_ids: list[str] | None = None) -> dict:
    if config is None:
        return {"status": "absent", "reason": "No existing MM/PBSA result configured"}
    if "replicas" in config:
        if "path" in config or "status" in config:
            raise AnalysisError("MM/PBSA replica results cannot also declare a global path/status")
        entries = config["replicas"]
        if not isinstance(entries, list) or not entries:
            raise AnalysisError("mmpbsa.replicas must be a nonempty list")
        identifiers = [_text(entry.get("id"), "mmpbsa replica id") for entry in entries]
        if len(set(identifiers)) != len(identifiers):
            raise AnalysisError("Duplicate MM/PBSA replica id")
        if replica_ids is not None and set(identifiers) != set(replica_ids):
            raise AnalysisError("MM/PBSA results must account for every included replica exactly once")
        common = {key: value for key, value in config.items() if key != "replicas"}
        results = []
        for entry in entries:
            if "replicas" in entry:
                raise AnalysisError("Nested MM/PBSA replica lists are not supported")
            value = _mmpbsa({**common, **entry}, base, top)
            results.append({"id": entry["id"], **value})
        return {"status": "by_replica", "replicas": results,
                "reason": "Each replica is reported separately; no pooled frame error is inferred."}
    status = config.get("status")
    if status not in {"parse", "absent", "failed", "not_applicable"}:
        raise AnalysisError("mmpbsa.status must be parse, absent, failed or not_applicable")
    if status != "parse":
        return {"status": status, "reason": _text(config.get("reason"), "mmpbsa.reason")
                if status != "absent" else config.get("reason", "No result supplied")}
    if replica_ids is not None and len(replica_ids) != 1:
        raise AnalysisError("Use mmpbsa.replicas to identify results from multiple replicas")
    for key in ("source", "applicability"):
        _text(config.get(key), f"mmpbsa.{key}")
    receptor = atom_indices(top, config.get("receptor_mask"))
    substrate = atom_indices(top, config.get("substrate_mask"))
    if set(receptor) & set(substrate):
        raise AnalysisError("MM/PBSA receptor and substrate masks overlap")
    if config.get("entropy") not in {"not_included", "included", "unknown"}:
        raise AnalysisError("MM/PBSA entropy treatment must be explicit")
    result_path = _path(base, config.get("path"))
    if config["entropy"] == "included":
        raise AnalysisError("DELTA TOTAL is not entropy-corrected; parse an entropy-free summary "
                            "with entropy=not_included or unknown and report entropy separately")
    result = parse_mmpbsa(result_path, config.get("method"))
    result.update({key: config[key] for key in ("source", "applicability", "entropy",
                                              "receptor_mask", "substrate_mask")})
    result["path"] = str(result_path)
    return result


def load_completed(analysis_dir: Path) -> tuple[dict, list[dict]]:
    """Verify immutable analysis data before a downstream sampling/report operation."""
    analysis_dir = Path(analysis_dir)
    result = json.loads((analysis_dir / "result.json").read_text())
    status = json.loads((analysis_dir / "status.json").read_text())
    if result.get("status") != "complete" or status.get("status") != "complete":
        raise AnalysisError("A successfully completed analysis is required")
    for name, expected in result["artifact_sha256"].items():
        target = (analysis_dir / name).resolve()
        if not target.is_relative_to(analysis_dir.resolve()) or file_hash(target) != expected:
            raise AnalysisError(f"Analysis artifact changed after analysis: {name}")
    frames = json.loads((analysis_dir / "frames.json").read_text())
    if len(frames) != result["frames"]:
        raise AnalysisError("Frame count differs from the completed analysis")
    return result, frames


def run_analysis(config_path: Path, output_dir: Path) -> dict:
    """Analyze explicit AMBER windows into a new directory; return result.json data.

    A failed run retains status.json and cpptraj diagnostics. Never resumes or
    overwrites an existing directory. Schedule large analyses externally.
    """
    config_path = Path(config_path).resolve()
    config_bytes = config_path.read_bytes()
    config = yaml.safe_load(config_bytes)
    if not isinstance(config, dict) or config.get("version") != 1:
        raise AnalysisError("Analysis configuration must be a YAML mapping with version: 1")
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=False)
    _json(output_dir / "status.json", {"status": "running"})
    try:
        result = _analyze(config, config_path, output_dir)
        result["config_sha256"] = hashlib.sha256(config_bytes).hexdigest()
        _json(output_dir / "result.json", result)
        _json(output_dir / "status.json", {"status": "complete"})
        return result
    except Exception as exc:
        _json(output_dir / "status.json", {"status": "failed", "error": str(exc)})
        raise


def _analyze(config: dict, config_path: Path, out: Path) -> dict:
    base = config_path.parent
    case = _text(config.get("case"), "case")
    top_path = _path(base, config.get("topology"))
    top_hash = file_hash(top_path)
    top = load_topology(top_path)
    masks = config.get("masks", {})
    selection = {key: atom_indices(top, masks.get(key)) for key in MASK_KEYS}
    if len(selection["fit"]) < 3:
        raise AnalysisError("Fit mask requires at least three noncollinear atoms")
    anchor = config.get("imaging", {}).get("anchor_mask")
    atom_indices(top, anchor)
    imaging = f"autoimage anchor {anchor} origin"
    for key in ("fixed_mask", "mobile_mask"):
        mask = config.get("imaging", {}).get(key)
        if mask is not None:
            atom_indices(top, mask)
            imaging += f" {key[:-5]} {mask}"
    block_size = _integer(config.get("block_size_frames"), "block_size_frames")
    components = _integer(config.get("pca", {}).get("components"), "pca.components")
    executable = shutil.which(str(config.get("cpptraj", "cpptraj")))
    if not executable:
        raise AnalysisError("cpptraj not found; source AmberTools or set cpptraj to its executable")
    version = subprocess.run([executable, "--version"], text=True, capture_output=True, check=True).stdout.strip()
    shutil.copyfile(top_path, out / "topology.parm7")
    if file_hash(out / "topology.parm7") != top_hash:
        raise AnalysisError("Topology changed while analysis was starting")
    _json(out / "config.json", config)
    reference = config.get("reference", {})
    ref_path = _path(base, reference.get("path"))
    ref_hash = file_hash(ref_path)
    ref_frame = _integer(reference.get("frame"), "reference.frame")
    coords = _reference_coords(ref_path, ref_frame, len(top.atoms), require_box=True)
    fit_coords = coords[selection["fit"]]
    if np.linalg.matrix_rank(fit_coords - fit_coords.mean(axis=0)) < 2:
        raise AnalysisError("Reference fit atoms are collinear; orientation is undefined")
    (out / "native_reference").symlink_to(ref_path)
    run_cpptraj(executable, out, ["parm topology.parm7",
                                f"trajin native_reference {ref_frame} {ref_frame}", imaging,
                                "trajout reference.nc netcdf"], "reference")
    imaged_ref = _coordinates(out / "reference.nc")
    if imaged_ref.shape != (1, len(top.atoms), 3):
        raise AnalysisError("Imaged reference atom count mismatch")
    definitions = config.get("observables", [])
    if not isinstance(definitions, list):
        raise AnalysisError("observables must be a list")
    ids = set()
    for observation in definitions:
        name = observation.get("id")
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name in ids:
            raise AnalysisError("Observable IDs must be unique simple names")
        ids.add(name)
        n = {"distance": 2, "angle": 3}.get(observation.get("kind"))
        atoms = observation.get("atoms")
        if n is None or not isinstance(atoms, list) or len(atoms) != n:
            raise AnalysisError(f"Observable {name} must have two distance or three angle atoms")
        matches = [atom_indices(top, mask) for mask in atoms]
        if any(len(match) != 1 for match in matches) or len({m[0] for m in matches}) != n:
            raise AnalysisError(f"Observable {name} masks must each select one distinct atom")
    nac = config.get("nac")
    if nac is not None:
        if type(nac.get("occurrence")) is not bool:
            raise AnalysisError("nac.occurrence must explicitly be true or false")
        evaluate_nac({name: np.zeros(0) for name in ids}, nac)
    replicas = config.get("replicas")
    if not isinstance(replicas, list) or not replicas:
        raise AnalysisError("Provide an explicit nonempty replica list")
    rep_ids, all_frames, sources, results, pca_coords = set(), [], [], [], []
    used_native = set()
    for rep_index, replica in enumerate(replicas):
        rep_id = _text(replica.get("id"), "replica.id")
        if rep_id in rep_ids:
            raise AnalysisError(f"Duplicate replica ID: {rep_id}")
        rep_ids.add(rep_id)
        stage = _text(replica.get("stage"), "replica.stage")
        if type(replica.get("unrestrained")) is not bool:
            raise AnalysisError("replica.unrestrained must be explicit true/false")
        status = replica.get("status", "included")
        if status not in {"included", "excluded", "failed"}:
            raise AnalysisError("replica.status must be included, excluded or failed")
        summary = {"id": rep_id, "stage": stage, "unrestrained": replica["unrestrained"],
                   "status": status}
        results.append(summary)
        if status != "included":
            summary["reason"] = _text(replica.get("reason"), "replica.reason")
            continue
        if nac is not None and nac["occurrence"] and (not replica["unrestrained"] or stage not in {"pr", "production"}):
            raise AnalysisError("Natural NAC occurrence requires unrestrained production; "
                                "set occurrence=false for restrained geometric fractions")
        segments = replica.get("trajectories")
        if not isinstance(segments, list) or not segments:
            raise AnalysisError(f"No explicit trajectories for {rep_id}")
        directory = out / f"replica_{rep_index + 1:03d}"
        directory.mkdir()
        (directory / "topology.parm7").symlink_to("../topology.parm7")
        (directory / "reference.nc").symlink_to("../reference.nc")
        commands = ["parm topology.parm7", "reference reference.nc"]
        frames, previous_time = [], None
        for seg_index, segment in enumerate(segments):
            source = _path(base, segment.get("path"))
            native_frames, times = _window(source, segment, len(top.atoms), selection["fit"])
            source_hash = file_hash(source)
            source_id = len(sources)
            sources.append({"path": str(source), "sha256": source_hash,
                            "replica": rep_id, "stage": stage, "window": segment,
                            "time_validation": "Native times checked when present; otherwise configured"})
            alias = f"source_{seg_index + 1:03d}.nc"
            (directory / alias).symlink_to(source)
            commands.append(f"trajin {alias} {segment['start']} {segment['end']} {segment['stride']}")
            for native_frame, time in zip(native_frames, times):
                key = (source_hash, native_frame)
                if key in used_native or (previous_time is not None and time <= previous_time):
                    raise AnalysisError(f"Repeated source frame or non-increasing time: {rep_id}")
                used_native.add(key)
                previous_time = time
                frames.append({"index": len(all_frames) + len(frames) + 1, "case": case,
                               "replica": rep_id, "stage": stage, "source": source_id,
                               "frame": native_frame, "time_ps": time})
        commands.append(imaging)
        for i, obs in enumerate(definitions):
            commands.append(f"{obs['kind']} Obs{i} {' '.join(obs['atoms'])} "
                            f"{'noimage ' if obs['kind'] == 'distance' else ''}out obs_{i}.dat prec 24.16")
        commands += [f"rms Fit {masks['fit']} reference out fit.dat prec 24.16",
                     f"rms Protein {masks['protein_rmsd']} reference nofit out protein.dat prec 24.16",
                     f"rms Substrate {masks['substrate_rmsd']} reference nofit out substrate.dat prec 24.16",
                     f"atomicfluct Fluct {masks['rmsf']} byatom out rmsf.dat prec 24.16"]
        commands += [f"strip !({masks['pca']})", "trajout pca.nc netcdf"]
        run_cpptraj(executable, directory, commands, "analysis")
        for source_record in sources:
            if source_record["replica"] == rep_id and file_hash(Path(source_record["path"])) != source_record["sha256"]:
                raise AnalysisError(f"Source trajectory changed during analysis: {source_record['path']}")
        n = len(frames)
        observations = {}
        for key in ("fit", "protein", "substrate"):
            values = _table(directory / f"{key}.dat", n, 2)
            if not np.array_equal(values[:, 0], np.arange(1, n + 1)):
                raise AnalysisError("cpptraj frame numbering differs from the requested windows")
            for frame, value in zip(frames, values[:, 1]):
                frame[f"{key}_rmsd_A"] = float(value)
            summary[f"{key}_rmsd_A"] = block_summary(values[:, 1], block_size)
        fluctuations = _table(directory / "rmsf.dat", len(selection["rmsf"]), 2)
        if not np.array_equal(fluctuations[:, 0], np.array(selection["rmsf"]) + 1):
            raise AnalysisError("RMSF atom indices differ from the original topology selection")
        summary["rmsf"] = [{"atom": int(row[0]), "rmsf_A": float(row[1])} for row in fluctuations]
        for i, obs in enumerate(definitions):
            values = _table(directory / f"obs_{i}.dat", n, 2)[:, 1]
            observations[obs["id"]] = values
            for frame, value in zip(frames, values):
                frame.setdefault("observables", {})[obs["id"]] = float(value)
            summary.setdefault("observables", {})[obs["id"]] = block_summary(values, block_size)
        if nac is not None:
            channel_hits = evaluate_nac_channels(observations, nac)
            hits = np.logical_or.reduce(list(channel_hits.values()))
            for frame, hit in zip(frames, hits):
                frame["nac"] = bool(hit)
            summary["nac"] = {"count": int(hits.sum()), "denominator": n,
                              "fraction": float(hits.mean()), "occurrence": nac["occurrence"],
                              "blocks": block_summary(hits.astype(float), block_size)["blocks"]}
            if "any_of" in nac:
                summary["nac"]["channels"] = {}
                for channel, values in channel_hits.items():
                    summary["nac"]["channels"][channel] = {
                        "count": int(values.sum()), "denominator": n,
                        "fraction": float(values.mean()),
                        "blocks": block_summary(values.astype(float), block_size)["blocks"]}
                    for frame, hit in zip(frames, values):
                        frame.setdefault("nac_channels", {})[channel] = bool(hit)
        xyz = _coordinates(directory / "pca.nc")
        if xyz.shape != (n, len(selection["pca"]), 3):
            raise AnalysisError("PCA output atom/frame selection mismatch")
        pca_coords.append(xyz)
        all_frames.extend(frames)
        summary.update({"frames": n, "time_start_ps": frames[0]["time_ps"],
                        "time_end_ps": frames[-1]["time_ps"], "data_dir": directory.name})
    if not all_frames:
        raise AnalysisError("At least one included replica is required")
    pca, projections = common_pca(np.concatenate(pca_coords), components)
    pca["mask"] = masks["pca"]
    pca["atom_indices"] = [i + 1 for i in selection["pca"]]
    pca["replicas"] = [rep["id"] for rep in results if rep["status"] == "included"]
    _json(out / "pca.json", pca)
    for frame, projection in zip(all_frames, projections):
        frame["pc"] = projection.tolist()
    _json(out / "frames.json", all_frames)
    with (out / "frames.csv").open("w", newline="", encoding="utf-8") as stream:
        keys = ["case", "replica", "stage", "source", "frame", "time_ps", "fit_rmsd_A",
                "protein_rmsd_A", "substrate_rmsd_A", "nac"]
        channel_ids = [channel["id"] for channel in nac["any_of"]] if nac and "any_of" in nac else []
        keys.extend(f"nac_{channel}" for channel in channel_ids)
        writer = csv.DictWriter(stream, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        for frame in all_frames:
            row = dict(frame)
            row.update({f"nac_{channel}": frame["nac_channels"][channel] for channel in channel_ids})
            writer.writerow(row)
    atoms = [{"index": a.idx + 1, "name": a.name, "residue": a.residue.idx + 1,
              "resname": a.residue.name, "atomic_number": a.atomic_number} for a in top.atoms]
    result = {"schema_version": 1, "case": case, "status": "complete", "frames": len(all_frames),
              "topology_sha256": top_hash,
              "topology_source": str(top_path), "atoms": atoms, "cpptraj": {"path": executable, "version": version},
              "reference": {"path": str(ref_path), "frame": ref_frame, "sha256": ref_hash,
                            "atom_order": "same supplied topology; AMBER coordinates contain no atom names"},
              "masks": masks, "selection_indices": {k: [i + 1 for i in v] for k, v in selection.items()},
              "imaging": config["imaging"], "observables": definitions, "nac_definition": nac,
              "sources": sources, "replicas": results, "pca": {"model": "pca.json", "components": components},
              "mmpbsa": _mmpbsa(config.get("mmpbsa"), base, top,
                                 [rep["id"] for rep in results if rep["status"] == "included"]),
              "limits": ["Block summaries are descriptive; statistical independence is not established.",
                         "No confidence intervals or convergence claims are inferred.",
                         "AMBER coordinates rely on the declared topology atom order."]}
    if file_hash(ref_path) != ref_hash or file_hash(top_path) != top_hash:
        raise AnalysisError("Reference or topology changed during analysis")
    result["artifact_sha256"] = {name: file_hash(out / name) for name in
                                 ("topology.parm7", "reference.nc", "frames.json", "frames.csv",
                                  "pca.json", "config.json")}
    return result
