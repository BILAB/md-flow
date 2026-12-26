"""Reproducible, topology-indexed analysis of AMBER trajectories.

Coordinates are imaged and fitted by cpptraj. PCA is an unweighted NumPy SVD
of one pooled, fitted atom set; its mean and basis are shared by all replicas.
All atom and native-frame indices in manifests are one-based.

Per replica, every framewise series gets descriptive blocks and a standard
error corrected for the correlation between frames. Across replicas, each
replica contributes one mean; frames are never pooled into an error bar.
"""
from __future__ import annotations

from contextlib import contextmanager
import csv
import hashlib
import json
import math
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


def subset_topology(topology, mask: str):
    """The atoms of ``mask`` as a topology whose Lennard-Jones tables fit its atom types.

    A parmed slice keeps the tables of the full topology. When the slice loses the
    atom type with the highest index, its type count shrinks and the tables no
    longer fit it, so the written file cannot be read back. The tables are cut
    down to the remaining types here.
    """
    part = topology[mask]
    kept, full = part.ptr("ntypes"), topology.ptr("ntypes")
    if kept != full:
        index = topology.parm_data["NONBONDED_PARM_INDEX"]
        pairs = [index[full * i + j] - 1 for i in range(kept) for j in range(i + 1)]
        if min(pairs) < 0:
            raise AnalysisError("A topology with 10-12 hydrogen-bond terms cannot be reduced to a selection")
        for key in ("LENNARD_JONES_ACOEF", "LENNARD_JONES_BCOEF", "LENNARD_JONES_CCOEF"):
            if key in topology.parm_data:
                part.parm_data[key] = [topology.parm_data[key][pair] for pair in pairs]
    return part


def atom_indices(topology, mask: str, *, allow_empty: bool = False) -> list[int]:
    # No whitespace, quoting or command delimiters can reach cpptraj's parser.
    if not isinstance(mask, str) or not re.fullmatch(r"[A-Za-z0-9_:@!&|=+*?(),.%/\-]+", mask):
        raise AnalysisError(f"Use a nonempty, single-token static Amber mask: {mask!r}")
    from parmed.amber.mask import AmberMask
    try:
        indices = [i for i, selected in enumerate(AmberMask(topology, mask).Selection()) if selected]
    except Exception as exc:
        raise AnalysisError(f"Invalid Amber mask {mask!r}: {exc}") from exc
    if not indices and not allow_empty:
        raise AnalysisError(f"Mask selects no atoms: {mask}")
    return indices


def atom_mask(indices: list[int]) -> str:
    """Write sorted zero-based topology indices as an Amber atom mask."""
    parts, start = [], None
    for position, index in enumerate(indices):
        if start is None:
            start = index
        if position + 1 == len(indices) or indices[position + 1] != index + 1:
            parts.append(str(start + 1) if start == index else f"{start + 1}-{index + 1}")
            start = None
    return "@" + ",".join(parts)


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
            fit_indices: list[int]) -> tuple[list[int], list[float], bool]:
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
        has_box = trajectory_has_box(variables)
        for index, time in zip(frames, times):
            if not np.isfinite(coords[index - 1]).all():
                raise AnalysisError(f"Nonfinite coordinates: {path}, frame {index}")
            fit = np.asarray(coords[index - 1])[fit_indices]
            if np.linalg.matrix_rank(fit - fit.mean(axis=0)) < 2:
                raise AnalysisError(f"Collinear trajectory fit atoms: {path}, frame {index}")
            if has_box and not _valid_box(variables["cell_lengths"][index - 1],
                                          variables["cell_angles"][index - 1]):
                raise AnalysisError(f"Invalid periodic box: {path}, frame {index}")
            if "time" in variables:
                native_time = float(variables["time"][index - 1])
                if not np.isfinite(native_time) or not np.isclose(native_time, time, atol=1e-3, rtol=1e-7):
                    raise AnalysisError(f"Native/configured time mismatch: {path}, frame {index}")
    return frames, times, has_box


def trajectory_has_box(variables) -> bool:
    fields = {"cell_lengths", "cell_angles"} & variables.keys()
    if len(fields) == 1:
        raise AnalysisError("Periodic NetCDF data need both cell_lengths and cell_angles")
    return bool(fields)


def _valid_box(lengths, angles) -> bool:
    return (np.isfinite(lengths).all() and np.all(np.asarray(lengths) > 0)
            and np.isfinite(angles).all() and np.all(np.asarray(angles) > 0)
            and np.all(np.asarray(angles) < 180))


def _reference_coords(path: Path, frame: int, natoms: int, *, require_box: bool = False) -> np.ndarray:
    coords, has_box = _reference_data(path, frame, natoms)
    if require_box and not has_box:
        raise AnalysisError("Reference imaging requires explicit periodic box data")
    return coords


def _reference_data(path: Path, frame: int, natoms: int) -> tuple[np.ndarray, bool]:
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
            has_box = trajectory_has_box(variables)
            if has_box:
                lengths = np.array(variables["cell_lengths"][:] if box_index is None
                                   else variables["cell_lengths"][box_index])
                angles = np.array(variables["cell_angles"][:] if box_index is None
                                  else variables["cell_angles"][box_index])
                if not _valid_box(lengths, angles):
                    raise AnalysisError("Reference periodic box is invalid")
    else:
        if frame != 1:
            raise AnalysisError("A restart reference has only frame 1")
        from parmed.amber import Rst7
        restart = Rst7.open(str(path))
        coords = np.asarray(restart.coordinates, dtype=float).reshape(-1, 3)
        has_box = restart.box is not None
        if has_box and not _valid_box(restart.box[:3], restart.box[3:]):
            raise AnalysisError("Reference periodic box is invalid")
    if coords.shape != (natoms, 3) or not np.isfinite(coords).all():
        raise AnalysisError("Reference coordinates/topology atom mismatch or nonfinite coordinates")
    return coords, has_box


def imaging_commands(imaging: dict | None = None) -> list[str]:
    """Make molecules whole before placing them in the primary image."""
    command = "autoimage"
    if imaging is not None:
        command += f" anchor {imaging['anchor_mask']} origin"
        for key in ("fixed_mask", "mobile_mask"):
            if imaging.get(key) is not None:
                command += f" {key[:-5]} {imaging[key]}"
    return ["fiximagedbonds", command]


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


def circular_mean(values) -> tuple[float, float]:
    """Mean direction in degrees, in (-180, 180], and mean resultant length (0 to 1)."""
    radians = np.deg2rad(np.asarray(values, dtype=float))
    sine, cosine = float(np.sin(radians).mean()), float(np.cos(radians).mean())
    return math.degrees(math.atan2(sine, cosine)), math.hypot(sine, cosine)


def block_summary(values, size: int, *, periodic: bool = False, segments: list[slice] | None = None) -> dict:
    """Descriptive contiguous blocks; incomplete final block is explicit, never a CI.

    ``periodic`` marks angles in degrees that wrap at +/-180 (dihedrals): every
    mean is then a circular mean, and the mean resultant length is reported.
    """
    _integer(size, "block_size_frames")
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or values.size == 0 or not np.isfinite(values).all():
        raise AnalysisError("Block summaries require a nonempty finite vector")
    mean = (lambda part: circular_mean(part)[0]) if periodic else (lambda part: float(part.mean()))
    blocks = []
    for segment in segments if segments is not None else [slice(0, len(values))]:
        for start in range(segment.start, segment.stop, size):
            end = min(start + size, segment.stop)
            blocks.append({"start_index": start + 1, "end_index": end, "frames": end - start,
                           "mean": mean(values[start:end]), "complete": end - start == size})
    summary = {"frames": len(values), "mean": mean(values), "min": float(values.min()),
               "max": float(values.max()), "block_size_frames": size, "blocks": blocks,
               "uncertainty": "Not estimated; frames and block means may be correlated."}
    if periodic:
        summary["circular"] = True
        summary["mean_resultant_length"] = circular_mean(values)[1]
    return summary


def correlated_error(values, *, periodic: bool = False, segments: list[slice] | None = None) -> dict:
    """Standard error of a time average, corrected for the correlation between frames.

    The statistical inefficiency is g = 1 + 2 sum_t (1 - t/N) C(t), where C is the
    normalised autocorrelation and the sum stops at its first non-positive value
    (Chodera et al., J. Chem. Theory Comput. 2007, 3, 26). N/g frames count as
    independent. The estimate assumes a stationary series much longer than its
    correlation time; it is not a convergence test. ``periodic`` angles in degrees
    are first expressed as deviations from their circular mean.
    """
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or not np.isfinite(values).all():
        raise AnalysisError("A correlated error requires a finite vector")
    if periodic and values.size:
        values = (values - circular_mean(values)[0] + 180.0) % 360.0 - 180.0
    count = len(values)
    deviation = values - values.mean() if count else values
    variance = float(deviation @ deviation) / count if count else 0.0
    parts = [deviation[segment] for segment in segments] if segments is not None else [deviation]
    longest = max(map(len, parts), default=0)
    if sum(len(part) for part in parts if len(part) > 1) < 4 or variance <= 0:
        return {"status": "not_estimated", "frames": count,
                "reason": "Fewer than four frames in segments with adjacent samples, or a constant series"}
    inefficiency = 1.0
    for lag in range(1, longest):
        covariance_sum = sum(float(part[:-lag] @ part[lag:]) for part in parts if len(part) > lag)
        if covariance_sum <= 0:
            break
        inefficiency += 2.0 * covariance_sum / (count * variance)
    return {"status": "estimated", "frames": count, "statistical_inefficiency": inefficiency,
            "effective_samples": count / inefficiency,
            "std_error": float(values.std(ddof=1)) * math.sqrt(inefficiency / count)}


def replica_statistics(values: dict[str, float], *, periodic: bool = False) -> dict:
    """Mean, sample SD and standard error over replicas; each replica is one sample."""
    data = np.array([_number(value, "replica value") for value in values.values()], dtype=float)
    if data.size == 0:
        raise AnalysisError("Replica statistics require at least one replica")
    if periodic:
        mean = circular_mean(data)[0]
        deviation = (data - mean + 180.0) % 360.0 - 180.0
    else:
        mean = float(data.mean())
        deviation = data - mean
    result = {"n": int(data.size), "mean": mean, "std_dev": None, "std_error": None,
              "values": {name: float(value) for name, value in values.items()}}
    if data.size >= 2:
        result["std_dev"] = float(math.sqrt(float(deviation @ deviation) / (data.size - 1)))
        result["std_error"] = result["std_dev"] / math.sqrt(data.size)
    if periodic:
        result["circular"] = True
    return result


OBSERVABLE_ATOMS = {"distance": 2, "angle": 3, "dihedral": 4}
OBSERVABLE_UNITS = {"distance": "Å", "min_distance": "Å", "angle": "degrees", "dihedral": "degrees"}


def plan_observables(definitions, top) -> list[dict]:
    """Validate the named geometry observables against the topology.

    ``distance``, ``angle`` and ``dihedral`` take two, three and four single-atom
    masks. A ``distance`` with ``center: mass`` or ``center: geometry`` joins the
    centres of two atom groups. ``min_distance`` takes ``pairs`` of single-atom
    masks and reports the shortest pair distance in every frame.
    """
    if not isinstance(definitions, list):
        raise AnalysisError("observables must be a list")
    ids = set()
    for observation in definitions:
        if not isinstance(observation, dict):
            raise AnalysisError("Each observable must be a mapping")
        name, kind = observation.get("id"), observation.get("kind")
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name in ids:
            raise AnalysisError("Observable IDs must be unique simple names")
        ids.add(name)
        if kind == "min_distance":
            pairs = observation.get("pairs")
            if (not isinstance(pairs, list) or len(pairs) < 2
                    or any(not isinstance(pair, list) or len(pair) != 2 for pair in pairs)):
                raise AnalysisError(f"Observable {name} needs pairs: at least two [mask, mask] entries")
            for pair in pairs:
                matches = [atom_indices(top, mask) for mask in pair]
                if any(len(match) != 1 for match in matches) or matches[0] == matches[1]:
                    raise AnalysisError(f"Observable {name} pair masks must each select one distinct atom")
            continue
        count, atoms = OBSERVABLE_ATOMS.get(kind), observation.get("atoms")
        if count is None or not isinstance(atoms, list) or len(atoms) != count:
            raise AnalysisError(f"Observable {name} must have two distance, three angle or four dihedral "
                                "atoms, or min_distance pairs")
        matches = [atom_indices(top, mask) for mask in atoms]
        center = observation.get("center")
        if center is not None:
            if kind != "distance" or center not in {"mass", "geometry"}:
                raise AnalysisError(f"Observable {name}: center applies to a distance and is mass or geometry")
            if set(matches[0]) & set(matches[1]):
                raise AnalysisError(f"Observable {name}: the two atom groups overlap")
        elif any(len(match) != 1 for match in matches) or len({match[0] for match in matches}) != count:
            raise AnalysisError(f"Observable {name} masks must each select one distinct atom"
                                + ("; set center: mass or geometry for a distance between atom groups"
                                   if kind == "distance" else ""))
    return definitions


def observable_commands(definitions: list[dict]) -> list[str]:
    """cpptraj actions for the observables, on imaged frames (distances are not re-imaged)."""
    commands = []
    for i, obs in enumerate(definitions):
        if obs["kind"] == "min_distance":
            commands += [f"distance Obs{i}p{j} {pair[0]} {pair[1]} noimage out obs_{i}_{j}.dat prec 24.16"
                         for j, pair in enumerate(obs["pairs"])]
            continue
        options = ""
        if obs["kind"] == "distance":
            options = "geom noimage " if obs.get("center") == "geometry" else "noimage "
        commands.append(f"{obs['kind']} Obs{i} {' '.join(obs['atoms'])} {options}out obs_{i}.dat prec 24.16")
    return commands


def read_observables(definitions: list[dict], directory: Path, frames: int, block_size: int,
                     segments: list[slice]) -> tuple[dict, dict]:
    """Framewise values and block summaries of the observables of one replica."""
    values, summaries = {}, {}
    for i, obs in enumerate(definitions):
        if obs["kind"] == "min_distance":
            table = np.column_stack([_table(directory / f"obs_{i}_{j}.dat", frames, 2)[:, 1]
                                     for j in range(len(obs["pairs"]))])
            values[obs["id"]] = table.min(axis=1)
            summaries[obs["id"]] = block_summary(values[obs["id"]], block_size, segments=segments)
            closest = np.bincount(table.argmin(axis=1), minlength=table.shape[1])
            summaries[obs["id"]]["closest_pair_frames"] = [
                {"pair": pair, "frames": int(count)} for pair, count in zip(obs["pairs"], closest)]
            continue
        values[obs["id"]] = _table(directory / f"obs_{i}.dat", frames, 2)[:, 1]
        summaries[obs["id"]] = block_summary(values[obs["id"]], block_size,
                                             periodic=obs["kind"] == "dihedral", segments=segments)
    return values, summaries


THERMO_FIELDS = (("temperature_K", r"TEMP\(K\)"), ("total_energy_kcal_mol", "Etot"),
                 ("potential_energy_kcal_mol", "EPtot"), ("volume_A3", "VOLUME"),
                 ("density_g_cm3", "Density"))


def parse_energy_records(paths: list[Path]) -> dict[str, np.ndarray]:
    """Instantaneous energy records of AMBER-format MD outputs, in the order given.

    Reads ``NSTEP = ... TIME(PS) = ...`` records up to the averages section of
    each file. Volume and density are present only for constant-pressure runs.
    """
    rows = []
    for path in paths:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
        end = text.find("A V E R A G E S")
        records = re.split(r"^\s*NSTEP\s*=", text[:end] if end >= 0 else text, flags=re.M)[1:]
        for record in records:
            time = re.search(r"TIME\(PS\)\s*=\s*(\S+)", record)
            if time is None:
                continue
            row = {"time_ps": time.group(1)}
            for key, label in THERMO_FIELDS:
                match = re.search(rf"(?<![A-Za-z0-9]){label}\s*=\s*(\S+)", record)
                if match is not None:
                    row[key] = match.group(1)
            try:
                rows.append({key: float(value) for key, value in row.items()})
            except ValueError as exc:
                raise AnalysisError(f"Unreadable energy record in {path}: {row}") from exc
    if not rows:
        raise AnalysisError("No MD energy records found in energy_outputs")
    keys = list(rows[0])
    if any(list(row) != keys for row in rows) or "temperature_K" not in keys:
        raise AnalysisError("Energy records do not all report the same quantities")
    table = {key: np.array([row[key] for row in rows]) for key in keys}
    if not all(np.isfinite(column).all() for column in table.values()):
        raise AnalysisError("Nonfinite MD energy record")
    if np.any(np.diff(table["time_ps"]) <= 0):
        raise AnalysisError("Energy records have repeated or non-increasing times; list each output once, in order")
    return table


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
    if method == "gb" and re.search(r"^\|\s*igb\s*=\s*66\b", text, re.M):
        heading += " (GBNSR6)"                   # MMPBSA.py also prints the energy of its ordinary GB model
    sections = list(re.finditer(r"^\s*(POISSON BOLTZMANN|GENERALIZED BORN(?: \(GBNSR6\))?)\s*:\s*$", text, re.I | re.M))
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
    difference = re.split(r"Differences\s*\(\s*Complex\s*-\s*Receptor\s*-\s*Ligand\s*\)\s*:?",
                          section, flags=re.I)[1]
    components = []
    for line in difference.splitlines():
        row = re.fullmatch(r"\s*(\S.*?)\s+(-?\d[\d.]*(?:[EeDd][-+]?\d+)?)\s+(\d[\d.]*(?:[EeDd][-+]?\d+)?)"
                           r"(?:\s+(\d[\d.]*(?:[EeDd][-+]?\d+)?))?\s*", line)
        if row is None:
            if components and not line.strip("- \t"):
                continue
            if components:
                break
            continue
        mean, deviation, error = (None if token is None else float(token.replace("D", "E").replace("d", "e"))
                                  for token in row.groups()[1:])
        components.append({"name": " ".join(row.group(1).split()), "mean": mean,
                           "reported_std_dev": deviation, "reported_std_error": error})
    settings = {}
    for name, body in re.findall(r"^\|\s*&(gb|pb|decomp)\s*$([\s\S]*?)^\|\s*/\s*$", text, re.M):
        if name in {method, "decomp"}:
            settings[name] = dict(re.findall(r"(\w+)\s*=\s*([^,\s|]+)", body))
    strip = re.search(r"^\|\s*strip_mask\s*=\s*['\"]([^'\"]+)['\"]", text, re.M)
    if strip:
        settings["strip_mask"] = strip.group(1)
    for key, mask in re.findall(r'^\|\s*(Receptor|Ligand) mask:\s*"([^"]+)"', text, re.M):
        settings[f"{key.lower()}_mask"] = "".join(mask.split())
    return {"status": "parsed", "method": method, "units": unit.group(), "settings": settings,
            "delta_total_mean": numbers[0], "reported_std_dev": numbers[1],
            "reported_std_error": numbers[2] if len(numbers) == 3 else None,
            "components": components,
            "error_interpretation": "Reported by MMPBSA.py; not corrected for frame correlation.",
            "result_sha256": file_hash(path)}


DECOMP_TERMS = ("internal", "van_der_waals", "electrostatic", "polar_solvation",
                "nonpolar_solvation", "total")


def parse_mmpbsa_decomp(path: Path, method: str) -> dict:
    """Parse the per-residue binding differences (DELTAS) of an MMPBSA.py decomposition.

    Reads the comma-separated ``Total Energy Decomposition`` table of the requested
    solvent model. Pairwise decompositions and side-chain/backbone tables are not read.
    """
    if method not in {"pb", "gb"}:
        raise AnalysisError("MM/PBSA method must be pb or gb")
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    model = "Poisson Boltzmann" if method == "pb" else "Generalized Born"
    starts = [i for i, line in enumerate(lines)
              if line.startswith("Energy Decomposition Analysis") and model.lower() in line.lower()]
    if len(starts) != 1:
        raise AnalysisError(f"MM/PBSA decomposition needs exactly one {model} analysis")
    unit = re.search(r"All units (kcal/(?:mole|mol)|kJ/(?:mole|mol))", lines[starts[0]], re.I)
    if not unit:
        raise AnalysisError("MM/PBSA decomposition has no recognized energy units")
    end = next((i for i in range(starts[0] + 1, len(lines))
                if lines[i].startswith("Energy Decomposition Analysis")), len(lines))
    block = lines[starts[0]:end]
    try:
        deltas = next(i for i, line in enumerate(block) if line.strip() == "DELTAS:")
        table = next(i for i in range(deltas, len(block)) if block[i].strip() == "Total Energy Decomposition:")
    except StopIteration as exc:
        raise AnalysisError("MM/PBSA decomposition has no DELTAS total table") from exc
    header = [cell.strip() for cell in block[table + 1].split(",")]
    expected = ["Residue", "Location", "Internal", "", "", "van der Waals", "", "", "Electrostatic", "", "",
                "Polar Solvation", "", "", "Non-Polar Solv.", "", "", "TOTAL", "", ""]
    if header != expected:
        raise AnalysisError("MM/PBSA decomposition is not a per-residue table with the standard columns")
    residues = []
    for line in block[table + 3:]:
        if not line.strip():
            break
        cells = [cell.strip() for cell in line.split(",")]
        label = re.fullmatch(r"(\S+)\s+(\d+)", cells[0]) if len(cells) == 20 else None
        location = re.match(r"([RL])\s", cells[1]) if label else None
        if label is None or location is None:
            raise AnalysisError(f"Malformed MM/PBSA decomposition row: {line[:40]!r}")
        try:
            numbers = [float(cell) for cell in cells[2:]]
        except ValueError as exc:
            raise AnalysisError("Invalid MM/PBSA decomposition numbers") from exc
        if not np.isfinite(numbers).all():
            raise AnalysisError("Nonfinite MM/PBSA decomposition values")
        row = {"resname": label.group(1), "residue": int(label.group(2)),
               "partner": "receptor" if location.group(1) == "R" else "ligand"}
        for i, term in enumerate(DECOMP_TERMS):
            row[term] = {"mean": numbers[3 * i], "reported_std_dev": numbers[3 * i + 1],
                         "reported_std_error": numbers[3 * i + 2]}
        residues.append(row)
    if not residues:
        raise AnalysisError("MM/PBSA decomposition table is empty")
    settings = dict(re.findall(r"\b(idecomp|gbsa)\s*=\s*(\d+)", "\n".join(lines[:starts[0]])))
    return {"status": "parsed", "method": method, "units": unit.group(1), "residues": residues,
            "settings": settings,
            "residue_numbering": "MMPBSA.py complex topology (solvent and ions stripped)",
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
    result["receptor_atoms"] = [index + 1 for index in receptor]
    result["substrate_atoms"] = [index + 1 for index in substrate]
    result.update({key: config[key] for key in ("source", "applicability", "entropy",
                                              "receptor_mask", "substrate_mask")})
    result["path"] = str(result_path)
    result["settings"].update(_mmpbsa_conditions(result_path.parent))
    if config.get("decomp_path") is not None:
        decomp_path = _path(base, config["decomp_path"])
        result["decomposition"] = {**parse_mmpbsa_decomp(decomp_path, config.get("method")),
                                   "path": str(decomp_path)}
    return result


def _mmpbsa_conditions(directory: Path) -> dict:
    """What MMPBSA.py does not print but the energy depends on: the atomic radii of the topology and
    the treatment of the periodic frames. "not recorded" keeps such a result apart from the others."""
    radii = "not recorded"
    topology = directory / "complex.parm7"
    if topology.is_file():
        text = topology.read_text(errors="replace")
        block = {flag: re.search(rf"%FLAG {flag}\s*\n%FORMAT[^\n]*\n(.*?)(?=%FLAG|\Z)", text, re.S)
                 for flag in ("RADIUS_SET", "RADII")}
        if block["RADII"]:                       # the values decide; the name of the set may be the same
            name = block["RADIUS_SET"].group(1).strip() if block["RADIUS_SET"] else "unnamed set"
            values = hashlib.sha256(" ".join(block["RADII"].group(1).split()).encode()).hexdigest()
            radii = f"{name} [{values[:12]}]"
    record = directory / "mmpbsa_inputs.json"
    processing = json.loads(record.read_text()).get("processing", "none") if record.is_file() else "not recorded"
    return {"radius_set": radii, "periodic_processing": processing}


def _mmpbsa_groups(mmpbsa: dict) -> list[dict]:
    """Aggregate only results with the same binding-energy definition."""
    groups = {}
    for row in mmpbsa.get("replicas", []):
        if row["status"] != "parsed":
            continue
        decomposition = row.get("decomposition")
        split = (row.get("receptor_atoms", row.get("receptor_mask")),
                 row.get("substrate_atoms", row.get("substrate_mask")))
        residues = sorted((item["residue"], item["resname"], item["partner"])
                          for item in decomposition["residues"]) if decomposition else []
        terms = sorted(item["name"] for item in row["components"])
        units = row["units"].lower().replace("/mole", "/mol")
        key = json.dumps([row["method"], units, row.get("entropy"), row.get("settings"), split, terms,
                          None if not decomposition else [decomposition["units"].lower().replace("/mole", "/mol"),
                                                          decomposition.get("settings"), residues]], sort_keys=True)
        groups.setdefault(key, []).append(row)
    summaries = []
    for group in groups.values():
        first = group[0]
        terms = {}
        for row in group:
            for item in row["components"]:
                terms.setdefault(item["name"], {})[row["id"]] = item["mean"]
        quantities = {name: {**replica_statistics(values), "unit": first["units"]}
                      for name, values in terms.items()}
        residues = {}
        for row in group:
            for item in row.get("decomposition", {}).get("residues", []):
                residues.setdefault((item["residue"], item["resname"], item["partner"]), {})[row["id"]] = item
        decomposition = []
        for (number, resname, partner), items in residues.items():
            entry = {"residue": number, "resname": resname, "partner": partner, "n": len(group)}
            for term in DECOMP_TERMS:
                statistics = replica_statistics({name: item[term]["mean"] for name, item in items.items()})
                entry[term] = {key: statistics[key] for key in ("mean", "std_dev", "std_error")}
            decomposition.append(entry)
        summaries.append({"replicas": [row["id"] for row in group], "method": first["method"], "units": first["units"],
                          "receptor_mask": first.get("receptor_mask"), "substrate_mask": first.get("substrate_mask"),
                          "settings": first.get("settings", {}),
                          "quantities": quantities, "decomposition": decomposition,
                          "decomposition_units": first.get("decomposition", {}).get("units"),
                          "decomposition_settings": first.get("decomposition", {}).get("settings")})
    return summaries


def across_replicas(replicas: list[dict], definitions: list[dict], mmpbsa: dict) -> dict:
    """Mean, sample SD and standard error of the replica averages.

    Every included replica contributes one time average per quantity; frames are
    never pooled. A hydrogen bond absent from one replica counts there as zero.
    """
    included = [rep for rep in replicas if rep["status"] == "included"]
    quantities = {}

    def add(name: str, values: dict[str, float], unit: str, periodic: bool = False) -> None:
        if values:
            quantities[name] = {**replica_statistics(values, periodic=periodic), "unit": unit}

    for key in ("fit", "protein", "substrate"):
        add(f"{key}_rmsd_A", {rep["id"]: rep[f"{key}_rmsd_A"]["mean"] for rep in included}, "Å")
    for obs in definitions:
        add(f"observables.{obs['id']}", {rep["id"]: rep["observables"][obs["id"]]["mean"] for rep in included},
            OBSERVABLE_UNITS[obs["kind"]], obs["kind"] == "dihedral")
    if included and "nac" in included[0]:
        add("nac.fraction", {rep["id"]: rep["nac"]["fraction"] for rep in included}, "fraction of frames")
        for channel in included[0]["nac"].get("channels", {}):
            add(f"nac.channels.{channel}", {rep["id"]: rep["nac"]["channels"][channel]["fraction"]
                                            for rep in included}, "fraction of frames")
        for variant in included[0].get("nac_variants", {}):
            add(f"nac_variants.{variant}", {rep["id"]: rep["nac_variants"][variant]["fraction"]
                                            for rep in included}, "fraction of frames")
    for name in (included[0].get("measures", {}) if included else {}):
        add(f"measures.{name}", {rep["id"]: rep["measures"][name]["mean"] for rep in included},
            included[0]["measures"][name]["unit"])
    units = {"temperature_K": "K", "total_energy_kcal_mol": "kcal/mol", "potential_energy_kcal_mol": "kcal/mol",
             "volume_A3": "Å³", "density_g_cm3": "g/cm³"}
    for key, unit in units.items():
        add(f"thermo.{key}", {rep["id"]: rep["thermo"]["quantities"][key]["mean"] for rep in included
                              if key in rep.get("thermo", {}).get("quantities", {})}, unit)
    groups = _mmpbsa_groups(mmpbsa)
    if len(groups) == 1:
        quantities.update({f"mmpbsa.{name}": value for name, value in groups[0]["quantities"].items()})
    hbonds = {}
    for name in (included[0].get("hbonds", {}) if included else {}):
        pairs = {}
        for rep in included:
            for pair in rep["hbonds"][name]["pairs"]:
                key = (pair["acceptor"], pair["donor_hydrogen"], pair["donor"])
                pairs.setdefault(key, {other["id"]: 0.0 for other in included})[rep["id"]] = pair["fraction"]
        rows = [{"acceptor": key[0], "donor_hydrogen": key[1], "donor": key[2],
                 **replica_statistics(values), "unit": "fraction of frames"} for key, values in pairs.items()]
        hbonds[name] = sorted(rows, key=lambda row: (-row["mean"], row["acceptor"], row["donor"],
                                                     row["donor_hydrogen"]))
    return {"n_replicas": len(included), "replicas": [rep["id"] for rep in included],
            "quantities": quantities, "hbonds": hbonds, "mmpbsa_groups": groups,
            "mmpbsa_decomposition": groups[0]["decomposition"] if len(groups) == 1 else [],
            "note": "Each replica contributes one time average; frames are not pooled. "
                    "With one replica no deviation or standard error is given."}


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
    imaging = config.get("imaging", {})
    atom_indices(top, imaging.get("anchor_mask"))
    for key in ("fixed_mask", "mobile_mask"):
        mask = config.get("imaging", {}).get(key)
        if mask is not None:
            atom_indices(top, mask)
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
    _, ref_has_box = _reference_data(ref_path, ref_frame, len(top.atoms))
    (out / "native_reference").symlink_to(ref_path)
    run_cpptraj(executable, out, ["parm topology.parm7",
                                f"trajin native_reference {ref_frame} {ref_frame}",
                                *(imaging_commands(imaging) if ref_has_box else []),
                                "trajout reference.nc netcdf"], "reference")
    imaged_ref = _coordinates(out / "reference.nc")
    if imaged_ref.shape != (1, len(top.atoms), 3):
        raise AnalysisError("Imaged reference atom count mismatch")
    fit_coords = imaged_ref[0, selection["fit"]]
    if np.linalg.matrix_rank(fit_coords - fit_coords.mean(axis=0)) < 2:
        raise AnalysisError("masks.fit selects collinear reference atoms. Choose noncollinear atoms")
    from .measures import SECTIONS as measure_sections
    from .measures import collect_measures, fitted_commands, measure_commands, plan_measures
    from .clustering import plan_clustering, replica_commands, run_clustering
    from .distributions import plan_distributions, run_distributions
    from .nac_statistics import nac_statistics, plan_statistics, plan_temperature, plan_variants, variant_hits
    definitions = plan_observables(config.get("observables", []), top)
    ids = {observation["id"] for observation in definitions}
    periodic = {f"observables.{obs['id']}" for obs in definitions if obs["kind"] == "dihedral"}
    measures = plan_measures(config, top)
    nac = config.get("nac")
    if nac is not None:
        if type(nac.get("occurrence")) is not bool:
            raise AnalysisError("nac.occurrence must explicitly be true or false")
        evaluate_nac({name: np.zeros(0) for name in ids}, nac)
    variants = plan_variants(config, ids, nac)
    statistics = plan_statistics(config, nac)
    distributions = plan_distributions(config, definitions)
    temperature = plan_temperature(config)
    nac_hits = {name: {} for name in (["nac"] if nac is not None else []) + [item["id"] for item in variants]}
    nac_times, nac_segments = {}, {}
    clusterings = plan_clustering(config, top, nac is not None)
    replicas = config.get("replicas")
    if not isinstance(replicas, list) or not replicas:
        raise AnalysisError("Provide an explicit nonempty replica list")
    energy_block = None
    if any(isinstance(replica, dict) and "energy_outputs" in replica for replica in replicas):
        energy_block = _integer(config.get("energy_block_size_records"), "energy_block_size_records")
    rep_ids, all_frames, sources, results, pca_coords = set(), [], [], [], []
    artifacts = []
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
        segment_starts, previous_step, box_states = [], None, set()
        for seg_index, segment in enumerate(segments):
            source = _path(base, segment.get("path"))
            native_frames, times, has_box = _window(source, segment, len(top.atoms), selection["fit"])
            box_states.add(has_box)
            step = segment["frame_interval_ps"] * segment["stride"]
            if (previous_time is None or not np.isclose(step, previous_step, rtol=1e-6, atol=1e-9)
                    or not np.isclose(times[0] - previous_time, step, rtol=1e-6, atol=1e-9)):
                segment_starts.append(len(frames))
            previous_step = step
            source_hash = file_hash(source)
            source_id = len(sources)
            sources.append({"path": str(source), "sha256": source_hash,
                            "replica": rep_id, "stage": stage, "window": segment, "periodic": has_box,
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
        if len(box_states) != 1:
            raise AnalysisError("replica.trajectories mixes frames with and without a box. "
                                "Supply only boxed or only unboxed trajectories for each replica")
        frame_segments = [slice(start, end) for start, end in
                          zip(segment_starts, segment_starts[1:] + [len(frames)])]
        if has_box:
            commands += imaging_commands(imaging)
        commands += observable_commands(definitions) + measure_commands(measures, periodic=has_box)
        commands += [f"rms Fit {masks['fit']} reference out fit.dat prec 24.16",
                     f"rms Protein {masks['protein_rmsd']} reference nofit out protein.dat prec 24.16",
                     f"rms Substrate {masks['substrate_rmsd']} reference nofit out substrate.dat prec 24.16",
                     f"atomicfluct Fluct {masks['rmsf']} byatom out rmsf.dat prec 24.16",
                     f"atomicfluct FluctRes {masks['rmsf']} byres out rmsf_res.dat prec 24.16"]
        commands += fitted_commands(measures) + replica_commands(clusterings)
        commands += [f"strip !({masks['pca']})", "trajout pca.nc netcdf"]
        run_cpptraj(executable, directory, commands, "analysis")
        for source_record in sources:
            if source_record["replica"] == rep_id and file_hash(Path(source_record["path"])) != source_record["sha256"]:
                raise AnalysisError(f"Source trajectory changed during analysis: {source_record['path']}")
        n = len(frames)
        series = {}
        error_segments = {}
        for key in ("fit", "protein", "substrate"):
            values = _table(directory / f"{key}.dat", n, 2)
            if not np.array_equal(values[:, 0], np.arange(1, n + 1)):
                raise AnalysisError("cpptraj frame numbering differs from the requested windows")
            for frame, value in zip(frames, values[:, 1]):
                frame[f"{key}_rmsd_A"] = float(value)
            summary[f"{key}_rmsd_A"] = block_summary(values[:, 1], block_size, segments=frame_segments)
            series[f"{key}_rmsd_A"] = values[:, 1]
        fluctuations = _table(directory / "rmsf.dat", len(selection["rmsf"]), 2)
        if not np.array_equal(fluctuations[:, 0], np.array(selection["rmsf"]) + 1):
            raise AnalysisError("RMSF atom indices differ from the original topology selection")
        summary["rmsf"] = [{"atom": int(row[0]), "rmsf_A": float(row[1])} for row in fluctuations]
        residues = sorted({top.atoms[i].residue.idx + 1 for i in selection["rmsf"]})
        fluctuations = _table(directory / "rmsf_res.dat", len(residues), 2)
        if not np.array_equal(fluctuations[:, 0], residues):
            raise AnalysisError("RMSF residue numbers differ from the original topology selection")
        summary["rmsf_by_residue"] = [{"residue": int(row[0]), "resname": top.residues[int(row[0]) - 1].name,
                                       "rmsf_A": float(row[1])} for row in fluctuations]
        observations, observable_summaries = read_observables(definitions, directory, n, block_size, frame_segments)
        for name, values in observations.items():
            for frame, value in zip(frames, values):
                frame.setdefault("observables", {})[name] = float(value)
            summary.setdefault("observables", {})[name] = observable_summaries[name]
            series[f"observables.{name}"] = values
        measure_summary, measure_series = collect_measures(measures, directory, n)
        summary.update(measure_summary)
        if "correlation" in measure_summary:
            artifacts.append(measure_summary["correlation"]["file"])
        for name, item in measure_series.items():
            for frame, value in zip(frames, item["values"]):
                frame.setdefault("measures", {})[name] = float(value)
            summary.setdefault("measures", {})[name] = {**block_summary(item["values"], block_size,
                                                                         segments=frame_segments),
                                                        "unit": item["unit"]}
            series[f"measures.{name}"] = item["values"]
        if "energy_outputs" in replica:
            outputs = replica["energy_outputs"]
            if not isinstance(outputs, list) or not outputs:
                raise AnalysisError(f"energy_outputs of {rep_id} must be a nonempty list of MD output files")
            outputs = [_path(base, value) for value in outputs]
            records = parse_energy_records(outputs)
            record_times = records["time_ps"]
            left = [frames[part.start]["time_ps"] - 1e-6 for part in frame_segments]
            right = [frames[part.stop - 1]["time_ps"] + 1e-6 for part in frame_segments]
            starts = np.searchsorted(record_times, left)
            ends = np.searchsorted(record_times, right, side="right")
            indices = [np.arange(max(start, previous_end), end)
                       for start, end, previous_end in zip(starts, ends, [0, *ends[:-1]])]
            counts = np.cumsum([0, *(len(part) for part in indices)]).tolist()
            indices = np.concatenate(indices)
            if not len(indices):
                raise AnalysisError(f"No energy record of {rep_id} lies in the analyzed time windows. "
                                    "Set energy_outputs to files with matching times")
            record_segments = [slice(start, end) for start, end in zip(counts[:-1], counts[1:]) if end > start]
            records = {key: values[indices] for key, values in records.items()}
            with (directory / "thermo.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream)
                writer.writerow(records)
                writer.writerows(zip(*(values.tolist() for values in records.values())))
            artifacts.append(f"{directory.name}/thermo.csv")
            summary["thermo"] = {
                "records": len(indices), "file": f"{directory.name}/thermo.csv",
                "time_start_ps": float(records["time_ps"][0]), "time_end_ps": float(records["time_ps"][-1]),
                "sources": [{"path": str(path), "sha256": file_hash(path)} for path in outputs],
                "quantities": {key: block_summary(values, energy_block, segments=record_segments)
                               for key, values in records.items() if key != "time_ps"}}
            for key, values in records.items():
                if key != "time_ps":
                    series[f"thermo.{key}"] = values
                    error_segments[f"thermo.{key}"] = record_segments
        if nac is not None:
            channel_hits = evaluate_nac_channels(observations, nac)
            hits = np.logical_or.reduce(list(channel_hits.values()))
            series["nac"] = hits.astype(float)
            for frame, hit in zip(frames, hits):
                frame["nac"] = bool(hit)
            summary["nac"] = {"count": int(hits.sum()), "denominator": n,
                              "fraction": float(hits.mean()), "occurrence": nac["occurrence"],
                              "blocks": block_summary(hits.astype(float), block_size, segments=frame_segments)["blocks"]}
            if "any_of" in nac:
                summary["nac"]["channels"] = {}
                for channel, values in channel_hits.items():
                    summary["nac"]["channels"][channel] = {
                        "count": int(values.sum()), "denominator": n,
                        "fraction": float(values.mean()),
                        "blocks": block_summary(values.astype(float), block_size, segments=frame_segments)["blocks"]}
                    for frame, hit in zip(frames, values):
                        frame.setdefault("nac_channels", {})[channel] = bool(hit)
            nac_hits["nac"][rep_id] = hits
            nac_times[rep_id] = np.array([frame["time_ps"] for frame in frames])
            nac_segments[rep_id] = frame_segments
        for variant in variants:
            hits = variant_hits(observations, variant)
            series[f"nac_variants.{variant['id']}"] = hits.astype(float)
            for frame, hit in zip(frames, hits):
                frame.setdefault("nac_variants", {})[variant["id"]] = bool(hit)
            summary.setdefault("nac_variants", {})[variant["id"]] = {
                "count": int(hits.sum()), "denominator": n, "fraction": float(hits.mean()),
                "blocks": block_summary(hits.astype(float), block_size, segments=frame_segments)["blocks"]}
            nac_hits[variant["id"]][rep_id] = hits
        summary["correlated_error"] = {name: correlated_error(values, periodic=name in periodic,
                                                               segments=error_segments.get(name, frame_segments))
                                       for name, values in series.items()}
        xyz = _coordinates(directory / "pca.nc")
        if xyz.shape != (n, len(selection["pca"]), 3):
            raise AnalysisError("PCA output atom/frame selection mismatch")
        pca_coords.append(xyz)
        all_frames.extend(frames)
        summary.update({"frames": n, "time_start_ps": frames[0]["time_ps"],
                        "time_end_ps": frames[-1]["time_ps"], "data_dir": directory.name})
    if not all_frames:
        raise AnalysisError("At least one included replica is required")
    if len(all_frames) == 1:
        pca = {"status": "not_available", "reason": "PCA requires at least two analyzed frames"}
        projections = []
    else:
        maximum = min(len(all_frames) - 1, 3 * len(selection["pca"]))
        if components > maximum:
            raise AnalysisError(f"pca.components exceeds the available dimensions. Use at most {maximum}")
        pca, projections = common_pca(np.concatenate(pca_coords), components)
    pca["mask"] = masks["pca"]
    pca["atom_indices"] = [i + 1 for i in selection["pca"]]
    pca["replicas"] = [rep["id"] for rep in results if rep["status"] == "included"]
    _json(out / "pca.json", pca)
    for frame, projection in zip(all_frames, projections):
        frame["pc"] = projection.tolist()
    clustering, cluster_files = run_clustering(
        clusterings, out, executable, top,
        [(rep["id"], rep["data_dir"], rep["frames"]) for rep in results if rep["status"] == "included"], all_frames)
    artifacts += cluster_files
    population = None
    if statistics is not None:
        included = [rep for rep in results if rep["status"] == "included"]
        population = nac_statistics(
            statistics, temperature, nac_hits, nac_times, nac_segments,
            {name: {rep["id"]: rep["correlated_error"]["nac" if name == "nac" else f"nac_variants.{name}"]
                    .get("statistical_inefficiency") for rep in included} for name in nac_hits}, out)
        artifacts.append(population["visits_file"])
    distribution, distribution_files = run_distributions(distributions, all_frames, temperature, out)
    artifacts += distribution_files
    _json(out / "frames.json", all_frames)
    with (out / "frames.csv").open("w", newline="", encoding="utf-8") as stream:
        keys = ["case", "replica", "stage", "source", "frame", "time_ps", "fit_rmsd_A",
                "protein_rmsd_A", "substrate_rmsd_A", "nac"]
        channel_ids = [channel["id"] for channel in nac["any_of"]] if nac and "any_of" in nac else []
        keys.extend(f"nac_{channel}" for channel in channel_ids)
        keys.extend(f"nac_variant_{variant['id']}" for variant in variants)
        keys.extend(f"cluster_{plan['id']}" for plan in clusterings)
        keys.extend(all_frames[0].get("measures", {}))
        writer = csv.DictWriter(stream, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        for frame in all_frames:
            row = {**frame, **frame.get("measures", {})}
            row.update({f"nac_{channel}": frame["nac_channels"][channel] for channel in channel_ids})
            row.update({f"nac_variant_{name}": hit for name, hit in frame.get("nac_variants", {}).items()})
            row.update({f"cluster_{plan['id']}": frame["clusters"][plan["id"]] for plan in clusterings})
            writer.writerow(row)
    atoms = [{"index": a.idx + 1, "name": a.name, "residue": a.residue.idx + 1,
              "resname": a.residue.name, "atomic_number": a.atomic_number} for a in top.atoms]
    mmpbsa = _mmpbsa(config.get("mmpbsa"), base, top,
                     [rep["id"] for rep in results if rep["status"] == "included"])
    result = {"schema_version": 1, "case": case, "status": "complete", "frames": len(all_frames),
              "topology_sha256": top_hash,
              "topology_source": str(top_path), "atoms": atoms, "cpptraj": {"path": executable, "version": version},
              "reference": {"path": str(ref_path), "frame": ref_frame, "sha256": ref_hash,
                            "atom_order": "same supplied topology; AMBER coordinates contain no atom names"},
              "masks": masks,
              "selection_indices": {**{k: [i + 1 for i in v] for k, v in selection.items()},
                                    **({"correlation": measures["correlation"]["atom_indices"]}
                                       if measures["correlation"] else {})},
              "imaging": config["imaging"], "observables": definitions, "nac_definition": nac,
              "nac_variants": variants, "nac_statistics": population, "distributions": distribution,
              "measures": {key: config[key] for key in measure_sections if config.get(key)},
              "clustering": clustering,
              "sources": sources, "replicas": results,
              "pca": {"model": "pca.json", **(
                  {"status": pca["status"], "reason": pca["reason"]} if "status" in pca else
                  {"components": components, "explained_fraction": pca["explained_fraction"]})},
              "mmpbsa": mmpbsa,
              "across_replicas": across_replicas(results, definitions, mmpbsa),
              "limits": ["Block summaries are descriptive; statistical independence is not established.",
                         "No confidence intervals or convergence claims are inferred."
                         if population is None else
                         "The NAC interval resamples time blocks; it holds only when a block is much longer "
                         "than the correlation time of the NAC series. No convergence claim is inferred.",
                         "AMBER coordinates rely on the declared topology atom order.",
                         "Within-replica standard errors assume a stationary series much longer "
                         "than its correlation time.",
                         "Across-replica standard errors treat each replica as one sample."]}
    if file_hash(ref_path) != ref_hash or file_hash(top_path) != top_hash:
        raise AnalysisError("Reference or topology changed during analysis")
    result["artifact_sha256"] = {name: file_hash(out / name) for name in
                                 ("topology.parm7", "reference.nc", "frames.json", "frames.csv",
                                  "pca.json", "config.json", *artifacts)}
    return result
