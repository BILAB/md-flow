"""Select and extract actual trajectory frames, with complete source provenance."""
from __future__ import annotations

from pathlib import Path
import shutil

import numpy as np

from .analysis import (AnalysisError, _integer, _json, _reference_coords, _table, atom_indices, atom_mask,
                       circular_mean, file_hash, imaging_commands, load_completed, load_topology,
                       run_cpptraj, subset_topology)

METHODS = ("uniform", "cluster", "spread", "rmsd")


def _processing(sources: list[dict]) -> str:
    """What was done to the frames of these trajectories, which need not all have a box."""
    steps = {("periodic bond repair and imaging" if source["periodic"] else "no imaging (no box)")
             if "periodic" in source else "autoimage" for source in sources}
    return f"cpptraj: {' or '.join(sorted(steps))}, then common-reference fit"


def cluster_representatives(points: np.ndarray, count: int, seed: int) -> list[int]:
    """Seeded Lloyd k-means; return the nearest real frame to each centroid.

    Distances are Euclidean in the common retained-PC space. Empty clusters are
    errors, not a request to silently change the method or the number of frames.
    """
    _integer(count, "count")
    _integer(seed, "seed", 0)
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or not points.shape[1] or not np.isfinite(points).all():
        raise AnalysisError("Cluster sampling requires finite common-PC vectors")
    unique = np.unique(points, axis=0)
    if count > len(unique):
        raise AnalysisError(f"Requested {count} clusters but only {len(unique)} distinct PC vectors exist")
    rng = np.random.default_rng(seed)
    centers = [unique[int(rng.integers(len(unique)))]]
    # Farthest-first deterministic initialization after a seeded first point.
    for _ in range(1, count):
        distance = ((unique[:, None] - np.array(centers)[None]) ** 2).sum(axis=2).min(axis=1)
        centers.append(unique[int(np.argmax(distance))])
    centers = np.array(centers)
    previous = None
    for _ in range(300):
        distance = ((points[:, None] - centers[None]) ** 2).sum(axis=2)
        labels = distance.argmin(axis=1)
        if previous is not None and np.array_equal(labels, previous):
            break
        previous = labels.copy()
        if len(np.unique(labels)) != count:
            raise AnalysisError("K-means produced an empty cluster; revise count or PCA coordinates")
        centers = np.array([points[labels == i].mean(axis=0) for i in range(count)])
    else:
        raise AnalysisError("K-means did not stabilize in 300 iterations; no snapshots were substituted")
    representatives = []
    for i in range(count):
        members = np.flatnonzero(labels == i)
        nearest = ((points[members] - centers[i]) ** 2).sum(axis=1).argmin()
        representatives.append(int(members[nearest]))
    return representatives


def spread_representatives(values: np.ndarray, count: int) -> list[int]:
    """Frames that cover the sampled range of the given observables.

    Each column is replaced by its rank among the frames, scaled to 0-1 (ties
    share the mean rank), so that no observable dominates by its unit. The
    first frame is the one nearest the median of every column; each further
    frame is the one farthest from the frames already selected.
    """
    _integer(count, "count")
    values = np.asarray(values, dtype=float)
    if values.ndim != 2 or not values.shape[1] or not np.isfinite(values).all():
        raise AnalysisError("Spread sampling requires finite observable values")
    if count > len(values):
        raise AnalysisError(f"Requested {count} snapshots but only {len(values)} eligible frames exist")
    ranks = np.empty_like(values)
    for column in range(values.shape[1]):
        _, inverse, counts = np.unique(values[:, column], return_inverse=True, return_counts=True)
        ranks[:, column] = (np.cumsum(counts) - (counts - 1) / 2 - 0.5)[inverse] / len(values)
    picked = [int(((ranks - 0.5) ** 2).sum(axis=1).argmin())]
    while len(picked) < count:
        separation = ((ranks[:, None] - ranks[picked][None]) ** 2).sum(axis=2).min(axis=1)
        separation[picked] = -np.inf
        picked.append(int(separation.argmax()))
    return picked


def sample_snapshots(analysis_dir: Path, output_dir: Path, *, method: str, count: int,
                     seed: int, nac_only: bool = False, mask: str | None = None,
                     replicas: list[str] | None = None, clustering: str | None = None,
                     per_replica: bool = False, observables: list[str] | None = None,
                     closest_waters: int | None = None, closest_to: str | None = None,
                     water_mask: str | None = None) -> dict:
    """Extract a new, immutable snapshot set from hashed native source frames.

    `uniform` includes evenly spaced eligible frame indices (one frame selects the
    middle index); `cluster` uses shared-PC k-means representatives; `spread`
    covers the sampled range of the listed `observables` (see
    `spread_representatives`). `nac_only` filters these methods without changing
    the requested count, and `per_replica` applies the count to every replica
    separately. `rmsd` takes the representative frames of the `count` most
    populated clusters of the analysis `clustering` entry named by `clustering`;
    with `nac_only` every representative must be a NAC frame.

    The default atom mask is the explicit `masks.snapshot` from the analysis
    YAML, including any essential waters. `closest_waters` adds, frame by frame,
    that many molecules of `water_mask` whose first atom is closest to an atom of
    `closest_to`, so that every snapshot has the same atoms in the same order.
    Every snapshot uses the analysis imaging and fit transform.
    """
    analysis_dir = Path(analysis_dir).resolve()
    _integer(count, "count")
    _integer(seed, "seed", 0)
    if type(nac_only) is not bool or type(per_replica) is not bool or method not in METHODS:
        raise AnalysisError(f"Use method={'|'.join(METHODS)} and boolean nac_only and per_replica")
    if (method == "rmsd") != (clustering is not None):
        raise AnalysisError("method=rmsd requires the ID of a clustering entry, and only that method takes one")
    if (method == "spread") != (observables is not None):
        raise AnalysisError("method=spread requires observable IDs, and only that method takes them")
    water_options = (closest_waters, closest_to, water_mask)
    if any(option is not None for option in water_options) and None in water_options:
        raise AnalysisError("closest_waters, closest_to and water_mask are given together")
    result, frames = load_completed(analysis_dir)
    if method == "cluster" and result["pca"].get("status") == "not_available":
        raise AnalysisError(f"method=cluster needs PCA. {result['pca']['reason']}. "
                            "Analyze more frames or use method=uniform or spread")
    if nac_only and result.get("nac_definition") is None:
        raise AnalysisError("NAC filtering requested but no NAC definition was analyzed")
    included = [rep["id"] for rep in result["replicas"] if rep["status"] == "included"]
    if replicas is not None and (not replicas or len(set(replicas)) != len(replicas)
                                 or not set(replicas).issubset(included)):
        raise AnalysisError("replicas must select unique included replica IDs")
    if method == "rmsd":
        if replicas is not None or per_replica:
            raise AnalysisError("method=rmsd selects among the clusters of all included replicas; "
                                "omit replicas and per_replica")
        if clustering not in result.get("clustering", {}):
            raise AnalysisError(f"No clustering entry {clustering!r} in the analysis")
        entry = result["clustering"][clustering]
        if entry.get("status") == "not_available":
            raise AnalysisError(f"method=rmsd has no representatives for {clustering!r}. {entry['reason']}. "
                                "Change the clustering settings or use method=uniform or spread")
        clusters = sorted(entry["clusters"],
                          key=lambda item: (-item["frames"], item["cluster"]))
        if len(clusters) < count:
            raise AnalysisError(f"Requested {count} snapshots but clustering {clustering!r} has {len(clusters)} clusters")
        chosen = [frames[item["representative"]["index"] - 1] for item in clusters[:count]]
        reasons = [f"representative frame of RMSD cluster {item['cluster']} ({item['frames']} frames) "
                   f"of clustering {clustering}" for item in clusters[:count]]
        if nac_only and not all(frame.get("nac") is True for frame in chosen):
            raise AnalysisError("A cluster representative is not a NAC frame; cluster the NAC frames (frames: nac)")
    else:
        kinds = {item["id"]: item["kind"] for item in result["observables"]}
        if method == "spread" and (not observables or len(set(observables)) != len(observables)
                                   or not set(observables).issubset(kinds)):
            raise AnalysisError("observables must list unique observable IDs of the analysis")
        chosen, reasons = [], []
        for group in ([[name] for name in (replicas or included)] if per_replica else [replicas]):
            eligible = [frame for frame in frames if (group is None or frame["replica"] in group)
                        and (not nac_only or frame.get("nac") is True)]
            if len(eligible) < count:
                raise AnalysisError(f"Requested {count} snapshots but only {len(eligible)} eligible frames exist"
                                    + (f" in replica {group[0]}" if per_replica else ""))
            if method == "uniform":
                indices = ([len(eligible) // 2] if count == 1
                           else np.linspace(0, len(eligible) - 1, count, dtype=int).tolist())
                reason = ["uniform native-frame index"] * count
            elif method == "cluster":
                indices = cluster_representatives(np.array([f["pc"] for f in eligible]), count, seed)
                reason = ["real frame nearest seeded k-means centroid in shared PC space"] * count
            else:
                columns = []
                for name in observables:
                    column = np.array([frame["observables"][name] for frame in eligible])
                    if kinds[name] == "dihedral":  # deviation from the circular mean, free of the +/-180 wrap
                        column = (column - circular_mean(column)[0] + 180.0) % 360.0 - 180.0
                    columns.append(column)
                indices = spread_representatives(np.column_stack(columns), count)
                listed = ", ".join(observables)
                reason = [f"frame nearest the median of {listed} in rank space"] + [
                    f"frame farthest in the rank space of {listed} from the frames already selected"] * (count - 1)
            chosen += [eligible[index] for index in indices]
            reasons += reason
    if len({(f["source"], f["frame"]) for f in chosen}) != len(chosen):
        raise AnalysisError("Snapshot selection contains duplicate source frames")
    topology_path = analysis_dir / "topology.parm7"
    if file_hash(topology_path) != result["topology_sha256"]:
        raise AnalysisError("Analysis topology changed after analysis")
    top = load_topology(topology_path)
    atom_indices(top, result["masks"]["fit"])
    for value in result["imaging"].values():
        atom_indices(top, value)
    mask = result["masks"]["snapshot"] if mask is None else mask
    selected = atom_indices(top, mask)
    solvent = None
    if closest_waters is not None:
        _integer(closest_waters, "closest_waters")
        atom_indices(top, closest_to)
        water_atoms, static = set(atom_indices(top, water_mask)), set(selected)
        candidates = 0
        for residue in {top.atoms[index].residue for index in water_atoms}:
            members = {atom.idx for atom in residue.atoms}
            if not members <= water_atoms or (members & static and not members <= static):
                raise AnalysisError("water_mask and the snapshot mask must select whole water residues")
            candidates += not members & static
        if candidates < closest_waters:
            raise AnalysisError(f"Requested {closest_waters} closest waters but water_mask offers {candidates} "
                                "outside the snapshot mask")
        solvent = f"({water_mask})&!({mask})"
    executable = shutil.which(result["cpptraj"]["path"])
    if executable is None:
        raise AnalysisError("The analysis cpptraj executable is no longer available")
    checked = set()
    for frame in chosen:
        source = result["sources"][frame["source"]]
        if source["path"] not in checked:
            if file_hash(Path(source["path"])) != source["sha256"]:
                raise AnalysisError(f"Source trajectory changed after analysis: {source['path']}")
            checked.add(source["path"])
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=False)
    _json(output_dir / "status.json", {"status": "running"})
    try:
        if method == "cluster":
            shutil.copyfile(analysis_dir / "pca.json", output_dir / "pca.json")
        manifest = {"schema_version": 1, "case": result["case"], "method": method,
                    "seed": seed, "count": count, "per_replica": per_replica, "nac_only": nac_only,
                    "replicas": replicas, "observables": observables,
                    "selection_mask": mask, "analysis_sha256": file_hash(analysis_dir / "result.json"),
                    "frames_sha256": file_hash(analysis_dir / "frames.json"),
                    "topology_sha256": result["topology_sha256"],
                    "reference": result["reference"], "imaging": result["imaging"],
                    "fit_mask": result["masks"]["fit"],
                    "reference_processed_sha256": result["artifact_sha256"]["reference.nc"],
                    "coordinate_processing": _processing([result["sources"][f["source"]] for f in chosen]),
                    "cluster_basis": {**result["pca"], "sha256": file_hash(analysis_dir / "pca.json")}
                    if method == "cluster" else None,
                    "rmsd_clustering": {"id": clustering,
                                        **{key: value for key, value in result["clustering"][clustering].items()
                                           if key != "clusters"}} if method == "rmsd" else None,
                    "closest_waters": {"count": closest_waters, "closest_to": closest_to, "water_mask": water_mask,
                                       "distance": "first atom of the water molecule to the nearest atom of "
                                                   "closest_to, after the analysis imaging"}
                    if solvent else None,
                    "snapshots": []}
        imaging = imaging_commands(result["imaging"])
        shared_topology, mappings, topology_hashes = None, {}, {}
        for index, (frame, reason) in enumerate(zip(chosen, reasons), 1):
            source = result["sources"][frame["source"]]
            directory = output_dir / f"snapshot_{index:03d}"
            directory.mkdir()
            (directory / "source.nc").symlink_to(source["path"])
            (directory / "topology.parm7").symlink_to(topology_path)
            (directory / "reference.nc").symlink_to(analysis_dir / "reference.nc")
            native = frame["frame"]
            image = imaging if source.get("periodic") else ([] if "periodic" in source else imaging[1:])
            atoms, waters = selected, None
            if solvent:
                closest = f"closest {closest_waters} {closest_to} solventmask {solvent} first"
                run_cpptraj(executable, directory, [
                    "parm topology.parm7", f"trajin source.nc {native} {native}", *image,
                    f"{closest} closestout closest_imaged.dat name Imaged", "unstrip",
                    f"{closest} noimage closestout closest.dat name Kept"], "closest")
                found = _table(directory / "closest.dat", closest_waters, 4)
                imaged = _table(directory / "closest_imaged.dat", closest_waters, 4)
                distances = {int(row[3]): float(row[2]) for row in found}
                periodic = {int(row[3]): float(row[2]) for row in imaged}
                if set(distances) != set(periodic) or any(abs(distances[key] - periodic[key]) > 1e-3
                                                          for key in distances):
                    raise AnalysisError(f"Snapshot {index}: the closest waters lie across the periodic boundary "
                                        "after the analysis imaging; choose an imaging anchor at the site")
                residues = [top.atoms[first - 1].residue for first in distances]
                if any(residue.atoms[0].idx != first - 1 for residue, first in zip(residues, distances)):
                    raise AnalysisError("cpptraj closest reported an atom that does not start a water residue")
                waters = [{"topology_residue": residue.idx + 1, "distance_A": distance}
                          for residue, distance in zip(residues, distances.values())]
                atoms = sorted(set(selected) | {atom.idx for residue in residues for atom in residue.atoms})
            extract_mask = atom_mask(atoms) if solvent else mask
            topology_file = "selected.parm7"
            if shared_topology is None or solvent:
                part = subset_topology(top, extract_mask)
                # Source residue labels are kept in the atom mapping.
                labels = {"RESIDUE_NUMBER", "RESIDUE_CHAINID", "RESIDUE_ICODE", "ATOM_NUMBER"}
                parameters = {key: values for key, values in part.parm_data.items() if key not in labels}
                if shared_topology is None:
                    shared_topology = parameters
                    part.save(str(output_dir / topology_file), format="amber")
                elif parameters != shared_topology:
                    topology_file = f"{directory.name}/selected.parm7"
                    part.save(str(output_dir / topology_file), format="amber")
            if topology_file not in topology_hashes:
                topology_hashes[topology_file] = file_hash(output_dir / topology_file)
            mappings[directory.name] = [
                {"output_atom": i + 1, "topology_atom": native_atom + 1, "name": top.atoms[native_atom].name,
                 "resname": top.atoms[native_atom].residue.name,
                 "topology_residue": top.atoms[native_atom].residue.idx + 1}
                for i, native_atom in enumerate(atoms)]
            commands = ["parm topology.parm7", "reference reference.nc",
                        f"trajin source.nc {native} {native}", *image,
                        f"rms Fit {result['masks']['fit']} reference",
                        f"strip !({extract_mask})",
                        "trajout structure.rst7 restart", "trajout structure.pdb pdb"]
            run_cpptraj(executable, directory, commands, "extract")
            coords = _reference_coords(directory / "structure.rst7", 1, len(atoms))
            if coords.shape != (len(atoms), 3) or not np.isfinite(coords).all():
                raise AnalysisError("Snapshot coordinates are missing or inconsistent")
            record = {key: frame[key] for key in ("case", "replica", "stage", "frame", "time_ps")}
            record.update({"source_trajectory": source["path"], "source_sha256": source["sha256"],
                           "method": method, "seed": seed, "nac": frame.get("nac"),
                           "selection_reason": ("NAC-filtered " if nac_only else "") + reason,
                           "coordinates": f"{directory.name}/structure.rst7",
                           "pdb": f"{directory.name}/structure.pdb",
                           "topology": topology_file,
                           "topology_sha256": topology_hashes[topology_file],
                           "coordinate_sha256": file_hash(directory / "structure.rst7"),
                           "pdb_sha256": file_hash(directory / "structure.pdb"),
                           "atoms": len(atoms)})
            if waters is not None:
                record["closest_waters"] = waters
            manifest["snapshots"].append(record)
        # Without closest waters every snapshot holds the same topology atoms: one mapping serves all.
        _json(output_dir / "atom_mapping.json", mappings if solvent else next(iter(mappings.values())))
        _json(output_dir / "manifest.json", manifest)
        _json(output_dir / "status.json", {"status": "complete"})
        return manifest
    except Exception as exc:
        _json(output_dir / "status.json", {"status": "failed", "error": str(exc)})
        raise
