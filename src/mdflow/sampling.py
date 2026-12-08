"""Select and extract actual trajectory frames, with complete source provenance."""
from __future__ import annotations

from pathlib import Path
import shutil

import numpy as np

from .analysis import (AnalysisError, _integer, _json, _reference_coords, atom_indices,
                       file_hash, load_completed, load_topology, run_cpptraj)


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


def sample_snapshots(analysis_dir: Path, output_dir: Path, *, method: str, count: int,
                     seed: int, nac_only: bool = False, mask: str | None = None,
                     replicas: list[str] | None = None, clustering: str | None = None) -> dict:
    """Extract a new, immutable snapshot set from hashed native source frames.

    `uniform` includes evenly spaced eligible frame indices (one frame selects the
    middle index); `cluster` uses shared-PC k-means representatives. `nac_only`
    filters either method without changing the requested count. `rmsd` takes the
    representative frames of the `count` most populated clusters of the analysis
    `clustering` entry named by `clustering`; with `nac_only` every representative
    must be a NAC frame. The default atom mask is the explicit `masks.snapshot`
    from the analysis YAML, including any essential waters. Every snapshot uses
    the analysis imaging and fit transform.
    """
    analysis_dir = Path(analysis_dir).resolve()
    _integer(count, "count")
    _integer(seed, "seed", 0)
    if type(nac_only) is not bool or method not in {"uniform", "cluster", "rmsd"}:
        raise AnalysisError("Use method=uniform|cluster|rmsd and a boolean nac_only")
    if (method == "rmsd") != (clustering is not None):
        raise AnalysisError("method=rmsd requires the ID of a clustering entry, and only that method takes one")
    result, frames = load_completed(analysis_dir)
    if nac_only and result.get("nac_definition") is None:
        raise AnalysisError("NAC filtering requested but no NAC definition was analyzed")
    available = {rep["id"] for rep in result["replicas"] if rep["status"] == "included"}
    if replicas is not None and (not replicas or len(set(replicas)) != len(replicas)
                                 or not set(replicas).issubset(available)):
        raise AnalysisError("replicas must select unique included replica IDs")
    clusters = None
    if method == "rmsd":
        if replicas is not None:
            raise AnalysisError("method=rmsd selects among the clusters of all included replicas; omit replicas")
        if clustering not in result.get("clustering", {}):
            raise AnalysisError(f"No clustering entry {clustering!r} in the analysis")
        clusters = sorted(result["clustering"][clustering]["clusters"],
                          key=lambda item: (-item["frames"], item["cluster"]))
        if len(clusters) < count:
            raise AnalysisError(f"Requested {count} snapshots but clustering {clustering!r} has {len(clusters)} clusters")
        clusters = clusters[:count]
        chosen = [frames[item["representative"]["index"] - 1] for item in clusters]
        if nac_only and not all(frame.get("nac") is True for frame in chosen):
            raise AnalysisError("A cluster representative is not a NAC frame; cluster the NAC frames (frames: nac)")
    else:
        eligible = [frame for frame in frames if (replicas is None or frame["replica"] in replicas)
                    and (not nac_only or frame.get("nac") is True)]
        if len(eligible) < count:
            raise AnalysisError(f"Requested {count} snapshots but only {len(eligible)} eligible frames exist")
        if method == "uniform":
            indices = ([len(eligible) // 2] if count == 1
                       else np.linspace(0, len(eligible) - 1, count, dtype=int).tolist())
        else:
            indices = cluster_representatives(np.array([f["pc"] for f in eligible]), count, seed)
        chosen = [eligible[index] for index in indices]
    identities = {(f["source"], f["frame"]) for f in chosen}
    if len(identities) != count:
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
        top[mask].save(str(output_dir / "selected.parm7"), format="amber")
        mapped_top = load_topology(output_dir / "selected.parm7")
        mapping = [{"output_atom": i + 1, "topology_atom": native + 1,
                    "name": top.atoms[native].name, "resname": top.atoms[native].residue.name,
                    "topology_residue": top.atoms[native].residue.idx + 1}
                   for i, native in enumerate(selected)]
        if [(a.name, a.residue.name) for a in mapped_top.atoms] != [
                (top.atoms[i].name, top.atoms[i].residue.name) for i in selected]:
            raise AnalysisError("Extracted topology atom mapping is inconsistent")
        _json(output_dir / "atom_mapping.json", mapping)
        if method == "cluster":
            shutil.copyfile(analysis_dir / "pca.json", output_dir / "pca.json")
        manifest = {"schema_version": 1, "case": result["case"], "method": method,
                    "seed": seed, "count": count, "nac_only": nac_only, "replicas": replicas,
                    "selection_mask": mask, "analysis_sha256": file_hash(analysis_dir / "result.json"),
                    "frames_sha256": file_hash(analysis_dir / "frames.json"),
                    "topology_sha256": result["topology_sha256"],
                    "reference": result["reference"], "imaging": result["imaging"],
                    "fit_mask": result["masks"]["fit"],
                    "reference_processed_sha256": result["artifact_sha256"]["reference.nc"],
                    "coordinate_processing": "cpptraj autoimage then common-reference fit; no mode displacements",
                    "cluster_basis": {**result["pca"], "sha256": file_hash(analysis_dir / "pca.json")}
                    if method == "cluster" else None,
                    "rmsd_clustering": {"id": clustering,
                                        **{key: value for key, value in result["clustering"][clustering].items()
                                           if key != "clusters"}} if method == "rmsd" else None,
                    "snapshots": []}
        imaging = result["imaging"]
        image_command = f"autoimage anchor {imaging['anchor_mask']} origin"
        for key in ("fixed_mask", "mobile_mask"):
            if key in imaging:
                image_command += f" {key[:-5]} {imaging[key]}"
        for index, frame in enumerate(chosen, 1):
            source = result["sources"][frame["source"]]
            directory = output_dir / f"snapshot_{index:03d}"
            directory.mkdir()
            (directory / "source.nc").symlink_to(source["path"])
            (directory / "topology.parm7").symlink_to(topology_path)
            (directory / "reference.nc").symlink_to(analysis_dir / "reference.nc")
            native = frame["frame"]
            commands = ["parm topology.parm7", "reference reference.nc",
                        f"trajin source.nc {native} {native}", image_command,
                        f"rms Fit {result['masks']['fit']} reference", f"strip !({mask})",
                        "trajout structure.rst7 restart", "trajout structure.pdb pdb"]
            run_cpptraj(executable, directory, commands, "extract")
            coords = _reference_coords(directory / "structure.rst7", 1, len(selected))
            if coords.shape != (len(selected), 3) or not np.isfinite(coords).all():
                raise AnalysisError("Snapshot coordinates are missing or inconsistent")
            record = {key: frame[key] for key in ("case", "replica", "stage", "frame", "time_ps")}
            record.update({"source_trajectory": source["path"], "source_sha256": source["sha256"],
                           "method": method, "seed": seed, "nac": frame.get("nac"),
                           "selection_reason": ("NAC-filtered " if nac_only else "") +
                           ("uniform native-frame index" if method == "uniform" else
                            "real frame nearest seeded k-means centroid in shared PC space"
                            if method == "cluster" else
                            f"representative frame of RMSD cluster {clusters[index - 1]['cluster']} "
                            f"({clusters[index - 1]['frames']} frames) of clustering {clustering}"),
                           "coordinates": f"{directory.name}/structure.rst7",
                           "pdb": f"{directory.name}/structure.pdb",
                           "coordinate_sha256": file_hash(directory / "structure.rst7"),
                           "pdb_sha256": file_hash(directory / "structure.pdb"),
                           "atoms": len(selected)})
            manifest["snapshots"].append(record)
        _json(output_dir / "manifest.json", manifest)
        _json(output_dir / "status.json", {"status": "complete"})
        return manifest
    except Exception as exc:
        _json(output_dir / "status.json", {"status": "failed", "error": str(exc)})
        raise
