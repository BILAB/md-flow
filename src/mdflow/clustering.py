"""RMSD clustering of the analyzed frames with cpptraj ``cluster``.

The optional ``clustering`` list of the analysis YAML groups the frames of all
included replicas by the pairwise RMSD of one atom selection. The algorithm and
every parameter are explicit. Each replica's cpptraj pass writes the selected
atoms after the fit to the common reference; one further cpptraj run per entry
clusters those coordinates and names a representative frame for each cluster.
"""
from __future__ import annotations

from pathlib import Path
import re

import numpy as np

from .analysis import AnalysisError, _integer, _number, _table, atom_indices, run_cpptraj, subset_topology
from .measures import _entries, _positive

METHOD_KEYS = {"hierarchical": ({"linkage"}, {"clusters", "epsilon"}),
               "kmeans": ({"clusters"}, set()),
               "dbscan": ({"epsilon", "min_points"}, set())}
SETTINGS = ("mask", "method", "linkage", "clusters", "epsilon", "min_points", "fit", "frames", "sieve")
LINKAGE = {"average": "averagelinkage", "complete": "complete", "single": "linkage"}
QUALITY = {"dbi": r"#DBI:\s*(\S+)", "psf": r"#pSF:\s*(\S+)", "ssr_sst": r"#SSR/SST:\s*(\S+)"}


def plan_clustering(config: dict, top, nac_defined: bool) -> list[dict]:
    """Validate the optional ``clustering`` entries against the topology."""
    plans = []
    for entry in _entries(config, "clustering", SETTINGS[:2], SETTINGS[2:]):
        name, method = entry["id"], entry["method"]
        if method not in METHOD_KEYS:
            raise AnalysisError(f"clustering entry {name}: method must be hierarchical, kmeans or dbscan")
        required, optional = METHOD_KEYS[method]
        given = set(entry) & {"linkage", "clusters", "epsilon", "min_points"}
        if not required <= given or given - required - optional:
            raise AnalysisError(f"clustering entry {name}: {method} takes {sorted(required)}"
                                + (f" and at least one of {sorted(optional)}" if optional else ""))
        if method == "hierarchical":
            if entry["linkage"] not in LINKAGE:
                raise AnalysisError(f"clustering entry {name}: linkage must be average, complete or single")
            if not given & optional:
                raise AnalysisError(f"clustering entry {name}: give clusters, epsilon or both")
        if "clusters" in entry:
            _integer(entry["clusters"], "clustering.clusters", 2 if method == "kmeans" else 1)
        if "epsilon" in entry:
            _positive(entry["epsilon"], "clustering.epsilon")
        if "min_points" in entry:
            _integer(entry["min_points"], "clustering.min_points")
        fit, frames = entry.get("fit", False), entry.get("frames", "all")
        if type(fit) is not bool or frames not in {"all", "nac"}:
            raise AnalysisError(f"clustering entry {name}: fit is true or false, frames is all or nac")
        if frames == "nac" and not nac_defined:
            raise AnalysisError(f"clustering entry {name}: frames: nac requires a nac definition")
        if "sieve" in entry and _integer(entry["sieve"], "clustering.sieve") < 2:
            raise AnalysisError("clustering.sieve must be 2 or more")
        indices = atom_indices(top, entry["mask"])
        if fit and len(indices) < 3:
            raise AnalysisError(f"clustering entry {name}: fit: true requires at least three atoms")
        plans.append({**entry, "fit": fit, "frames": frames, "atom_indices": [i + 1 for i in indices]})
    return plans


def replica_commands(plans: list[dict]) -> list[str]:
    """cpptraj actions of one replica: write each selection after the common fit."""
    commands = []
    for i, plan in enumerate(plans):
        commands += [f"strip !({plan['mask']})", f"outtraj cluster_{i}.nc netcdf", "unstrip"]
    return commands


def cluster_command(plan: dict) -> str:
    """The cpptraj ``cluster`` analysis of one entry, on the stripped coordinates."""
    if plan["method"] == "hierarchical":
        algorithm = "hieragglo"
        if "clusters" in plan:
            algorithm += f" clusters {plan['clusters']}"
        if "epsilon" in plan:
            algorithm += f" epsilon {_number(plan['epsilon'], 'clustering.epsilon')!r}"
        algorithm += f" {LINKAGE[plan['linkage']]}"
    elif plan["method"] == "kmeans":
        algorithm = f"kmeans clusters {plan['clusters']}"
    else:
        algorithm = (f"dbscan minpoints {plan['min_points']} "
                     f"epsilon {_number(plan['epsilon'], 'clustering.epsilon')!r}")
    metric = "rms *" if plan["fit"] else "rms nofit *"
    if "sieve" in plan:
        restore = "sievetocentroid" if plan["method"] == "dbscan" else "closestcentroid"
        sieve = f" sieve {plan['sieve']} {restore} bestrep centroid"
    else:
        sieve = " bestrep cumulative"
    return (f"cluster crdset Frames Cluster {algorithm} {metric}{sieve} out cnum.dat "
            "summary summary.dat info info.dat sil sil")


def _summary_rows(path: Path) -> list[list[float]]:
    try:
        rows = [[float(value) for value in line.split()] for line in path.read_text().splitlines()
                if line.strip() and not line.startswith("#")]
    except (OSError, ValueError) as exc:
        raise AnalysisError(f"Missing or malformed cpptraj cluster summary: {path}") from exc
    if not rows or any(len(row) < 6 for row in rows) or not np.isfinite(np.array([row[:6] for row in rows])).all():
        raise AnalysisError(f"cpptraj cluster summary has no usable rows: {path}")
    return rows


def run_clustering(plans: list[dict], out: Path, executable: str, top, replica_dirs: list[tuple[str, str, int]],
                   frames: list[dict]) -> tuple[dict, list[str]]:
    """Cluster the frames of all included replicas; label ``frames`` in place.

    ``replica_dirs`` lists (replica ID, data directory, frame count) in the order
    of ``frames``. Returns the summaries by entry ID and the files to hash.
    """
    summaries, artifacts = {}, []
    if sum(count for _, _, count in replica_dirs) != len(frames):
        raise AnalysisError("Clustering frames differ from the analyzed frames")
    for i, plan in enumerate(plans):
        directory = out / f"clustering_{i + 1:03d}"
        directory.mkdir()
        subset_topology(top, plan["mask"]).save(str(directory / "selected.parm7"), format="amber")
        inputs = []
        for j, (_, data_dir, _) in enumerate(replica_dirs):
            alias = f"source_{j + 1:03d}.nc"
            (directory / alias).symlink_to(f"../{data_dir}/cluster_{i}.nc")
            inputs.append(f"trajin {alias}")
        keep = [frame.get("nac") is True for frame in frames] if plan["frames"] == "nac" else [True] * len(frames)
        selected = np.flatnonzero(keep)
        if len(selected) < max(2, plan.get("clusters", 1)):
            raise AnalysisError(f"clustering entry {plan['id']}: {len(selected)} frames selected; "
                                "at least two, and at least the number of clusters, are required")
        if len(selected) != len(frames):
            (directory / "keep.dat").write_text(
                "#Frame Keep\n" + "".join(f"{k + 1} {int(value)}\n" for k, value in enumerate(keep)))
            run_cpptraj(executable, directory, ["parm selected.parm7", "readdata keep.dat name Keep", *inputs,
                                                "filter Keep min 0.5 max 1.5", "outtraj subset.nc netcdf"], "subset")
            inputs = ["trajin subset.nc"]
        command = cluster_command(plan)
        run_cpptraj(executable, directory, ["parm selected.parm7", *inputs, "createcrd Frames", command], "cluster")
        no_clusters = (plan["method"] == "dbscan"
                       and "No clusters found." in (directory / "cluster.log").read_text(errors="replace"))
        if no_clusters:
            labels = np.full(len(selected), -1, dtype=int)
            (directory / "cnum.dat").write_text("#Frame Cluster\n" + "".join(
                f"{index} -1\n" for index in range(1, len(selected) + 1)))
        else:
            table = _table(directory / "cnum.dat", len(selected), 2)
            if not np.array_equal(table[:, 0], np.arange(1, len(selected) + 1)):
                raise AnalysisError("cpptraj cluster frame numbering differs from the selected frames")
            labels = table[:, 1].astype(int)
        info = "" if no_clusters else (directory / "info.dat").read_text()
        quality = {}
        for key, pattern in QUALITY.items():
            match = re.search(pattern, info)
            value = float(match.group(1)) if match else float("nan")
            quality[key] = value if np.isfinite(value) else None
        silhouette = {}
        if (directory / "sil.cluster.dat").exists():
            for line in (directory / "sil.cluster.dat").read_text().splitlines():
                fields = line.split()
                if len(fields) >= 2 and not line.startswith("#"):
                    silhouette[int(fields[0])] = float(fields[1])
        clusters = []
        for row in ([] if no_clusters else _summary_rows(directory / "summary.dat")):
            number, count, representative = int(row[0]), int(row[1]), int(row[5])
            members = selected[labels == number]
            if len(members) != count or not 1 <= representative <= len(selected) \
                    or labels[representative - 1] != number:
                raise AnalysisError(f"cpptraj cluster summary and frame labels disagree: {directory}")
            frame = frames[selected[representative - 1]]
            by_replica = {replica: 0 for replica, _, _ in replica_dirs}
            for member in members:
                by_replica[frames[member]["replica"]] += 1
            clusters.append({
                "cluster": number, "frames": count, "fraction": count / len(selected),
                "average_distance_A": row[3], "std_dev_A": row[4],
                "silhouette": silhouette.get(number), "by_replica": by_replica,
                "representative": {key: frame[key] for key in ("index", "replica", "stage", "source",
                                                               "frame", "time_ps")}})
        if not clusters and not no_clusters:
            raise AnalysisError(f"clustering entry {plan['id']}: no cluster was formed")
        if len(clusters) < 2:  # the indices compare clusters with each other
            quality = dict.fromkeys(quality)
        for frame in frames:
            frame.setdefault("clusters", {})[plan["id"]] = None
        for index, label in zip(selected, labels):
            frames[index]["clusters"][plan["id"]] = int(label)
        summaries[plan["id"]] = {
            "settings": {key: plan[key] for key in SETTINGS if key in plan},
            "atoms": len(plan["atom_indices"]),
            "metric": ("best-fit RMSD of the selected atoms" if plan["fit"] else
                       "RMSD of the selected atoms after the fit to the common reference, without refitting"),
            "representative_rule": ("frame closest to the centroid of its cluster" if "sieve" in plan else
                                    "frame with the smallest summed distance to the other frames of its cluster"),
            "frames_clustered": int(len(selected)), "frames_analyzed": len(frames),
            "noise_frames": int((labels < 0).sum()), "cpptraj_command": command, "quality": quality,
            "data_dir": directory.name, "clusters": clusters}
        if no_clusters:
            summaries[plan["id"]].update(status="not_available", reason="DBSCAN classified every frame as noise")
        names = ("cnum.dat", "cluster.log") if no_clusters else ("cnum.dat", "summary.dat", "info.dat")
        artifacts += [f"{directory.name}/{name}" for name in names]
    return summaries, artifacts
