"""Joint distributions of two observables over the analyzed frames.

Each ``distributions`` entry bins the frames of all included replicas on two
observables and converts the fraction P of every occupied bin to a free energy
relative to the most populated bin, -RT ln(P / P_max).
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from .analysis import OBSERVABLE_UNITS, AnalysisError, _integer, _number
from .measures import _entries
from .nac_statistics import GAS_CONSTANT

COLUMNS = ("x_low", "x_high", "y_low", "y_high", "frames", "fraction", "free_energy_kcal_mol")


def plan_distributions(config: dict, definitions: list[dict]) -> list[dict]:
    """Validate the optional ``distributions`` entries against the observables."""
    kinds = {observable["id"]: observable["kind"] for observable in definitions}
    plans = []
    for entry in _entries(config, "distributions", ("x", "y", "bins"), ("x_range", "y_range")):
        name = entry["id"]
        if entry["x"] not in kinds or entry["y"] not in kinds or entry["x"] == entry["y"]:
            raise AnalysisError(f"distributions entry {name}: x and y must be two different observable IDs")
        bins = entry["bins"]
        if not isinstance(bins, list) or len(bins) != 2:
            raise AnalysisError(f"distributions entry {name}: bins lists the number of bins along x and y")
        for value in bins:
            _integer(value, "distributions.bins", 2)
        for key in ("x_range", "y_range"):
            limits = entry.get(key)
            if limits is not None and (not isinstance(limits, list) or len(limits) != 2 or not (
                    _number(limits[0], f"distributions.{key}") < _number(limits[1], f"distributions.{key}"))):
                raise AnalysisError(f"distributions entry {name}: {key} is [lower, upper] with lower < upper")
        plans.append({**entry, "kinds": [kinds[entry["x"]], kinds[entry["y"]]]})
    return plans


def run_distributions(plans: list[dict], frames: list[dict], temperature: float | None,
                      out: Path) -> tuple[dict, list[str]]:
    """Bin the frames of every entry; return the summaries by ID and the files to hash."""
    summaries, artifacts = {}, []
    for index, plan in enumerate(plans):
        values, limits = [], []
        for axis, kind in zip("xy", plan["kinds"]):
            series = np.array([frame["observables"][plan[axis]] for frame in frames], dtype=float)
            span = plan.get(f"{axis}_range") or ([-180.0, 180.0] if kind == "dihedral" else
                                                 [float(series.min()), float(series.max())])
            if span[0] == span[1]:
                raise AnalysisError(f"distributions entry {plan['id']}: {plan[axis]} is constant; "
                                    f"give {axis}_range")
            values.append(series)
            limits.append([float(span[0]), float(span[1])])
        counts, x_edges, y_edges = np.histogram2d(values[0], values[1], bins=plan["bins"], range=limits)
        if not counts.sum():
            raise AnalysisError(f"distributions entry {plan['id']}: no frame lies inside the ranges")
        name = f"distribution_{index + 1:03d}.csv"
        with (out / name).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(COLUMNS)
            for i in range(plan["bins"][0]):
                for j in range(plan["bins"][1]):
                    count = int(counts[i, j])
                    energy = (-GAS_CONSTANT * temperature * float(np.log(count / counts.max()))) + 0.0 if count else ""
                    writer.writerow([x_edges[i], x_edges[i + 1], y_edges[j], y_edges[j + 1], count,
                                     count / len(frames), energy])
        peak = np.unravel_index(int(counts.argmax()), counts.shape)
        summaries[plan["id"]] = {
            "x": plan["x"], "y": plan["y"], "units": [OBSERVABLE_UNITS[kind] for kind in plan["kinds"]],
            "bins": plan["bins"], "x_range": limits[0], "y_range": limits[1], "frames": len(frames),
            "frames_outside": int(len(frames) - counts.sum()), "occupied_bins": int((counts > 0).sum()),
            "most_populated_bin": {"x": [float(x_edges[peak[0]]), float(x_edges[peak[0] + 1])],
                                   "y": [float(y_edges[peak[1]]), float(y_edges[peak[1] + 1])],
                                   "frames": int(counts.max())},
            "temperature_K": temperature, "file": name}
        artifacts.append(name)
    return summaries, artifacts
