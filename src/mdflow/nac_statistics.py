"""NAC populations beyond the fraction per replica.

``nac_variants`` applies further named definitions to the same frames as
``nac``. ``nac_statistics`` pools the frames of the included replicas, puts a
block-bootstrap interval on each NAC fraction p, converts it to the free energy
of forming the NAC, -RT ln p, and lists the visits: runs of consecutive NAC frames.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path
import re

import numpy as np

from .analysis import AnalysisError, _integer, _number, evaluate_nac_channels

GAS_CONSTANT = 1.987204259e-3  # kcal/(mol K)
STATISTICS_KEYS = {"block_frames", "resamples", "seed", "confidence"}
VISIT_COLUMNS = ("definition", "replica", "start_time_ps", "end_time_ps", "frames", "dwell_ps", "censored")


def plan_temperature(config: dict) -> float | None:
    """The temperature of the free energies; required by the sections that report one."""
    needed = [key for key in ("nac_statistics", "distributions") if config.get(key)]
    if "temperature_K" not in config:
        if needed:
            raise AnalysisError(f"{' and '.join(needed)} report free energies; set temperature_K")
        return None
    temperature = _number(config["temperature_K"], "temperature_K")
    if temperature <= 0:
        raise AnalysisError("temperature_K must be positive")
    return temperature


def plan_variants(config: dict, observables: set[str], nac: dict | None) -> list[dict]:
    """Validate the optional ``nac_variants``: named definitions in the forms ``nac`` accepts."""
    variants = config.get("nac_variants", [])
    if not isinstance(variants, list):
        raise AnalysisError("nac_variants must be a list")
    if variants and nac is None:
        raise AnalysisError("nac_variants are evaluated next to nac; define nac")
    seen = {"nac"}
    channels = {channel.get("id") for channel in (nac or {}).get("any_of", []) if isinstance(channel, dict)}
    for variant in variants:
        if not isinstance(variant, dict) or set(variant) - {"id", "source", "criteria", "any_of"}:
            raise AnalysisError("Each nac_variants entry takes id, source and criteria or any_of")
        name = variant.get("id")
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name in seen:
            raise AnalysisError("nac_variants IDs must be unique simple names other than nac")
        if f"variant_{name}" in channels:
            raise AnalysisError(f"nac_variants ID {name} and the nac channel variant_{name} would share the "
                                f"frames.csv column nac_variant_{name}; rename one of them")
        seen.add(name)
        evaluate_nac_channels({key: np.zeros(0) for key in observables}, variant)
    return variants


def variant_hits(observations: dict[str, np.ndarray], variant: dict) -> np.ndarray:
    """Framewise hits of one variant; alternative channels are ORed as in ``nac``."""
    return np.logical_or.reduce(list(evaluate_nac_channels(observations, variant).values()))


def plan_statistics(config: dict, nac: dict | None) -> dict | None:
    """Validate the optional ``nac_statistics`` mapping; every number is explicit."""
    settings = config.get("nac_statistics")
    if settings is None:
        return None
    if not isinstance(settings, dict) or set(settings) != STATISTICS_KEYS:
        raise AnalysisError(f"nac_statistics takes exactly {sorted(STATISTICS_KEYS)}")
    if nac is None or nac.get("occurrence") is not True:
        raise AnalysisError("nac_statistics describes the NAC population of unrestrained production; "
                            "it requires nac with occurrence: true")
    _integer(settings["block_frames"], "nac_statistics.block_frames")
    _integer(settings["resamples"], "nac_statistics.resamples")
    _integer(settings["seed"], "nac_statistics.seed", 0)
    confidence = _number(settings["confidence"], "nac_statistics.confidence")
    if not 0 < confidence < 1:
        raise AnalysisError("nac_statistics.confidence must lie between 0 and 1")
    return dict(settings)


def block_bootstrap(series: list[np.ndarray], block: int, resamples: int, seed: int,
                    confidence: float) -> dict:
    """Percentile interval of the pooled fraction from resampled time blocks.

    Each series is cut into consecutive blocks of ``block`` frames (a shorter
    last block is kept). The blocks of all series are drawn with replacement,
    as many as there are, and the fraction is the hits over the frames drawn.
    """
    hits, sizes = [], []
    for values in series:
        for start in range(0, len(values), block):
            part = values[start:start + block]
            hits.append(float(part.sum()))
            sizes.append(float(len(part)))
    if len(hits) < 2:
        raise AnalysisError("nac_statistics needs at least two blocks; reduce block_frames")
    hits, sizes = np.array(hits), np.array(sizes)
    rng = np.random.default_rng(seed)
    fractions = np.empty(resamples)
    for start in range(0, resamples, 1000):
        index = rng.integers(0, len(hits), size=(min(1000, resamples - start), len(hits)))
        fractions[start:start + len(index)] = hits[index].sum(axis=1) / sizes[index].sum(axis=1)
    tail = (1.0 - confidence) / 2.0
    low, high = np.quantile(fractions, [tail, 1.0 - tail])
    return {"blocks": len(hits), "interval": [float(low), float(high)]}


def free_energy(fraction: float, temperature: float) -> float | None:
    """-RT ln p in kcal/mol; None when p is zero."""
    return -GAS_CONSTANT * temperature * math.log(fraction) if fraction > 0 else None


def visits(hits: np.ndarray, times: np.ndarray, segments: list[slice] | None = None) -> tuple[dict, list[dict]]:
    """Summarize runs of consecutive NAC frames within each segment.

    A run of n frames lasts n times the frame spacing. A run that touches the
    first or last frame is censored: its full length is not known.
    """
    if segments is None:
        steps = np.diff(times)
        if not len(steps) or not np.allclose(steps, steps[0], rtol=1e-6, atol=1e-9):
            return {"status": "not_estimated", "reason": "Fewer than two frames or uneven frame spacing"}, []
        segments = [slice(0, len(times))]
    rows, frame_steps = [], []
    entries = exits = 0
    for segment in segments:
        part, local_times = hits[segment], times[segment]
        step = float(local_times[1] - local_times[0]) if len(part) > 1 else None
        if step is not None:
            frame_steps.append(step)
        padded = np.concatenate([[False], np.asarray(part, dtype=bool), [False]])
        change = np.flatnonzero(padded[1:] != padded[:-1])
        for start, end in zip(change[::2], change[1::2]):
            entries += int(start > 0)
            exits += int(end < len(part))
            rows.append({"start_time_ps": float(local_times[start]), "end_time_ps": float(local_times[end - 1]),
                         "frames": int(end - start), "dwell_ps": float((end - start) * step) if step else None,
                         "censored": bool(start == 0 or end == len(part))})
    dwell = [row["dwell_ps"] for row in rows if row["dwell_ps"] is not None]
    summary = {"status": "estimated" if frame_steps else "not_estimated",
               "frame_step_ps": frame_steps[0] if frame_steps and np.allclose(frame_steps, frame_steps[0]) else None,
               "visits": len(rows), "entries": entries, "exits": exits,
               "censored_visits": sum(row["censored"] for row in rows),
               "mean_dwell_ps": float(np.mean(dwell)) if dwell else None,
               "median_dwell_ps": float(np.median(dwell)) if dwell else None,
               "max_dwell_ps": max(dwell, default=None)}
    if not frame_steps:
        summary["reason"] = "No contiguous segment contains two frames"
    return summary, rows


def nac_statistics(settings: dict, temperature: float, hits: dict[str, dict[str, np.ndarray]],
                   times: dict[str, np.ndarray], segments: dict[str, list[slice]],
                   inefficiency: dict[str, dict[str, float | None]],
                   out: Path) -> dict:
    """Interval, formation free energy and visits of every NAC definition.

    ``hits`` maps a definition (``nac`` or a variant ID) to the framewise hits of
    each included replica; ``inefficiency`` holds the statistical inefficiency of
    those series in frames. Writes ``nac_visits.csv`` into ``out``.
    """
    definitions, rows = {}, []
    for name, by_replica in hits.items():
        count = int(sum(values.sum() for values in by_replica.values()))
        frames = int(sum(len(values) for values in by_replica.values()))
        fraction = count / frames
        series = [values[segment].astype(float) for replica, values in by_replica.items()
                  for segment in segments[replica]]
        block = settings["block_frames"]
        if len(series) == 1 and len(series[0]) <= block:
            interval = {"blocks": 1, "interval": None, "interval_reason": "At least two blocks are required"}
        else:
            interval = block_bootstrap(series, block, settings["resamples"], settings["seed"], settings["confidence"])
        entry = {"count": count, "frames": frames, "fraction": fraction, **interval,
                 "free_energy_kcal_mol": free_energy(fraction, temperature),
                 "statistical_inefficiency_frames": inefficiency[name], "visits": {}}
        entry["free_energy_interval_kcal_mol"] = (
            [free_energy(value, temperature) for value in reversed(entry["interval"])]
            if count and entry["interval"] is not None else None)
        if not count:
            entry["free_energy_limit_kcal_mol"] = free_energy(1.0 / frames, temperature)
        for replica, values in by_replica.items():
            entry["visits"][replica], runs = visits(values, times[replica], segments[replica])
            rows += [{"definition": name, "replica": replica, **run} for run in runs]
        definitions[name] = entry
    with (out / "nac_visits.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=VISIT_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    return {"settings": settings, "temperature_K": temperature, "visits_file": "nac_visits.csv",
            "definitions": definitions}
