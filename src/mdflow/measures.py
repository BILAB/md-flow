"""Optional measurements added to the cpptraj pass of ``mdflow analyze``.

Every section is optional, and every cutoff and selection is explicit. For each
section this module checks the configuration, emits the cpptraj commands and
reads the output files back. Framewise values are returned as series so that
the caller summarises them in the same way as RMSD and geometry.
"""
from __future__ import annotations

from pathlib import Path
import re

import numpy as np

from .analysis import AnalysisError, _number, _table, atom_indices

SECTIONS = ("hbonds", "water_sites", "radius_of_gyration", "sasa", "contacts",
            "secondary_structure", "correlation")
_ID = re.compile(r"[A-Za-z][A-Za-z0-9_]*")


def _entries(config: dict, key: str, required: tuple[str, ...], optional: tuple[str, ...] = ()) -> list[dict]:
    entries = config.get(key, [])
    if not isinstance(entries, list):
        raise AnalysisError(f"{key} must be a list")
    seen = set()
    for entry in entries:
        if not isinstance(entry, dict):
            raise AnalysisError(f"Each {key} entry must be a mapping")
        name = entry.get("id")
        if not isinstance(name, str) or not _ID.fullmatch(name) or name in seen:
            raise AnalysisError(f"{key} IDs must be unique simple names")
        seen.add(name)
        missing = [item for item in required if item not in entry]
        unknown = sorted(set(entry) - {"id", *required, *optional})
        if missing or unknown:
            raise AnalysisError(f"{key} entry {name}: missing {missing}, unknown {unknown}")
    return entries


def _positive(value, name: str) -> float:
    value = _number(value, name)
    if value <= 0:
        raise AnalysisError(f"{name} must be positive")
    return value


def plan_measures(config: dict, top) -> dict:
    """Validate the optional sections against the topology; return them normalised."""
    plan = {key: [] for key in SECTIONS[:5]}
    for entry in _entries(config, "hbonds", ("donor_mask", "acceptor_mask", "distance", "angle"),
                          ("bridging_water_mask",)):
        donors = atom_indices(top, entry["donor_mask"])
        acceptors = atom_indices(top, entry["acceptor_mask"])
        _positive(entry["distance"], "hbonds.distance")
        angle = _number(entry["angle"], "hbonds.angle")
        if not 0 <= angle < 180:
            raise AnalysisError("hbonds.angle must be from 0 to below 180 degrees")
        item = {**entry, "donor_residues": sorted({top.atoms[i].residue.idx + 1 for i in donors}),
                "acceptor_residues": sorted({top.atoms[i].residue.idx + 1 for i in acceptors})}
        if entry.get("bridging_water_mask") is not None:
            water = set(atom_indices(top, entry["bridging_water_mask"]))
            if water & (set(donors) | set(acceptors)):
                raise AnalysisError(f"hbonds entry {entry['id']}: bridging water overlaps the donor/acceptor masks")
            atom_indices(top, f"({entry['bridging_water_mask']})&@/O")
        plan["hbonds"].append(item)
    for entry in _entries(config, "water_sites", ("site_mask", "water_mask", "first_shell", "second_shell")):
        site, water = atom_indices(top, entry["site_mask"]), atom_indices(top, entry["water_mask"])
        if set(site) & set(water):
            raise AnalysisError(f"water_sites entry {entry['id']}: site and water masks overlap")
        if _positive(entry["first_shell"], "water_sites.first_shell") >= _positive(
                entry["second_shell"], "water_sites.second_shell"):
            raise AnalysisError("water_sites.second_shell must exceed first_shell")
        plan["water_sites"].append(dict(entry))
    for entry in _entries(config, "radius_of_gyration", ("mask",)):
        atom_indices(top, entry["mask"])
        plan["radius_of_gyration"].append(dict(entry))
    for entry in _entries(config, "sasa", ("mask",), ("solute_mask",)):
        selected = set(atom_indices(top, entry["mask"]))
        if entry.get("solute_mask") is not None and not selected <= set(atom_indices(top, entry["solute_mask"])):
            raise AnalysisError(f"sasa entry {entry['id']}: mask must lie inside solute_mask")
        plan["sasa"].append(dict(entry))
    for entry in _entries(config, "contacts", ("mask_a", "mask_b", "cutoff")):
        if set(atom_indices(top, entry["mask_a"])) & set(atom_indices(top, entry["mask_b"])):
            raise AnalysisError(f"contacts entry {entry['id']}: the two masks overlap")
        _positive(entry["cutoff"], "contacts.cutoff")
        plan["contacts"].append(dict(entry))
    for key in ("secondary_structure", "correlation"):
        section = config.get(key)
        if section is not None:
            if not isinstance(section, dict) or set(section) != {"mask"}:
                raise AnalysisError(f"{key} must be a mapping with exactly one key: mask")
            indices = atom_indices(top, section["mask"])
            section = {"mask": section["mask"], "atom_indices": [i + 1 for i in indices],
                       "residues": sorted({top.atoms[i].residue.idx + 1 for i in indices})}
            if key == "correlation" and len(indices) < 2:
                raise AnalysisError("correlation.mask must select at least two atoms")
        plan[key] = section
    return plan


def measure_commands(plan: dict, *, periodic: bool = False) -> list[str]:
    """cpptraj actions on the imaged frames, before the fit to the reference."""
    commands = []
    for i, entry in enumerate(plan["hbonds"]):
        command = (f"hbond Hb{i} donormask {entry['donor_mask']} acceptormask {entry['acceptor_mask']} "
                   f"dist {entry['distance']!r} angle {entry['angle']!r} avgout hbond_{i}.dat")
        if periodic:
            command += " image"
        if entry.get("bridging_water_mask") is not None:
            water = f"({entry['bridging_water_mask']})&@/O"
            command += (f" solventdonor {water} solventacceptor {water} solvout hbond_{i}_solvent.dat"
                        f" bridgeout hbond_{i}_bridge.dat")
        commands.append(command)
    for i, entry in enumerate(plan["water_sites"]):
        commands.append(f"watershell {entry['site_mask']} out water_{i}.dat lower {entry['first_shell']!r} "
                        f"upper {entry['second_shell']!r} {entry['water_mask']}")
    for i, entry in enumerate(plan["radius_of_gyration"]):
        commands.append(f"radgyr Rg{i} {entry['mask']} out rg_{i}.dat mass nomax prec 24.16")
    for i, entry in enumerate(plan["sasa"]):
        solute = f" solutemask {entry['solute_mask']}" if entry.get("solute_mask") is not None else ""
        commands.append(f"surf Sasa{i} {entry['mask']} out sasa_{i}.dat{solute} prec 24.16")
    for i, entry in enumerate(plan["contacts"]):
        commands.append(f"nativecontacts {entry['mask_a']} {entry['mask_b']} distance {entry['cutoff']!r} "
                        f"reference includesolvent name Nc{i} out contacts_{i}.dat")
    if plan["secondary_structure"] is not None:
        commands.append(f"secstruct Ss {plan['secondary_structure']['mask']} out ss.dat "
                        "sumout ss_sum.dat totalout ss_total.dat")
    return commands


def fitted_commands(plan: dict) -> list[str]:
    """cpptraj actions that need the coordinates fitted to the reference."""
    if plan["correlation"] is None:
        return []
    return [f"matrix correl name Corr {plan['correlation']['mask']} out correlation.dat"]


def _labelled(path: Path, rows: int) -> tuple[list[str], np.ndarray]:
    """A cpptraj table with a ``#`` header line; returns the column labels and the values."""
    try:
        header = path.read_text(encoding="utf-8").splitlines()[0]
    except (OSError, IndexError) as exc:
        raise AnalysisError(f"Missing or empty cpptraj output: {path}") from exc
    labels = header.lstrip("#").split()
    return labels, _table(path, rows, len(labels))


def _hbond_rows(path: Path, frames: int) -> list[dict]:
    """Rows of ``hbond avgout``: acceptor, donor hydrogen, donor, frames, fraction, distance, angle."""
    if not path.is_file():
        raise AnalysisError(f"Missing cpptraj hydrogen-bond output: {path}")
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        cells = line.split()
        try:
            count, distance, angle = int(cells[3]), float(cells[5]), float(cells[6])
        except (IndexError, ValueError) as exc:
            raise AnalysisError(f"Malformed hydrogen-bond row in {path}: {line!r}") from exc
        if len(cells) != 7 or not 0 < count <= frames:
            raise AnalysisError(f"Hydrogen-bond frame count outside the analyzed frames: {line!r}")
        rows.append({"acceptor": cells[0], "donor_hydrogen": cells[1], "donor": cells[2],
                     "frames": count, "fraction": count / frames,
                     "mean_distance_A": distance, "mean_angle_deg": angle})
    return sorted(rows, key=lambda row: (-row["frames"], row["acceptor"], row["donor"], row["donor_hydrogen"]))


def _bridge_rows(path: Path, frames: int, entry: dict) -> list[dict]:
    """Rows of ``hbond bridgeout`` that join a donor-mask residue to an acceptor-mask residue."""
    if not path.is_file():
        raise AnalysisError(f"Missing cpptraj water-bridge output: {path}")
    donors, acceptors = set(entry["donor_residues"]), set(entry["acceptor_residues"])
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("Bridge Res"):
            continue
        match = re.fullmatch(r"Bridge Res\s+(.*?)\s*,\s*(\d+)\s+frames\.\s*", line)
        residues = re.findall(r"(\d+):(\S+)", match.group(1)) if match else []
        if not match or len(residues) < 2:
            raise AnalysisError(f"Malformed water-bridge row in {path}: {line!r}")
        numbers = [int(number) for number, _ in residues]
        count = int(match.group(2))
        if not 0 < count <= frames:
            raise AnalysisError(f"Water-bridge frame count outside the analyzed frames: {line!r}")
        linked = any(a in donors and b in acceptors for a in numbers for b in numbers if a != b)
        if linked:
            rows.append({"residues": [f"{name}_{number}" for number, name in residues],
                         "frames": count, "fraction": count / frames})
    return sorted(rows, key=lambda row: (-row["frames"], row["residues"]))


def collect_measures(plan: dict, directory: Path, frames: int) -> tuple[dict, dict]:
    """Read the files of one replica.

    Returns the summaries that are not framewise (hydrogen bonds, secondary structure
    by residue, the correlation matrix) and the framewise series, keyed
    ``section.id[.part]``, each with its values and unit.
    """
    summary, series = {}, {}
    frame_numbers = np.arange(1, frames + 1)

    def column(path: Path, columns: int) -> np.ndarray:
        values = _table(path, frames, columns)
        if not np.array_equal(values[:, 0], frame_numbers):
            raise AnalysisError(f"cpptraj frame numbering differs from the requested windows: {path}")
        return values[:, 1:]

    for i, entry in enumerate(plan["hbonds"]):
        item = {"donor_mask": entry["donor_mask"], "acceptor_mask": entry["acceptor_mask"],
                "distance_A": entry["distance"], "angle_deg": entry["angle"], "frames": frames,
                "pairs": _hbond_rows(directory / f"hbond_{i}.dat", frames)}
        if entry.get("bridging_water_mask") is not None:
            item["bridging_water_mask"] = entry["bridging_water_mask"]
            item["water_bridges"] = _bridge_rows(directory / f"hbond_{i}_bridge.dat", frames, entry)
        summary.setdefault("hbonds", {})[entry["id"]] = item
    for i, entry in enumerate(plan["water_sites"]):
        # cpptraj counts every water inside the outer cutoff in its second column.
        values = column(directory / f"water_{i}.dat", 3)
        if np.any(values[:, 1] < values[:, 0]):
            raise AnalysisError("cpptraj watershell: fewer waters inside the outer cutoff than the inner one")
        series[f"water_sites.{entry['id']}.first_shell"] = {"values": values[:, 0], "unit": "waters"}
        series[f"water_sites.{entry['id']}.second_shell"] = {"values": values[:, 1] - values[:, 0],
                                                             "unit": "waters"}
    for i, entry in enumerate(plan["radius_of_gyration"]):
        series[f"radius_of_gyration.{entry['id']}"] = {
            "values": column(directory / f"rg_{i}.dat", 2)[:, 0], "unit": "Å"}
    if plan["sasa"]:
        log = (directory / "analysis.log").read_text(encoding="utf-8", errors="replace")
        fallback = re.findall(r"Warning: (?:Using carbon SA parms for unknown atom \d+ type (\S+)"
                              r"|Unusual number of bonds for atom \d+ \(\d+\), type (\S+?)\.)", log)
        summary["sasa"] = {"method": "LCPO (cpptraj surf)",
                           "default_parameters_used_for_atom_types": sorted({a or b for a, b in fallback})}
    for i, entry in enumerate(plan["sasa"]):
        series[f"sasa.{entry['id']}"] = {"values": column(directory / f"sasa_{i}.dat", 2)[:, 0], "unit": "Å²"}
    for i, entry in enumerate(plan["contacts"]):
        values = column(directory / f"contacts_{i}.dat", 3)
        series[f"contacts.{entry['id']}.native"] = {"values": values[:, 0], "unit": "atom pairs"}
        series[f"contacts.{entry['id']}.total"] = {"values": values.sum(axis=1), "unit": "atom pairs"}
    section = plan["secondary_structure"]
    if section is not None:
        labels, totals = _labelled(directory / "ss_total.dat", frames)
        if not np.array_equal(totals[:, 0], frame_numbers):
            raise AnalysisError("cpptraj secondary-structure frame numbering differs from the windows")
        classes = [re.sub(r"^.*\[(.+)\]$", r"\1", label) for label in labels[1:]]
        for j, name in enumerate(classes):
            series[f"secondary_structure.{name}"] = {"values": totals[:, j + 1], "unit": "fraction of residues"}
        labels, table = _labelled(directory / "ss_sum.dat", len(section["residues"]))
        if labels[1:] != classes or not np.array_equal(table[:, 0], section["residues"]):
            raise AnalysisError("Secondary-structure residues or classes differ from the selection")
        summary["secondary_structure"] = {
            "mask": section["mask"], "classes": classes,
            "residues": [{"residue": int(row[0]), **{name: float(value) for name, value in zip(classes, row[1:])}}
                         for row in table]}
    section = plan["correlation"]
    if section is not None:
        size = len(section["atom_indices"])
        try:
            matrix = np.loadtxt(directory / "correlation.dat", ndmin=2)
        except (OSError, ValueError) as exc:
            raise AnalysisError("Missing or malformed cpptraj correlation matrix") from exc
        if matrix.shape == (size, size) and not np.isfinite(matrix).all():
            raise AnalysisError("The correlation matrix has nonfinite values; a selected atom does not move "
                                "after fitting")
        if (matrix.shape != (size, size) or not np.allclose(matrix, matrix.T, atol=2e-3)
                or not np.allclose(np.diag(matrix), 1, atol=2e-3)):
            raise AnalysisError("The correlation matrix is not a symmetric matrix of the selected atoms")
        off_diagonal = matrix[~np.eye(size, dtype=bool)]
        summary["correlation"] = {"mask": section["mask"], "file": f"{directory.name}/correlation.dat",
                                  "shape": [size, size],
                                  "min_off_diagonal": float(off_diagonal.min()),
                                  "max_off_diagonal": float(off_diagonal.max())}
    return summary, series
