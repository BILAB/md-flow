"""Salt for the solvated box: how many ions, and which water molecules they replace."""
from __future__ import annotations

from pathlib import Path
from typing import List, Sequence, Tuple

import numpy as np

from .defaults import ION_SEPARATION_A, WATER_MOLARITY


def salt_numbers(charge: float, n_water: int, concentration: float) -> Tuple[int, int]:
    """(positive, negative) ions to add: the counter-ions of the net charge, and as many pairs as
    give `concentration` (mol/L) relative to the water that is left. Each ion replaces one water.

    The water is counted, not the volume, because the box is not yet at its final density."""
    counter = int(round(charge))
    if abs(charge - counter) > 0.01:
        raise ValueError(f"the net charge of the system is {charge:.4f}, not an integer: check the charges of the "
                         "custom residues")
    water = n_water - abs(counter)
    if concentration < 0 or water <= 0:
        raise ValueError(f"cannot add {concentration} M salt to {n_water} water molecules and a charge of {counter}")
    pairs = int(water * concentration / (WATER_MOLARITY + 2 * concentration) + 0.5)
    return pairs + max(0, -counter), pairs + max(0, counter)


def choose_waters(oxygen: np.ndarray, others: np.ndarray, box: Sequence[float], number: int, seed: int = 1) -> np.ndarray:
    """Indices of `number` random water molecules at least ION_SEPARATION_A from every other
    molecule and from each other, across the faces of the rectangular box."""
    from scipy.spatial import cKDTree
    box = np.asarray(box, dtype=float)
    lowest = np.vstack([oxygen, others]).min(axis=0) if len(others) else oxygen.min(axis=0)

    def wrapped(x):
        return np.minimum(np.mod(x - lowest, box), np.nextafter(box, 0))
    oxygen = wrapped(oxygen)
    gap = cKDTree(wrapped(others), boxsize=box).query(oxygen)[0] if len(others) else np.full(len(oxygen), np.inf)
    order = np.random.default_rng(seed).permutation(len(oxygen))
    # a small or crowded box may have no room for the full distance
    for least in (ION_SEPARATION_A, 5.0, 4.0, 3.5):
        chosen: List[int] = []
        for i in order[gap[order] >= least]:
            if len(chosen) == number:
                break
            d = oxygen[chosen] - oxygen[i]
            d -= box * np.round(d / box)
            if not chosen or (d ** 2).sum(axis=1).min() >= least ** 2:
                chosen.append(int(i))
        if len(chosen) == number:
            return np.array(chosen, dtype=int)
    raise RuntimeError(f"the box has no room for {number} ions 3.5 A apart: raise solvent.buffer_A or lower "
                       "solvent.ion_concentration")


def name_as_leap(top) -> None:
    """Na and Cl ions of the input get the names of the added salt, so that they are counted with it."""
    for r in top.residues:
        name = {"NA": "Na+", "CL": "Cl-"}.get(r.name.upper())
        if name and len(r.atoms) == 1:
            r.name = r.atoms[0].name = name


def write_with_salt(top, numbers: Tuple[int, int], names: Sequence[Tuple[str, str]], out: Path, seed: int = 1) -> None:
    """The system as a PDB file for LEaP: the molecules of `top`, then the positive and the negative
    ions at the places of the water they replace. `names`: (residue, atom) of the two ions."""
    from .render import atomic_write_text
    xyz = np.asarray(top.coordinates, dtype=float).reshape(-1, 3)
    water = [r for r in top.residues if r.name == "WAT"]
    atoms_of_water = {a.idx for r in water for a in r.atoms}
    others = np.array([xyz[a.idx] for a in top.atoms if a.idx not in atoms_of_water]).reshape(-1, 3)
    oxygen = xyz[[r.atoms[0].idx for r in water]]
    chosen = choose_waters(oxygen, others, top.box[:3], sum(numbers), seed)
    replaced = {water[i].idx for i in chosen}
    lines: List[str] = []

    def add(residue: str, number: int, atom: str, element: str, x) -> None:
        name = f"{atom:<4s}" if len(atom) >= 4 or (len(element) == 2 and atom[:2].upper() == element.upper()) else f" {atom:<3s}"
        lines.append(f"ATOM  {(len(lines) + 1) % 100000:5d} {name} {residue:>3s}  {number % 10000:4d}    "
                     f"{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}  1.00  0.00")
    n = 0
    for r in top.residues:
        if r.idx not in replaced:
            n += 1
            for a in r.atoms:
                add(r.name, n, a.name, a.element_name if a.atomic_number > 0 else "", xyz[a.idx])
    kinds = [names[0]] * numbers[0] + [names[1]] * numbers[1]
    for i, (residue, atom) in zip(chosen, kinds):
        n += 1
        lines.append(f"ATOM  {(len(lines) + 1) % 100000:5d} {atom:^4s} {residue:>3s}  {n % 10000:4d}    "
                     "{:8.3f}{:8.3f}{:8.3f}  1.00  0.00".format(*oxygen[i]))
    atomic_write_text(out, "\n".join(lines) + "\nEND\n")
