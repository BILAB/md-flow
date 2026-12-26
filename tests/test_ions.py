"""Salt: the number of ions and the water they replace."""
from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pytest


@pytest.mark.parametrize("charge, water, molar, expected", [
    (0, 10000, 0.15, (27, 27)), (-10, 10000, 0.15, (37, 27)), (7.0004, 7476, 0.15, (20, 27)), (0, 10000, 0.0, (0, 0)),
    (3, 100, 0.0, (0, 3)), (0, 369, 0.15, (1, 1)), (0, 100, 0.15, (0, 0)), (0, 10000, 1.0, (174, 174))])
def test_the_number_of_ions(charge, water, molar, expected) -> None:
    from mdflow.ions import salt_numbers
    positive, negative = salt_numbers(charge, water, molar)
    assert (positive, negative) == expected
    left = water - positive - negative
    pairs = min(positive, negative)
    assert abs(pairs - molar * left / 55.34) <= 0.51             # the concentration in the water that is left
    assert positive - negative == -round(charge)


@pytest.mark.parametrize("charge, water, molar, text", [
    (0.4, 1000, 0.15, "not an integer"), (0, 1000, -0.1, "cannot add"), (20, 10, 0.1, "cannot add")])
def test_numbers_that_make_no_sense_are_refused(charge, water, molar, text) -> None:
    from mdflow.ions import salt_numbers
    with pytest.raises(ValueError, match=text):
        salt_numbers(charge, water, molar)


def _lattice(edge: float, step: float) -> np.ndarray:
    axis = np.arange(0, edge - 0.1, step)
    return np.array(list(itertools.product(axis, repeat=3))) - 7.0           # the box need not start at 0


def test_ions_keep_their_distance_across_the_faces() -> None:
    from mdflow.ions import choose_waters
    box = [31.0] * 3
    water = _lattice(31.0, 3.1)
    solute = np.array([[-7.0, -7.0, -7.0], [-6.0, -7.0, -7.0]])              # in the corner of the box
    chosen = choose_waters(water, solute, box, 20)
    assert len(set(chosen.tolist())) == 20
    everything = np.vstack([water[chosen], solute[:1]])
    d = everything[:, None] - everything[None]
    d -= 31.0 * np.round(d / 31.0)
    d = np.linalg.norm(d, axis=2)[np.triu_indices(21, 1)]
    assert d.min() >= 6.0
    assert np.array_equal(chosen, choose_waters(water, solute, box, 20))     # the same system twice
    assert not np.array_equal(chosen, choose_waters(water, solute, box, 20, seed=2))


def test_a_crowded_box_lowers_the_distance_and_then_stops() -> None:
    from mdflow.ions import choose_waters
    water, box = _lattice(15.5, 3.1), [15.5] * 3
    chosen = choose_waters(water, np.empty((0, 3)), box, 12)
    d = water[chosen][:, None] - water[chosen][None]
    d -= 15.5 * np.round(d / 15.5)
    assert 3.5 <= np.linalg.norm(d, axis=2)[np.triu_indices(12, 1)].min() < 6.0
    with pytest.raises(RuntimeError, match="no room for 90 ions"):
        choose_waters(water, np.empty((0, 3)), box, 90)


def test_the_file_for_leap(tmp_path: Path) -> None:
    from test_input_variety import WATER, _parm

    from mdflow.analysis import load_topology
    from mdflow.ions import name_as_leap, write_with_salt
    top = load_topology(_parm(tmp_path / "s.parm7", [("ALA", [("N", 7), ("CA", 6), ("HB1", 1)]), ("NA", [("NA", 11)])]
                              + [("WAT", WATER)] * 6))
    rng = np.random.default_rng(1)
    xyz = np.zeros((len(top.atoms), 3))
    for k, r in enumerate(top.residues):
        for a in r.atoms:
            xyz[a.idx] = [7.0 * k, 0, 0] + rng.uniform(0, 1, 3)
    top.coordinates = xyz
    top.box = [60.0, 30.0, 30.0, 90.0, 90.0, 90.0]
    name_as_leap(top)
    write_with_salt(top, (1, 2), [("Na+", "Na+"), ("Cl-", "Cl-")], tmp_path / "ionized.pdb")
    rows = [(ln[12:16], ln[17:20], int(ln[22:26]), tuple(float(ln[k:k + 8]) for k in (30, 38, 46)))
            for ln in (tmp_path / "ionized.pdb").read_text().splitlines() if ln.startswith("ATOM")]
    names = [r[1] for r in rows]
    assert names == ["ALA"] * 3 + ["Na+"] + ["WAT"] * 9 + ["Na+", "Cl-", "Cl-"]
    assert [r[0] for r in rows[:4]] == [" N  ", " CA ", " HB1", "Na+ "]
    assert [r[2] for r in rows] == [1] * 3 + [2] + [3] * 3 + [4] * 3 + [5] * 3 + [6, 7, 8]
    oxygen = {tuple(np.round(xyz[r.atoms[0].idx], 3)) for r in top.residues if r.name == "WAT"}
    assert all(r[3] in oxygen for r in rows[-3:]) and len({r[3] for r in rows}) == len(rows)
