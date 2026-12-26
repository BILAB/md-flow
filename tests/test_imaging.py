"""Molecules in different periodic images: restraints, the gate and boxes of every shape."""
from __future__ import annotations

import itertools
import math
from pathlib import Path

import numpy as np
import pytest

BOXES = {
    "cube": [40.0, 40.0, 40.0, 90.0, 90.0, 90.0],
    "octahedron": [40.0, 40.0, 40.0, 109.4712190, 109.4712190, 109.4712190],
    "exact octahedron": [40.0] * 3 + [math.degrees(math.acos(-1 / 3))] * 3,
    "dodecahedron": [40.0, 40.0, 40.0, 60.0, 60.0, 90.0],
    "other dodecahedron": [40.0, 40.0, 40.0, 60.0, 90.0, 60.0],
    "hexagonal": [40.0, 40.0, 55.0, 90.0, 90.0, 120.0],
    "skewed": [38.0, 41.0, 47.0, 70.0, 101.0, 118.0],
}


@pytest.mark.parametrize("name", BOXES)
def test_the_reduced_cell_is_the_same_lattice_and_openmm_takes_it(name) -> None:
    mm = pytest.importorskip("openmm")
    from parmed.geometry import box_lengths_and_angles_to_vectors

    from mdflow.imaging import box_vectors
    box = BOXES[name]
    cell = box_vectors(box)
    a, b, c, alpha, beta, gamma = box
    ca, cb, cg = (math.cos(math.radians(x)) for x in (alpha, beta, gamma))
    volume = a * b * c * math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg)
    assert np.linalg.det(cell) == pytest.approx(volume, rel=1e-6)
    # every vector of the given cell is a whole combination of the reduced ones
    given = np.array(box_lengths_and_angles_to_vectors(*box).value_in_unit(__import__("parmed").unit.angstrom))
    steps = given @ np.linalg.inv(cell)
    assert np.allclose(steps, np.round(steps), atol=1e-5)
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(*(cell * 0.1).tolist())      # refuses a cell that is not reduced


@pytest.mark.parametrize("name", BOXES)
def test_molecules_are_put_side_by_side(name) -> None:
    from mdflow.imaging import box_vectors, complex_edges, joined
    cell = box_vectors(BOXES[name])
    rng = np.random.default_rng(3)
    # three chains of ten atoms in contact, and a water far away
    chain = np.cumsum(rng.normal(0, 0.8, (10, 3)), axis=0)
    true = np.vstack([chain, chain + [6.0, 0, 0], chain + [0, 7.0, 2.0], [[15.0, 15.0, 15.0]]])
    bonds = [(10 * m + i, 10 * m + i + 1) for m in range(3) for i in range(9)]
    moved = true + rng.integers(-2, 3, (31, 3)) @ cell
    edges = complex_edges(moved, cell, bonds, range(30))
    assert len(edges) == len(bonds) + 2
    out = joined(moved, cell, edges)

    def distances(x):
        return np.linalg.norm(x[:30, None] - x[None, :30], axis=2)
    assert np.allclose(distances(out), distances(true), atol=1e-6)
    assert np.array_equal(out[30], moved[30])
    steps = (out - moved) @ np.linalg.inv(cell)
    assert np.allclose(steps, np.round(steps), atol=1e-6)            # only whole lattice vectors


def _two_chains(tmp_path: Path):
    """Two bonded pairs in contact; in the file, the second lies on the other side of the box."""
    import parmed as pmd
    from parmed.amber import AmberParm
    from parmed.topologyobjects import AtomType, BondType
    top = pmd.Structure()
    kind = AtomType("C", 1, 12.01, 6)
    kind.set_lj_params(0.1, 1.9)
    bond = BondType(300.0, 1.5)
    top.bond_types.append(bond)
    bond.list = top.bond_types
    for n in range(4):
        atom = pmd.Atom(name=f"C{n % 2 + 1}", type="C", atomic_number=6, mass=12.01, charge=0.0)
        atom.atom_type = kind
        top.add_atom(atom, "ALA", n // 2 + 1, chain="AB"[n // 2])
    for i in (0, 2):
        top.bonds.append(pmd.Bond(top.atoms[i], top.atoms[i + 1], bond))
    true = np.array([[1.0, 20, 20], [1.0, 21.5, 20], [-3.0, 20, 20], [-3.0, 21.5, 20]])
    top.box = [40.0] * 3 + [90.0] * 3
    top.coordinates = true
    AmberParm.from_structure(top).save(str(tmp_path / "s.parm7"), overwrite=True)
    split = true.copy()
    split[2:, 0] += 40.0
    return tmp_path / "s.parm7", true, split


def test_a_restraint_across_the_box_face_keeps_the_chains_together(tmp_path: Path) -> None:
    """The energy of the unchanged complex stays zero when the box shrinks. With the coordinates of the
    file as the reference, the second chain was pulled away by the change of the box length."""
    mm = pytest.importorskip("openmm")
    from openmm import unit

    from mdflow.amber_input import parse_mdin
    from mdflow.imaging import box_vectors, complex_edges, joined
    from mdflow.openmm_engine import KCAL, add_positional_restraints
    parm, true, split = _two_chains(tmp_path)
    from parmed import load_file
    structure = load_file(str(parm))
    mdin = parse_mdin("t\n &cntrl\n ntr=1, restraintmask=':1-2', restraint_wt=10.0,\n /\n")
    cell = box_vectors([40.0] * 3 + [90.0] * 3)
    bonds = [(b.atom1.idx, b.atom2.idx) for b in structure.bonds]
    reference = joined(split, cell, complex_edges(split, cell, bonds, range(4)))

    def energy(ref, length):
        system = mm.System()
        for _ in range(4):
            system.addParticle(12.0)
        add_positional_restraints(system, structure, mdin, ref)
        system.setDefaultPeriodicBoxVectors(*(np.eye(3) * length * 0.1).tolist())
        context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
        context.setPositions(true * 0.1)
        return context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / KCAL
    for length in (40.0, 39.0, 38.0):
        assert energy(reference, length) == pytest.approx(0.0, abs=1e-9)
    assert energy(split, 40.0) == pytest.approx(0.0, abs=1e-9)
    assert energy(split, 38.0) == pytest.approx(2 * 10.0 * 2.0 ** 2)      # both atoms of a chain, 2 A off


def test_the_engine_uses_the_joined_reference(tmp_path: Path, monkeypatch) -> None:
    pytest.importorskip("openmm")
    from mdflow import openmm_engine
    from mdflow.openmm_engine import write_rst7
    parm, true, split = _two_chains(tmp_path)
    box = [40.0] * 3 + [90.0] * 3
    write_rst7(str(tmp_path / "in.rst7"), split, None, box, 0.0, "t")
    (tmp_path / "md.in").write_text("t\n &cntrl\n imin=0, irest=0, ntx=1, nstlim=1, dt=0.001, ntb=1, cut=8.0, ntc=1, ntf=1,\n"
                                    " ntt=3, gamma_ln=2.0, ig=1,\n"
                                    " ntr=1, restraintmask=':1-2', restraint_wt=10.0, ntpr=1, ntwx=0, ntwr=1, temp0=300.0,\n /\n")
    seen = []
    real = openmm_engine.add_positional_restraints
    monkeypatch.setattr(openmm_engine, "add_positional_restraints",
                        lambda system, structure, mdin, ref: seen.append(ref.copy()) or real(system, structure, mdin, ref))
    openmm_engine.main(["-O", "-i", str(tmp_path / "md.in"), "-p", str(parm), "-c", str(tmp_path / "in.rst7"),
                        "-ref", str(tmp_path / "in.rst7"), "-o", str(tmp_path / "o"), "-r", str(tmp_path / "r"),
                        "-x", str(tmp_path / "x"), "--platform", "Reference"])
    ref, = seen
    assert np.linalg.norm(ref[0] - ref[2]) == pytest.approx(4.0, abs=1e-5)


@pytest.mark.parametrize("shift", list(itertools.product((0, 1), (-1, 0))))
def test_the_gate_does_not_see_the_image_as_drift(tmp_path: Path, shift) -> None:
    import shutil
    if shutil.which("cpptraj") is None:
        pytest.skip("cpptraj is not installed")
    from mdflow import gate
    from mdflow.openmm_engine import write_rst7
    parm, true, _ = _two_chains(tmp_path)
    end = true + np.array([[0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3], [0.3, 0, 0]])
    a, b = true.copy(), end.copy()
    a[2:, 0] += 40.0 * shift[0]
    b[2:, 1] += 39.0 * shift[1]                         # the box of the end is smaller
    write_rst7(str(tmp_path / "ref.rst7"), a, None, [40.0] * 3 + [90.0] * 3, 0.0, "t")
    write_rst7(str(tmp_path / "eq.rst7"), b, None, [39.0] * 3 + [90.0] * 3, 0.0, "t")
    value, _ = gate.ca_rmsd(parm, tmp_path / "ref.rst7", tmp_path / "eq.rst7", 2, tmp_path / "log", {"rmsd_mask": ":1-2"})
    p, q = true - true.mean(0), end - end.mean(0)
    u, _, v = np.linalg.svd(q.T @ p)
    r = v.T @ np.diag([1, 1, np.sign(np.linalg.det(v.T @ u.T))]) @ u.T
    assert value == pytest.approx(np.sqrt((((r @ q.T).T - p) ** 2).sum(1).mean()), abs=2e-3)


def test_chains_far_apart_in_a_skewed_box(tmp_path: Path) -> None:
    """Rounding along the axes picks another image than the nearest one here, and another one after
    the box has shrunk."""
    from mdflow.imaging import box_vectors, complex_edges, joined, nearest
    rng = np.random.default_rng(5)
    chain = np.cumsum(rng.normal(0, 0.8, (6, 3)), axis=0)
    bonds = [(6 * m + i, 6 * m + i + 1) for m in range(2) for i in range(5)]
    for direction in rng.normal(size=(40, 3)):
        true = np.vstack([chain, chain + 15.0 * direction / np.linalg.norm(direction)])
        old, new = (box_vectors([edge] * 3 + [60.0, 60.0, 90.0]) for edge in (44.0, 42.0))
        moved = true.copy()
        moved[6:] += rng.integers(-2, 3, 3) @ new
        edges = complex_edges(true, old, bonds, range(12))
        first = joined(true, old, edges)
        second = joined(moved, new, edges, like=first)
        assert np.allclose(first - first[0], true - true[0], atol=1e-9)
        assert np.allclose(second - second[0], first - first[0], atol=1e-9)
    cell = box_vectors([44.0] * 3 + [60.0, 60.0, 90.0])
    images = np.array(list(itertools.product(range(-2, 3), repeat=3))) @ cell
    for d in rng.uniform(-60, 60, (200, 3)):
        assert np.linalg.norm(d + nearest(d, cell)) <= np.linalg.norm(d + images, axis=1).min() + 1e-9
