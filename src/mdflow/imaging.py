"""Coordinates in which molecules are whole and the molecules of a complex are neighbours.

A restart may hold the chains of one complex in different periodic images. The distance between
two images changes with the box, so a restraint to such coordinates pulls the chains apart when
the box shrinks, and a comparison with another structure sees a displacement that is none.
"""
from __future__ import annotations

import itertools
from typing import List, Sequence, Tuple

import numpy as np

from .amber_input import image_shifts

Edge = Tuple[int, int]
_NEIGHBOURS = np.array(list(itertools.product((0, -1, 1), repeat=3)), dtype=float)


def box_vectors(lengths_angles: Sequence[float]) -> np.ndarray:
    """The rows a, b, c (A) of the reduced cell of the same lattice: lower triangular, with every
    off-diagonal element at most half of the diagonal one, as OpenMM requires."""
    a, b, c, alpha, beta, gamma = (float(v) for v in lengths_angles)
    ca, cb, cg = np.cos(np.radians([alpha, beta, gamma]))
    sg = np.sin(np.radians(gamma))
    cx, cy = c * cb, c * (ca - cb * cg) / sg
    rows = np.array([[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [cx, cy, np.sqrt(c * c - cx * cx - cy * cy)]])
    rows[np.abs(rows) < 1e-6] = 0.0
    for row, axis in ((2, 1), (2, 0), (1, 0)):
        ratio = rows[row, axis] / rows[axis, axis]
        rows[row] -= rows[axis] * (np.floor(ratio + 0.5) if abs(abs(ratio) - 0.5) > 1e-5 else 0.0)
        # exactly half a vector, as in a dodecahedron, must not exceed it by rounding
        limit = 0.5 * rows[axis, axis]
        rows[row, axis] = np.clip(rows[row, axis], -limit, limit)
    return rows


def _components(n: int, edges: Sequence[Edge]) -> np.ndarray:
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    i, j = np.asarray(edges, dtype=int).reshape(-1, 2).T
    return connected_components(coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)), directed=False)[1]


def nearest(displacement: np.ndarray, box: np.ndarray) -> np.ndarray:
    """The lattice vector that makes `displacement` shortest. Rounding along the three axes, as in
    the periodic forces of OpenMM, finds it only for short displacements in a skewed cell."""
    first = image_shifts(displacement, box) @ box
    choices = first + _NEIGHBOURS @ box
    return choices[int(np.argmin(np.einsum("ij,ij->i", displacement + choices, displacement + choices)))]


def joined(xyz: np.ndarray, box: np.ndarray, edges: Sequence[Edge], like: np.ndarray | None = None) -> np.ndarray:
    """Move atoms by lattice vectors until every pair of `edges` is in its closest image, or in the
    image that is closest to its arrangement in `like`. Atoms without an edge stay."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import breadth_first_order
    out = np.array(xyz, dtype=float)
    if not len(edges):
        return out
    i, j = np.asarray(edges, dtype=int).reshape(-1, 2).T
    graph = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(out), len(out))).tocsr()
    labels = _components(len(out), edges)
    for label in np.unique(labels[i]):
        root = int(np.flatnonzero(labels == label)[0])
        order, before = breadth_first_order(graph, root, directed=False)
        for atom in order[1:]:
            parent = before[atom]
            goal = 0.0 if like is None else like[atom] - like[parent]
            out[atom] += nearest(out[atom] - out[parent] - goal, box)
    return out


def complex_edges(xyz: np.ndarray, box: np.ndarray, bonds: Sequence[Edge], atoms: Sequence[int]) -> List[Edge]:
    """The bonds of the molecules that `atoms` belong to, and one closest contact for each molecule
    that joins it to the others."""
    from scipy.spatial import cKDTree
    labels = _components(len(xyz), bonds) if len(bonds) else np.arange(len(xyz))
    wanted = set(labels[list(atoms)].tolist())
    edges = [(int(a), int(b)) for a, b in bonds if labels[a] in wanted]
    whole = joined(xyz, box, edges)
    members = {m: np.flatnonzero(labels == m) for m in wanted}
    lattice = _NEIGHBOURS @ box
    rest = sorted(wanted, key=lambda m: (-len(members[m]), m))
    current, best = rest.pop(0), {}
    centre = whole[members[current]].mean(axis=0)
    for m in rest:                              # within one box of the first molecule
        whole[members[m]] += nearest(whole[members[m]].mean(axis=0) - centre, box)
    while rest:
        tree = cKDTree(whole[members[current]])
        for m in rest:
            images = (whole[members[m]][None] + lattice[:, None]).reshape(-1, 3)
            d, near = tree.query(images)
            k = int(np.argmin(d))
            if m not in best or d[k] < best[m][0]:
                shift = lattice[k // len(members[m])]
                best[m] = (d[k], (int(members[current][near[k]]), int(members[m][k % len(members[m])])), shift)
        current = min(rest, key=lambda m: (best[m][0], m))
        rest.remove(current)
        _, edge, shift = best[current]
        whole[members[current]] += shift
        edges.append(edge)
    return edges
