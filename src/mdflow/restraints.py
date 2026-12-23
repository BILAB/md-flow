"""NMR-style restraint emitter: two atoms give a distance, three give an angle.

Restraint spec format:
    {
        atoms: [ "A:59@NH1", "A:229@OE2" ],   # AMBER mask-style :resnum@atomname
        r1: 0.0, r2: 0.5, r3: 3.2, r4: 8.0,   # Angstrom for 2 atoms, DEGREES for 3
        k: 2.0,                                 # rk2 = rk3
        comment: "salt bridge"
    }

Two atoms emit a distance restraint, three emit an ANGLE restraint about the
middle atom. AMBER's `&rst` takes both through the same `iat` list and applies
`U = k * (dtheta_rad)^2` for the angle form -- note there is no 1/2, and that
`rk2`/`rk3` are therefore kcal/mol/rad^2 while r1..r4 stay in degrees
(Amber25 manual p.631).

An angle is restrained directly rather than through a 1-3 distance, whose
window drifts with the distance being sampled (docs/configuration.md, "restraints").

Output is a `disang.rst` block:

    # 59 ARG NH1 - 229 GLU OE2
    &rst iat=873,3499, r1=0,r2=0.5,r3=3.2,r4=8, rk2=2.0,rk3=2.0, /
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List


def _resolve_atom_index(parm, selector: str, chains: Dict[int, str] | None = None,
                        sources: Dict[int, dict] | None = None) -> int:
    """Resolve a topology index or a chain-qualified mmCIF number to an AMBER atom index."""
    if "@" not in selector:
        raise ValueError(f"restraints.distance atom {selector!r}: write :INDEX@ATOM.")
    residue, atom_name = selector.rsplit("@", 1)
    chain, _, res_part = residue.rpartition(":")
    chain = chain.strip() or None
    res_part = res_part.strip()
    atom_name = atom_name.strip()

    author_only = res_part.startswith("~")
    try:
        target_res = int(res_part)
    except ValueError:
        target_res = None

    if chain is not None and sources is not None:
        author = res_part.removeprefix("~")
        candidates = {i for i, r in sources.items() if r["chain"] == chain and r["number"] == author}
        if not author_only and chains.get(target_res) == chain:
            candidates.add(target_res)
        if len(candidates) > 1:
            raise ValueError(f"restraints.distance atom {selector!r} is ambiguous. Write "
                             f"{chain}:~{author}@{atom_name} for the mmCIF number or :INDEX@{atom_name} "
                             "with the topology index.")
        if candidates:
            target_res = candidates.pop()
        elif author_only or target_res is None:
            raise ValueError(f"restraints.distance atom {selector!r}: no such mmCIF residue. "
                             "Use a chain ID and residue number from input.pdb, or write :INDEX@ATOM.")
    if target_res is None:
        raise ValueError(f"restraints.distance atom {selector!r}: write :INDEX@ATOM with a topology index.")

    matches: List[int] = []
    for i, atom in enumerate(parm.atoms, start=1):
        # parm residue.number reflects original PDB residue numbering when set,
        # otherwise sequential. After tleap save, residues are sequential 1..N
        # so we match against atom.residue.idx + 1 (parmed 0-based) AND name.
        res_idx_one = atom.residue.idx + 1
        if res_idx_one != target_res:
            continue
        if atom.name == atom_name:
            matches.append(i)
    if not matches:
        raise ValueError(
            f"no atom matched '{selector}' in topology (residue {target_res}, atom {atom_name}). "
            "Use an atom name and residue from the topology."
        )
    if len(matches) > 1:
        raise ValueError(
            f"selector '{selector}' is ambiguous: matched atoms {matches}"
        )
    if chain is not None and chains is not None:
        if target_res not in chains:
            raise ValueError(
                f"selector '{selector}': residue {target_res} is not in the input "
                "structure's mapped solute (solvent/ion chains cannot be recovered after "
                "reordering or addition); drop the prefix")
        if chains[target_res] != chain:
            raise ValueError(
                f"selector '{selector}': residue {target_res} is in chain "
                f"'{chains[target_res]}' of the input. The number is the sequential "
                f"residue index of the topology, not the PDB residue number.")
    return matches[0]


def disang_text(restraints: List[Dict], parm_path: str | Path,
                reference_pdb: str | Path | None = None) -> str:
    """The disang.rst text emit_disang would write, without writing it."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "disang.rst"
        emit_disang(restraints, parm_path, out, reference_pdb=reference_pdb)
        return out.read_text()


def scale_disang(text: str, factor: float) -> str:
    """Multiply every rk2/rk3 in a disang text by `factor` (pre_pr ladder): a
    relative scale keeps the ratio between restraints of different strength."""
    import re
    return re.sub(r"rk2=([-+0-9.eE]+), rk3=([-+0-9.eE]+)",
                  lambda m: f"rk2={float(m.group(1)) * factor:g}, rk3={float(m.group(2)) * factor:g}",
                  text)


def emit_disang(
    restraints: List[Dict],
    parm_path: str | Path,
    out_path: str | Path,
    reference_pdb: str | Path | None = None,
) -> int:
    """Emit a disang.rst file. Returns the number of restraints written.

    The source structure from prepare is used to resolve chain prefixes."""
    from .render import atomic_write_text
    if not restraints:
        atomic_write_text(out_path, "")
        return 0
    from .topology import _evict_amber_parmed, prepared_reference
    _evict_amber_parmed()
    import parmed as pmd  # type: ignore
    parm = pmd.load_file(str(parm_path))
    from .pdb import CIF_SUFFIXES, topology_residue_sources
    needs_chains = any(a.rsplit("@", 1)[0].rpartition(":")[0].strip()
                      for r in restraints for a in (r.get("atoms") or []))
    chains = sources = None
    if needs_chains:
        ref = Path(reference_pdb) if reference_pdb else prepared_reference(Path(parm_path).parent)
        if not ref.is_file():
            raise ValueError("restraints.distance needs the input structure to resolve chain prefixes. "
                             "Run prepare with input.pdb or write :INDEX@ATOM.")
        mapped = topology_residue_sources(parm, ref)
        chains = {i: r["chain"] for i, r in mapped.items()}
        if ref.suffix.lower() in CIF_SUFFIXES:
            sources = mapped
    lines: List[str] = []
    n = 0
    for r in restraints:
        atoms = r.get("atoms")
        if not atoms or len(atoms) not in (2, 3):
            raise ValueError(
                f"restraint needs 2 atoms (distance) or 3 atoms (angle): {r}")
        iat = [_resolve_atom_index(parm, a, chains, sources) for a in atoms]
        if len(iat) == 2:
            defaults = (0.0, 0.5, 3.2, 8.0)          # Angstrom
        else:
            defaults = (0.0, 85.0, 135.0, 180.0)     # degrees, about atoms[1]
        r1 = r.get("r1", defaults[0])
        r2 = r.get("r2", defaults[1])
        r3 = r.get("r3", defaults[2])
        r4 = r.get("r4", defaults[3])
        k = r.get("k", 2.0)
        comment = r.get("comment", " - ".join(atoms))
        lines.append(f"# {comment}")
        lines.append("&rst")
        lines.append("   iat=" + ",".join(str(i) for i in iat) + ",")
        lines.append(f"   r1={r1}, r2={r2}, r3={r3}, r4={r4},")
        lines.append(f"   rk2={k}, rk3={k},")
        lines.append("/")
        n += 1
    atomic_write_text(out_path, "\n".join(lines) + "\n")
    return n


def has_restraints(cfg: Dict) -> bool:
    return bool((cfg.get("restraints") or {}).get("distance"))


def image_amber_restraints(parm: Path, start: Path, mdin_text: str, directory: Path,
                           stem: str, reference: Path | None = None) -> tuple[Path, Path | None]:
    """Make bonded molecules whole and put their restrained atoms in compatible images."""
    import numpy as np
    from .amber_input import image_shifts, parse_disang, parse_mdin
    from .openmm_engine import write_ncrst
    from .topology import _read_restart

    mdin = parse_mdin(mdin_text)
    disang = mdin.files.get("DISANG")
    nmr = parse_disang((directory / disang).read_text()) if disang else []
    positional = reference is not None and mdin.get("ntr") == 1 and mdin.get("restraint_wt", 0) != 0
    if not nmr and not positional:
        return start, reference

    state = _read_restart(start)
    from parmed import load_file, unit
    from parmed.amber.mask import AmberMask

    top = load_file(str(parm))
    box = np.asarray(state.box_vectors.value_in_unit(unit.angstrom))
    coordinates = np.asarray(state.coordinates).reshape(-1, 3)
    natom = len(coordinates)
    bonds = [(bond.atom1.idx, bond.atom2.idx) for bond in top.bonds]
    edges = list(bonds)
    for restraint in nmr:
        indices = [i - 1 for i in restraint.iat]
        center = indices[1]
        edges.extend((center, other) for other in indices[::2])

    ref_state = None
    if positional and reference != start:
        ref_state = _read_restart(reference)
        ref_coords = np.asarray(ref_state.coordinates).reshape(-1, 3)
        coordinates = np.concatenate((coordinates, ref_coords))
        edges.extend((i + natom, j + natom) for i, j in bonds)
        mask = AmberMask(top, str(mdin.get("restraintmask"))).Selection()
        edges.extend((i, i + natom) for i, selected in enumerate(mask) if selected)

    if not edges:
        return start, reference
    i, j = np.asarray(edges).T
    shifts = image_shifts(coordinates[j] - coordinates[i], box)
    if not np.any(shifts):
        return start, reference

    # Each edge fixes the difference in lattice shifts of its two atoms.
    neighbors = [[] for _ in coordinates]
    for a, b, shift in zip(i, j, shifts.tolist()):
        neighbors[a].append((b, shift))
        neighbors[b].append((a, tuple(-x for x in shift)))
    offsets = [None] * len(coordinates)
    for root in range(len(coordinates)):
        if offsets[root] is not None:
            continue
        offsets[root] = (0, 0, 0)
        pending = [root]
        while pending:
            atom = pending.pop()
            for other, shift in neighbors[atom]:
                offset = tuple(x + y for x, y in zip(offsets[atom], shift))
                if offsets[other] is None:
                    offsets[other] = offset
                    pending.append(other)
                elif offsets[other] != offset:
                    raise ValueError("restraints.distance or md.equilibrate.restraint_mask_template: "
                                     "the restrained atoms cannot share a periodic image with whole "
                                     "molecules. Use md.engine: openmm or change the atom selection.")

    offsets = np.asarray(offsets)

    def write_image(source, restart, coords, moves, suffix):
        if not np.any(moves):
            return source
        target = directory / f"{stem}.{suffix}.rst7"
        write_ncrst(str(target), coords + moves @ box,
                    restart.velocities if restart.hasvels else None, restart.box,
                    float(restart.time or 0.0), "mdflow restraint imaging")
        return target

    imaged = write_image(start, state, coordinates[:natom], offsets[:natom], "imaged")
    if ref_state is not None:
        reference = write_image(reference, ref_state, coordinates[natom:], offsets[natom:], "imaged-ref")
    elif reference == start:
        reference = imaged
    return imaged, reference
