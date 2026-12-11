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


def _resolve_atom_index(parm, selector: str, chains: Dict[int, str] | None = None) -> int:
    """Resolve a `[chain:]resnum@atomname` selector to a 1-based AMBER iat.

    `resnum` is the sequential residue index of the tleap topology, not the PDB
    residue number. A chain prefix does not change that; when `chains` (from
    topology_residue_chains) is given it is checked against the chain that residue
    had in the input, so a prefix that does not match is an error rather than
    silently ignored.
    """
    chain = None
    if ":" in selector:
        chain, selector = selector.split(":", 1)
        chain = chain.strip() or None
    if "@" not in selector:
        raise ValueError(f"distance restraint atom selector missing '@': {selector}")
    res_part, atom_name = selector.split("@", 1)
    res_part = res_part.strip()
    atom_name = atom_name.strip()

    # AMBER mask-style :NUMBER@NAME — parmed uses 1-based residue indexing.
    try:
        target_res = int(res_part)
    except ValueError as e:  # pragma: no cover
        raise ValueError(f"cannot parse residue number from '{res_part}'") from e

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
            f"no atom matched '{selector}' in topology (residue {target_res}, atom {atom_name})"
        )
    if len(matches) > 1:
        raise ValueError(
            f"selector '{selector}' is ambiguous: matched atoms {matches}"
        )
    if chain is not None and chains is not None:
        if target_res not in chains:
            raise ValueError(
                f"selector '{chain}:{selector}': residue {target_res} is not in the input "
                "structure's mapped solute (solvent/ion chains cannot be recovered after "
                "reordering or addition); drop the prefix")
        if chains[target_res] != chain:
            raise ValueError(
                f"selector '{chain}:{selector}': residue {target_res} is in chain "
                f"'{chains[target_res]}' of the input. The number is the sequential "
                f"residue index of the topology, not the PDB residue number.")
    return matches[0]


def disang_text(restraints: List[Dict], parm_path: str | Path,
                reference_pdb: str | Path | None = None) -> str:
    """The disang.rst text emit_disang would write, without writing it."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "disang.rst"
        ref = reference_pdb or Path(parm_path).parent / "complex_orig.pdb"
        emit_disang(restraints, parm_path, out, reference_pdb=ref)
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

    `reference_pdb` (default: complex_orig.pdb next to the parm7, written by
    prepare) is used to check chain prefixes in the selectors."""
    from .render import atomic_write_text
    if not restraints:
        atomic_write_text(out_path, "")
        return 0
    from .topology import _evict_amber_parmed
    _evict_amber_parmed()
    import parmed as pmd  # type: ignore
    parm = pmd.load_file(str(parm_path))
    ref = Path(reference_pdb) if reference_pdb else Path(parm_path).parent / "complex_orig.pdb"
    from .pdb import topology_residue_chains
    needs_chains = any(":" in a and a.split(":", 1)[0].strip()
                      for r in restraints for a in (r.get("atoms") or []))
    chains = topology_residue_chains(parm, ref) if ref.is_file() and needs_chains else None
    if chains is None and any(":" in a and a.split(":", 1)[0].strip()
                              for r in restraints for a in (r.get("atoms") or [])):
        import sys
        print(f"[mdflow] WARNING: {ref} not found; chain prefixes in restraint selectors "
              f"are not checked", file=sys.stderr)
    lines: List[str] = []
    n = 0
    for r in restraints:
        atoms = r.get("atoms")
        if not atoms or len(atoms) not in (2, 3):
            raise ValueError(
                f"restraint needs 2 atoms (distance) or 3 atoms (angle): {r}")
        iat = [_resolve_atom_index(parm, a, chains) for a in atoms]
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
