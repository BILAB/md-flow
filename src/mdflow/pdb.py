"""PDB / mmCIF helpers: TER insertion, residue counting, chain inspection.

Cofactor-agnostic: solvent residue names are filtered against
`DEFAULT_SOLVENT_RESNAMES`, everything else is treated as solute.
"""
from __future__ import annotations

import json
import os
import re
import string
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from .defaults import DEFAULT_SOLVENT_RESNAMES


SOLVENT_DEFAULT: Set[str] = set(DEFAULT_SOLVENT_RESNAMES)
WATER_NAMES: Set[str] = {"WAT", "HOH", "SOL", "TIP", "TIP3", "TIP3P", "H2O"}
SALT_NAMES: Set[str] = SOLVENT_DEFAULT - WATER_NAMES
CIF_SUFFIXES = {".cif", ".mmcif"}


# -----------------------------------------------------------------------------
# PDB record-column helpers (PDB v3.3 fixed-width)
# -----------------------------------------------------------------------------

def _recname(line: str) -> str:
    return line[:6].strip()


def _pad80(line: str) -> str:
    s = line.rstrip("\n")
    if len(s) < 80:
        s = s.ljust(80)
    return s + "\n"


def _resname(line: str) -> str:
    if len(line) < 20:
        return ""
    return line[17:20].strip()


def _chain(line: str) -> str:
    return line[21] if len(line) > 21 else " "


def _resseq_field(line: str) -> str:
    if len(line) < 26:
        return "    "
    return line[22:26]


def _icode(line: str) -> str:
    return line[26] if len(line) > 26 else " "


@dataclass(frozen=True)
class RefResidue:
    chain: str
    resseq: str
    icode: str
    resname_field: str


def is_solvent(resname: str, solvent_set: Set[str] = SOLVENT_DEFAULT, n_atoms: int = 1) -> bool:
    """Water by its name; a salt ion by its name and by being a single atom, so that
    a ligand that is called BR or CS stays solute."""
    return resname in solvent_set and (n_atoms == 1 or resname not in SALT_NAMES)


def _solvent_lines(lines: List[str], solvent_set: Set[str] = SOLVENT_DEFAULT) -> List[bool]:
    """For each line of a PDB file, whether it is an atom of a solvent residue."""
    names: List[Set[str]] = []
    group: List[int] = []
    previous = None
    for line in lines:
        if _recname(line) not in ("ATOM", "HETATM"):
            group.append(-1)
            continue
        if line[17:27] != previous:
            previous = line[17:27]
            names.append(set())
        names[-1].add(line[12:16])                  # two locations of one ion are one atom
        group.append(len(names) - 1)
    return [k >= 0 and is_solvent(_resname(line), solvent_set, len(names[k])) for line, k in zip(lines, group)]


def is_water(residue) -> bool:
    """Whether a ParmEd residue is one water molecule by its atoms: O, two H, and any extra points."""
    return sorted(a.atomic_number for a in residue.atoms if a.atomic_number > 0) == [1, 1, 8]


def _unknown_water(residues) -> Set[str]:
    """Water by its atoms, under a name that `is_solvent` does not know. A topology
    that also has water of a known name is taken to use the other name on purpose,
    e.g. for a water that reacts."""
    if any(r.name in WATER_NAMES for r in residues):
        return set()
    return {r.name for r in residues if is_water(r)}


def solvent_residues(parm: str | Path) -> List[bool]:
    """For each residue of an AMBER parm7, whether it is water or a salt ion. If the
    topology has no water of a known name, water is recognized by its atoms."""
    residues = parm_residues(parm)
    unknown: Set[str] = set()
    if residues and not any(name in WATER_NAMES for name, _ in residues):
        from .analysis import load_topology
        unknown = _unknown_water(load_topology(parm).residues)
    return [is_solvent(name, n_atoms=n) or name in unknown for name, n in residues]


def solvent_mask(parm: str | Path, default: str) -> str:
    """The default mask, extended by the solvent and salt names of the topology that
    it lacks (HOH, NA, K+, ... of a system built elsewhere or with other salt), and
    without the solute residues that share such a name."""
    names, solvent = parm_residue_names(parm), solvent_residues(parm)
    given = default.lstrip(":").split(",")
    listed = [*given, *sorted({n for n, s in zip(names, solvent) if s} - set(given))]
    solute = [i for i, (n, s) in enumerate(zip(names, solvent), start=1) if n in listed and not s]
    return ":" + ",".join(listed) + (f"&!:{_ranges(solute)}" if solute else "")


def _ranges(numbers: List[int]) -> str:
    """[3, 4, 5, 9] as '3-5,9'."""
    out: List[List[int]] = []
    for n in numbers:
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return ",".join(str(a) if a == b else f"{a}-{b}" for a, b in out)


def excluded_by_number(mask: str) -> Set[int]:
    """Residue numbers that a mask spares explicitly, as 7 in ':WAT,K+&!:7'."""
    out: Set[int] = set()
    for term in re.findall(r"!\s*\(?\s*:\s*([\d,\s-]+)", mask):
        for part in term.replace(" ", "").strip(",").split(","):
            first, _, last = part.partition("-")
            if first:
                out |= set(range(int(first), int(last or first) + 1))
    return out


# -----------------------------------------------------------------------------
# Residue counting
# -----------------------------------------------------------------------------

def solute_residue_count(structure_path: str | Path,
                         solvent_set: Set[str] = SOLVENT_DEFAULT) -> int:
    """Residues in the first model whose resname is not water or a monatomic ion.

    Crystal waters kept in an input structure are still solvent for the purpose
    of a positional-restraint mask; only protein, ligands and structural ions
    named outside `solvent_set` count."""
    p = Path(structure_path)
    if p.suffix.lower() in (".cif", ".mmcif"):
        from Bio.PDB import MMCIFParser
        parser = MMCIFParser(QUIET=True)
    else:
        from Bio.PDB import PDBParser
        parser = PDBParser(QUIET=True)
    structure = parser.get_structure("structure", str(p))
    n = 0
    for model in structure:
        for chain in model:
            n += len({residue.id for residue in chain
                      if not is_solvent(residue.get_resname().strip(), solvent_set, len(residue))})
        break
    return n


def parm_residues(parm_path: str | Path) -> List[Tuple[str, int]]:
    """(name, number of atoms) of each residue of an Amber parm7, in topology order."""
    sections: Dict[str, List[str]] = {}
    width = {"POINTERS": 8, "RESIDUE_LABEL": 4, "RESIDUE_POINTER": 8}
    flag = ""
    with open(parm_path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG"):
                if len(sections) == len(width):
                    break
                flag = line.split()[1] if len(line.split()) > 1 else ""
            elif flag in width and not line.startswith("%"):
                line, w = line.rstrip("\n"), width[flag]
                sections.setdefault(flag, []).extend(
                    line[i:i + w].strip() for i in range(0, len(line), w) if line[i:i + w].strip())
    names = sections.get("RESIDUE_LABEL", [])
    first = [int(x) for x in sections.get("RESIDUE_POINTER", [])]
    if len(first) != len(names) or not sections.get("POINTERS"):
        return [(name, 1) for name in names]
    ends = [*first[1:], int(sections["POINTERS"][0]) + 1]
    return [(name, b - a) for name, a, b in zip(names, first, ends)]


def parm_residue_names(parm_path: str | Path) -> List[str]:
    """Residue names of an Amber parm7 (RESIDUE_LABEL), in topology order."""
    return [name for name, _ in parm_residues(parm_path)]


def parm_solute_residue_count(parm_path: str | Path) -> int:
    """Residues of a parm7 whose name is not water or a salt ion: the solute count
    of a topology that has no input structure to count it from (input.parm7)."""
    return solvent_residues(parm_path).count(False)


def check_solute_prefix(parm_path: str | Path, n_solute: int) -> None:
    """The positional-restraint mask is `:1-{n_solute}`, so none of the first `n_solute`
    residues of the topology may be a solvent or salt ion. tleap keeps the input order of
    the non-water residues, so a salt ion (NA, CL, K) listed before a ligand in the input
    puts the ion inside the mask and pushes the ligand out of it."""
    flagged = zip(parm_residue_names(parm_path)[:n_solute], solvent_residues(parm_path))
    inside = [(i, nm) for i, (nm, solvent) in enumerate(flagged, start=1) if solvent]
    if inside:
        i, nm = inside[0]
        raise ValueError(
            f"{Path(parm_path).name}: residue {i} ({nm}) is a solvent or salt-ion name inside "
            f"the solute range 1-{n_solute} that the restraint mask :1-{n_solute} covers, so a "
            f"solute residue lies outside it. List salt ions (NA, CL, K) after the ligand in "
            f"the input structure, or drop them, so that the mask covers exactly the solute")


def cif_to_pdb(cif_path: str | Path, pdb_path: str | Path, *, for_leap: bool = False):
    """Convert CIF → PDB via gemmi. Falls back to Bio.PDB if gemmi missing."""
    try:
        import gemmi  # type: ignore
        st = gemmi.read_structure(str(cif_path))
        st.setup_entities()
        if for_leap:
            while len(st) > 1:
                del st[-1]
            aliases = string.ascii_uppercase + string.ascii_lowercase + string.digits
            if len(st[0]) > len(aliases):
                raise ValueError(f"input.pdb has more than {len(aliases)} mmCIF chains. "
                                 "Use input.parm7 with a prepared topology and input.rst7.")
            source_keys = {}
            for alias, chain in zip(aliases, st[0]):
                if len(chain) > 9999:
                    raise ValueError(f"input.pdb chain {chain.name!r} has more than 9999 residues. "
                                     "Use input.parm7 with a prepared topology and input.rst7.")
                for index, residue in enumerate(chain, 1):
                    source_keys[alias, index, ""] = (chain.name, residue.seqid.num,
                                                     residue.seqid.icode.strip())
                    residue.seqid = gemmi.SeqId(index, " ")
                chain.name = alias
            st.connections.clear()
            st.write_pdb(str(pdb_path))
            return source_keys
        st.write_pdb(str(pdb_path))
    except ImportError:
        from Bio.PDB import MMCIFParser, PDBIO
        parser = MMCIFParser(QUIET=True)
        s = parser.get_structure("s", str(cif_path))
        io = PDBIO()
        io.set_structure(s)
        io.save(str(pdb_path))


# -----------------------------------------------------------------------------
# TER-record insertion (chain boundaries, source polymer sequence, explicit TER)
# -----------------------------------------------------------------------------

def parse_reference_solute_and_ter(
    ref_lines: List[str],
    solvent_set: Set[str],
    sequence_source: str | Path | None = None,
    source_keys: dict | None = None,
) -> Tuple[List[RefResidue], Set[int]]:
    """Walk the reference PDB; collect non-solvent residues and the index after
    which a TER must appear. Author numbering alone cannot establish a break."""
    solute_residues: List[RefResidue] = []
    ter_after: Set[int] = set()

    prev_res_id: Optional[Tuple[str, str, str, str]] = None
    last_solute_idx: Optional[int] = None

    seen_first_endmdl = False
    for line, solvent in zip(ref_lines, _solvent_lines(ref_lines, solvent_set)):
        rn = _recname(line)
        # Multi-model NMR PDBs: only model 1 contributes; downstream masks
        # would otherwise see duplicate solute residues.
        if rn == "ENDMDL":
            seen_first_endmdl = True
            continue
        if seen_first_endmdl:
            continue
        if rn in ("ATOM", "HETATM"):
            if solvent:
                continue
            # resname is part of the identity: a ligand may reuse a residue number
            res_id = (_chain(line), _resseq_field(line), _icode(line), line[17:20])
            if res_id != prev_res_id:
                solute_residues.append(RefResidue(*res_id))
                prev_res_id = res_id
            last_solute_idx = len(solute_residues) - 1
        elif rn == "TER" and last_solute_idx is not None:
            ter_after.add(last_solute_idx)

    def _to_int(s: str):
        try:
            return int(s.strip())
        except ValueError:
            return None

    import gemmi
    source = (gemmi.read_structure(str(sequence_source)) if sequence_source is not None
              else gemmi.read_pdb_string("".join(ref_lines)))
    source.setup_entities()
    # PDB SEQRES is aligned by gemmi; mmCIF already supplies label_seq_id.
    source.assign_label_seq_id()
    positions = {}
    if len(source):
        for chain in source[0]:
            for residue in chain:
                if residue.entity_type == gemmi.EntityType.Polymer and residue.label_seq is not None:
                    key = (chain.name, residue.seqid.num, residue.seqid.icode.strip(), residue.name)
                    positions[key] = (residue.subchain, residue.label_seq)

    def source_key(residue):
        key = (residue.chain.strip(), _to_int(residue.resseq), residue.icode.strip())
        return source_keys[key] if source_keys is not None else key

    def position(residue):
        key = source_key(residue)
        name = residue.resname_field.strip()
        found = positions.get((*key, name))
        if found is None and name == "CYX":
            # prepare renames the Cys of a disulfide before this pass; the source still says CYS
            found = positions.get((*key, "CYS"))
        return found

    for i in range(len(solute_residues) - 1):
        a, b = solute_residues[i], solute_residues[i + 1]
        if a.chain != b.chain:
            ter_after.add(i)
            continue
        if i in ter_after:
            continue
        pa, pb = position(a), position(b)
        if pa is not None and pb is not None:
            if pa[0] != pb[0] or pb[1] != pa[1] + 1:
                ter_after.add(i)
        else:
            chain, ia, _ = source_key(a)
            _, ib, _ = source_key(b)
            if ia is not None and ib is not None and (ib - ia) > 1:
                raise ValueError(f"Ambiguous author-number gap {chain}:{ia}..{ib}: "
                                 "provide source polymer sequence metadata or an explicit TER; "
                                 "a numbering gap alone does not establish a peptide break")

    return solute_residues, ter_after


def _assign_target_solute_indices(
    tgt_lines: List[str],
    solvent_set: Set[str],
) -> Tuple[List[Optional[int]], int]:
    line_to_solute_idx: List[Optional[int]] = [None] * len(tgt_lines)
    prev_res_id: Optional[Tuple[str, str, str, str]] = None
    solute_idx = -1
    solvent = _solvent_lines(tgt_lines, solvent_set)
    for i, line in enumerate(tgt_lines):
        if _recname(line) not in ("ATOM", "HETATM") or solvent[i]:
            continue
        res_id = (_chain(line), _resseq_field(line), _icode(line), line[17:20])
        if res_id != prev_res_id:
            solute_idx += 1
            prev_res_id = res_id
        line_to_solute_idx[i] = solute_idx
    return line_to_solute_idx, (solute_idx + 1)


def _apply_ref_residue_fields(line: str, ref: RefResidue) -> str:
    s = _pad80(line)
    s = s[:21] + ref.chain + s[22:]
    s = s[:22] + ref.resseq + s[26:]
    s = s[:26] + ref.icode + s[27:]
    return s


def _make_ter_line(ref: RefResidue, serial: int = 0) -> str:
    line = f"TER   {serial:5d}      {ref.resname_field} {ref.chain}{ref.resseq}{ref.icode}"
    return line.ljust(80) + "\n"


def insert_ter_against_reference(
    ref_pdb: str | Path,
    in_pdb: str | Path,
    out_pdb: str | Path,
    solvent_set: Optional[Set[str]] = None,
    *, sequence_source: str | Path | None = None, source_keys: dict | None = None,
) -> Dict[str, int]:
    """Patch `in_pdb` so TER records and chain-IDs follow `ref_pdb` (which has
    correct chain assignment but may have lost TER through a tleap roundtrip).

    Returns counters: {ref_solute, tgt_solute, mapped, inserted_TER}.
    """
    solvent_set = solvent_set or SOLVENT_DEFAULT
    ref_lines = Path(ref_pdb).read_text(encoding="utf-8", errors="replace").splitlines(True)
    tgt_lines = Path(in_pdb).read_text(encoding="utf-8", errors="replace").splitlines(True)

    ref_solute, ref_ter_after = parse_reference_solute_and_ter(
        ref_lines, solvent_set, sequence_source, source_keys)
    line_to_solute_idx, tgt_n = _assign_target_solute_indices(tgt_lines, solvent_set)

    if not ref_solute:
        raise ValueError(f"no solute residues in reference {ref_pdb}")

    n_map = min(len(ref_solute), tgt_n)
    out_lines: List[str] = []
    active: Optional[int] = None
    inserted = 0

    def _maybe_ter(idx: Optional[int]) -> None:
        nonlocal inserted
        if idx is None or idx not in ref_ter_after or idx >= len(ref_solute):
            return
        out_lines.append(_make_ter_line(ref_solute[idx]))
        inserted += 1

    for i, line in enumerate(tgt_lines):
        rn = _recname(line)
        if rn == "TER":
            continue
        if rn in ("ATOM", "HETATM"):
            sol_idx = line_to_solute_idx[i]
            if sol_idx is None:
                if active is not None:
                    _maybe_ter(active)
                    active = None
                out_lines.append(_pad80(line))
                continue
            if active is None:
                active = sol_idx
            elif sol_idx != active:
                _maybe_ter(active)
                active = sol_idx
            out_lines.append(
                _apply_ref_residue_fields(line, ref_solute[sol_idx])
                if sol_idx < n_map else _pad80(line)
            )
            continue
        if active is not None:
            _maybe_ter(active)
            active = None
        out_lines.append(_pad80(line))

    if active is not None:
        _maybe_ter(active)

    out_pdb = Path(out_pdb)
    tmp = out_pdb.with_suffix(out_pdb.suffix + ".tmp")
    tmp.write_text("".join(out_lines), encoding="utf-8")
    os.replace(tmp, out_pdb)

    return {
        "ref_solute": len(ref_solute),
        "tgt_solute": tgt_n,
        "mapped": n_map,
        "inserted_TER": inserted,
    }


# -----------------------------------------------------------------------------
# Mask helpers for MMPBSA / restraintmask
# -----------------------------------------------------------------------------

def input_solute_residues(structure_path: str | Path) -> list[dict]:
    """Solute identities in LEaP input order (PDB order, or prepare's CIF conversion)."""
    path = Path(structure_path)
    if path.suffix.lower() in CIF_SUFFIXES:
        import gemmi
        structure = gemmi.read_structure(str(path))
        residues = []
        index = 0
        if len(structure):
            for chain in structure[0]:
                for residue in chain:
                    index += 1
                    atoms = sorted({atom.name for atom in residue})
                    if not is_solvent(residue.name, n_atoms=len(atoms)):
                        number, icode = residue.seqid.num, residue.seqid.icode.strip()
                        residues.append({"chain": chain.name, "name": residue.name, "atoms": atoms,
                                         "number": f"{number}{icode}", "residue_number": number,
                                         "insertion_code": icode, "leap_index": index})
        return residues
    lines = path.read_text(errors="replace").splitlines()
    residues = []
    previous = None
    for line, solvent in zip(lines, _solvent_lines(lines)):
        if _recname(line) == "ENDMDL":
            break
        if _recname(line) not in {"ATOM", "HETATM"} or solvent:
            continue
        key = (_chain(line), _resseq_field(line), _icode(line), _resname(line))
        if key != previous:
            residues.append({"chain": key[0].strip(), "name": key[3], "atoms": set(),
                             "number": key[1].strip() + key[2].strip()})
            previous = key
        residues[-1]["atoms"].add(line[12:16].strip())
    return residues


def topology_residue_chains(topology, reference: str | Path) -> dict[int, str]:
    """{residue index: source chain} of the non-solvent residues; see `topology_residue_sources`."""
    return {i: r["chain"] for i, r in topology_residue_sources(topology, reference).items()}


def topology_residue_sources(topology, reference: str | Path) -> dict[int, dict]:
    """Map final non-solvent residue indices to the input residues, checking identities.

    LEaP moves crystal waters and appends bulk solvent/ions, while preserving
    solute order. Solvent chain prefixes cannot be recovered by that rule.
    """
    reference = Path(reference)
    mapping = reference.with_name("residue_map.json")
    if (reference.name == "complex.cif" and mapping.is_file()
            and Path(getattr(topology, "name", "")).resolve() == reference.with_name("complex.parm7").resolve()):
        source = json.loads(mapping.read_text())
    else:
        source = input_solute_residues(reference)
    final = [r for r in topology.residues if not is_solvent(r.name, n_atoms=len(r.atoms))]
    if len(source) != len(final):
        raise ValueError("Input/topology solute residue count differs; cannot map chain identities")
    sources = {}
    for original, residue in zip(source, final):
        names = {atom.name for atom in residue.atoms}
        # LEaP can supply hydrogens and terminal atoms, but cannot remove or
        # rename input heavy atoms without invalidating this correspondence.
        heavy = {name for name in original["atoms"] if not name.lstrip("0123456789").startswith("H")}
        compatible = (original["name"] == residue.name
                      or original["name"] == "HIS" and residue.name in {"HID", "HIE", "HIP"}
                      or original["name"] == "CYS" and residue.name == "CYX")
        if not compatible or not heavy.issubset(names):
            raise ValueError(f"input.pdb residue {original['chain']}:{original['number']} "
                             f"does not match topology residue {residue.idx + 1}. "
                             "Run mdflow prepare again with the matching input structure.")
        if original.get("topology_index", residue.idx + 1) != residue.idx + 1:
            raise ValueError("input.pdb residue map differs from the topology. "
                             "Run mdflow prepare again with the matching input structure.")
        sources[residue.idx + 1] = original
    return sources


def chain_solute_counts(structure_path: str | Path,
                        solvent_set: Set[str] = SOLVENT_DEFAULT) -> "OrderedDict[str, int]":
    """{chain_id: number of non-solvent residues} for the first model, in order of
    first appearance; chains holding only solvent are left out. This is the
    residue numbering of the complex after ante-MMPBSA strips the solvent."""
    p = Path(structure_path)
    if p.suffix.lower() in (".cif", ".mmcif"):
        from Bio.PDB import MMCIFParser
        parser = MMCIFParser(QUIET=True)
    else:
        from Bio.PDB import PDBParser
        parser = PDBParser(QUIET=True)
    structure = parser.get_structure("structure", str(p))
    counts: "OrderedDict[str, int]" = OrderedDict()
    for model in structure:
        for chain in model:
            n = len({r.id for r in chain if not is_solvent(r.get_resname().strip(), solvent_set, len(r))})
            if n:
                counts[chain.id] = counts.get(chain.id, 0) + n
        break
    return counts


def derive_mmpbsa_masks(
    structure_path: str | Path,
    receptor_chains: Optional[List[str]] = None,
    ligand_chains: Optional[List[str]] = None,
    receptor_extra_resnames: Optional[List[str]] = None,
    *, topology=None, strip_mask: str | None = None,
) -> Dict[str, str]:
    """Residue masks for the solvent-stripped complex, built from the residue
    range each chain actually occupies.

    If receptor/ligand chains are unspecified, the FIRST chain is the receptor
    and the SECOND the ligand. Chains may be listed in any order and need not be
    contiguous; a chain named in both lists, or absent from the structure, is an
    error. `receptor_extra_resnames` puts residues with the receptor whatever
    their chain: a residue name, or CHAIN:NUMBER for one residue of the input.
    A water or salt ion that the strip mask spares by number joins the receptor.
    """
    sources = topology_residue_sources(topology, structure_path) if topology is not None else None
    residues = sources.values() if sources is not None else input_solute_residues(structure_path)
    counts = OrderedDict()
    for residue in residues:
        counts[residue["chain"]] = counts.get(residue["chain"], 0) + 1
    chain_ids = list(counts.keys())
    if not chain_ids:
        raise ValueError(f"No chains found in {structure_path}")
    rc = list(receptor_chains or chain_ids[:1])
    lc = list(ligand_chains or chain_ids[1:2])
    if not lc:
        raise ValueError(
            f"Cannot derive ligand mask: structure has only {len(chain_ids)} "
            f"chain(s) and `ligand_chains` was not specified. Set "
            f"`mmpbsa.ligand_chains` explicitly in system.yaml, or "
            f"`mmpbsa.ligand_mask` (e.g. ':LIG') if the ligand shares the "
            f"chain of the protein."
        )
    if not rc:
        raise ValueError(
            "Cannot derive receptor mask: `receptor_chains` is empty."
        )
    if not ligand_chains:
        _refuse_unclear_ligand(residues, rc, lc[0])
    unknown = [c for c in rc + lc if c not in counts]
    if unknown:
        raise ValueError(f"mmpbsa chain(s) {unknown} not among the solute chains {chain_ids} "
                         f"of {structure_path}")
    both = sorted(set(rc) & set(lc))
    if both:
        raise ValueError(f"chain(s) {both} are listed as both receptor and ligand")

    if topology is None:
        layout = [(i, r["chain"], r["name"], r["number"]) for i, r in enumerate(residues, 1)]
    else:
        from parmed.amber.mask import AmberMask
        strip_mask = strip_mask or ":WAT,HOH,Na+,Cl-"
        stripped = AmberMask(topology, strip_mask).Selection()
        spared = excluded_by_number(strip_mask)
        layout = []
        for residue in topology.residues:
            flags = [bool(stripped[a.idx]) for a in residue.atoms]
            if any(flags) and not all(flags):
                raise ValueError(f"MM/PBSA strip mask removes part of residue {residue.idx + 1}; "
                                 "partial residue stripping is unsupported")
            if all(flags):
                continue
            source = sources.get(residue.idx + 1)
            if source is None and residue.idx + 1 not in spared:
                raise ValueError(_kept_solvent(strip_mask, residue))
            layout.append((len(layout) + 1, *((source["chain"], source["name"], source["number"])
                                              if source else (rc[0], residue.name, ""))))

    extra = [str(x) for x in receptor_extra_resnames or []]
    absent = [x for x in extra if ":" in x and x not in {f"{ch}:{number}" for _, ch, _, number in layout}]
    if absent:
        raise ValueError(f"mmpbsa.receptor_extra {absent}: no such residue (CHAIN:NUMBER) in {structure_path}")
    moved = {i for i, ch, name, number in layout if name in extra or f"{ch}:{number}" in extra}
    receptor_indices = [i for i, ch, _, _ in layout if ch in rc or i in moved]
    ligand_indices = [i for i, ch, _, _ in layout if ch in lc and i not in moved]
    if not receptor_indices or not ligand_indices:
        raise ValueError("MM/PBSA stripping leaves an empty receptor or ligand")
    if set(receptor_indices) | set(ligand_indices) != {i for i, *_ in layout}:
        raise ValueError("MM/PBSA receptor and ligand must cover every retained residue")
    masks = _mmpbsa_masks(receptor_indices, ligand_indices, len(layout))
    if topology is not None:
        masks["kept"] = _kept_solvent_like(topology, stripped)
    return masks


def _refuse_unclear_ligand(residues, receptor: List[str], ligand: str) -> None:
    """The second chain is taken as the ligand only if nothing else could be meant. In a dimer with a
    substrate, it would give the energy between the subunits."""
    names, polymer, others = {}, set(), []
    for r in residues:
        names.setdefault(r["chain"], []).append(r["name"])
        if {"N", "CA", "C"} <= set(r["atoms"]) or {"C1'", "C3'", "C4'"} <= set(r["atoms"]):
            polymer.add(r["chain"])
        elif len(r["atoms"]) > 1:
            others.append(f"{r['name']} ({r['chain']}:{r['number']})")
    why = ""
    if ligand in receptor:
        why = f"chain {ligand} is the receptor"
    elif any(names[c] == names[ligand] for c in receptor):
        why = f"chains {receptor[0]} and {ligand} have the same sequence"
    elif ligand in polymer and others:
        why = f"chain {ligand} is a polymer, and the complex also holds {', '.join(others[:5])}"
    if why:
        raise ValueError(f"mmpbsa: which molecule is the ligand? {why}. Set mmpbsa.ligand_mask (e.g. ':LIG'), or "
                         "mmpbsa.receptor_chains and mmpbsa.ligand_chains")


def _kept_solvent_like(topology, stripped) -> List[str]:
    """The ions and water left after stripping, by name: ['MG 291-292', 'WA1 305']."""
    kept: Dict[str, List[int]] = {}
    for r in topology.residues:
        if (len(r.atoms) == 1 or is_water(r)) and not stripped[r.atoms[0].idx]:
            kept.setdefault(r.name, []).append(r.idx + 1)
    return [f"{name} {_ranges(numbers)}" for name, numbers in kept.items()]


def _kept_solvent(strip_mask: str, residue) -> str:
    n = residue.idx + 1
    return (f"mmpbsa.strip_mask {strip_mask!r} keeps the solvent or salt-ion residue {n} ({residue.name}); "
            f"add its name to mmpbsa.strip_mask, or spare this residue by its number if it belongs to the "
            f"receptor: ':WAT,Na+,Cl-,{residue.name}&!:{n}'")


def _mmpbsa_masks(receptor_indices: List[int], ligand_indices: List[int], n_solute: int) -> Dict:
    def _mask(indices):
        ranges = []
        for index in indices:
            if ranges and index == ranges[-1][1] + 1:
                ranges[-1][1] = index
            else:
                ranges.append([index, index])
        return ":" + ",".join(f"{start}-{end}" for start, end in ranges)

    return {
        "receptor_max": max(receptor_indices),
        "ligand_min": min(ligand_indices),
        "ligand_max": max(ligand_indices),
        "receptor_mask": _mask(receptor_indices),
        "ligand_mask": _mask(ligand_indices),
        "n_solute_residues": n_solute,
    }


def mmpbsa_masks_from_ligand_mask(topology, ligand_mask: str | None, strip_mask: str) -> Dict:
    """Residue masks for the solvent-stripped complex: `ligand_mask` selects the ligand
    residues in the full topology, and everything else the strip mask keeps is the
    receptor. A topology without chain IDs (input.parm7) has no other way."""
    if not ligand_mask:
        raise ValueError("mmpbsa.ligand_mask is required with input.parm7: the AMBER mask of the "
                         "ligand residues in the topology, e.g. ':291'")
    from parmed.amber.mask import AmberMask
    stripped = AmberMask(topology, strip_mask).Selection()
    ligand = AmberMask(topology, ligand_mask).Selection()
    receptor_indices, ligand_indices = [], []
    unknown, spared = _unknown_water(topology.residues), excluded_by_number(strip_mask)
    for residue in topology.residues:
        gone = [bool(stripped[a.idx]) for a in residue.atoms]
        chosen = [bool(ligand[a.idx]) for a in residue.atoms]
        if any(gone) and not all(gone):
            raise ValueError(f"MM/PBSA strip mask removes part of residue {residue.idx + 1}; "
                             "partial residue stripping is unsupported")
        if any(chosen) and not all(chosen):
            raise ValueError(f"mmpbsa.ligand_mask {ligand_mask!r} selects part of residue "
                             f"{residue.idx + 1} ({residue.name}); select whole residues")
        if all(gone):
            if any(chosen):
                raise ValueError(f"mmpbsa.ligand_mask {ligand_mask!r} selects residue {residue.idx + 1} "
                                 f"({residue.name}), which mmpbsa.strip_mask {strip_mask!r} removes")
            continue
        if (is_solvent(residue.name, n_atoms=len(residue.atoms)) or residue.name in unknown) \
                and residue.idx + 1 not in spared:
            raise ValueError(_kept_solvent(strip_mask, residue))
        index = len(receptor_indices) + len(ligand_indices) + 1
        (ligand_indices if all(chosen) else receptor_indices).append(index)
    if not ligand_indices:
        raise ValueError(f"mmpbsa.ligand_mask {ligand_mask!r} selects no atom of the topology")
    if not receptor_indices:
        raise ValueError(f"mmpbsa.ligand_mask {ligand_mask!r} selects every residue the strip mask "
                         "keeps, so no receptor is left")
    masks = _mmpbsa_masks(receptor_indices, ligand_indices, len(receptor_indices) + len(ligand_indices))
    masks["kept"] = _kept_solvent_like(topology, stripped)
    return masks
