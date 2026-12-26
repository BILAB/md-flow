"""Lightweight tests for pdb / restraints / config helpers.

These run without AMBER / GROMACS so they pass in CI even on a workstation."""
from __future__ import annotations

import textwrap
from pathlib import Path



def test_derive_mmpbsa_masks(tmp_path: Path) -> None:
    from mdflow.pdb import derive_mmpbsa_masks
    pdb = tmp_path / "complex.pdb"
    # 5 residues in A, 3 in B
    body = []
    serial = 1
    for resnum in range(1, 6):
        body.append(f"ATOM  {serial:5d}  CA  ALA A{resnum:4d}       0.000   0.000   0.000  1.00  0.00")
        serial += 1
    body.append("TER")
    for resnum in range(1, 4):
        body.append(f"ATOM  {serial:5d}  CA  GLY B{resnum:4d}       0.000   0.000   0.000  1.00  0.00")
        serial += 1
    pdb.write_text("\n".join(body) + "\nEND\n")
    m = derive_mmpbsa_masks(pdb, receptor_chains=["A"], ligand_chains=["B"])
    assert m["receptor_max"] == 5
    assert m["ligand_min"] == 6
    assert m["ligand_max"] == 8
    assert m["receptor_mask"] == ":1-5"
    assert m["ligand_mask"] == ":6-8"


def test_load_config_defaults_merge(tmp_path: Path) -> None:
    from mdflow.config import load_config
    yml = tmp_path / "system.yaml"
    yml.write_text("input:\n  pdb: complex.cif\nhpc:\n  site: local\n")
    cfg = load_config(yml)
    assert cfg["input"]["pdb"] == "complex.cif"
    assert cfg["forcefield"]["protein"] == "ff19SB"      # default
    assert cfg["mmpbsa"]["igb"] == 8
    assert cfg["md"]["production"]["total_steps"] == 100000000


def test_load_config_user_override(tmp_path: Path) -> None:
    from mdflow.config import load_config
    yml = tmp_path / "s.yaml"
    yml.write_text("""\
input: { pdb: x.pdb }
md:
  production: { total_steps: 1000 }
mmpbsa: { igb: 5, saltcon: 0.10 }
""")
    cfg = load_config(yml)
    assert cfg["md"]["production"]["total_steps"] == 1000
    assert cfg["mmpbsa"]["igb"] == 5
    assert cfg["mmpbsa"]["saltcon"] == 0.10
    # untouched defaults still present
    assert cfg["mmpbsa"]["interval"] == 1
    # the radii follow the GB model that was chosen
    assert cfg["mmpbsa"]["radii"] == "mbondi2"


def test_render_min_template() -> None:
    from mdflow.render import render
    text = render("min1.in.j2", {
        "nmropt": 0, "disang": "", "dumpave": "",
        "maxcyc": 200, "ncyc": 100, "nstlim": 200,
        "ntpr": 20, "ntwr": 2000, "ibelly": 1, "bellymask": ":WAT,Na+,Cl-",
    })
    assert "imin=1" in text
    assert "ibelly=1" in text
    assert "maxcyc=200" in text
    assert "bellymask=':WAT,Na+,Cl-'" in text


def test_render_eq_with_restraints() -> None:
    from mdflow.render import render
    text = render("eq_nvt.in.j2", {
        "nstlim": 1000, "dt": 0.002, "cut": 10.0, "gamma_ln": 2.0, "barostat": 2,
        "ntpr": 500, "ntwx": 500, "ntwr": 500, "ig": -1,
        "temp_init": 100.0, "temp_final": 300.0,
        "restraint_mask": ":1-100 & !@H=", "restraint_wt": 10.0,
        "nmropt": 1, "disang": "disang.rst", "dumpave": "dist.dat",
    })
    assert "DISANG=disang.rst" in text
    assert "DUMPAVE=dist.dat" in text
    assert "nmropt=1" in text


def test_segment_steps() -> None:
    from mdflow.production import _segment_steps
    assert _segment_steps(1000, 1) == [1000]
    assert _segment_steps(1000, 4) == [250, 250, 250, 250]
    assert sum(_segment_steps(1003, 5)) == 1003


def test_site_profile_local_loads() -> None:
    from mdflow.sites import load_site
    site = load_site("local")
    assert site["scheduler"] == "local"
    # local profile assumes amber.sh / conda are pre-loaded by the user
    assert site["amber_sh"] is None
    assert site["conda_env"] is None


def test_render_pbs_script() -> None:
    from mdflow.sites import load_site
    from mdflow.sites.runner import render_submit_script
    from pathlib import Path
    site = load_site("pbs")
    text = render_submit_script(site, Path("/tmp/system"), Path("/tmp/system/system.yaml"),
                                jobname="t1", stages="all")
    assert "#PBS -N t1" in text
    assert "set -eo pipefail" in text
    assert "mdflow run -c " in text
    assert "PERL5LIB" in text


def test_solute_residue_count_skips_solvent(tmp_path: Path) -> None:
    """The restraint mask is sized from this, so crystal waters and ions must not
    count."""
    from mdflow.pdb import solute_residue_count
    pdb = tmp_path / "solvated.pdb"
    pdb.write_text(textwrap.dedent("""\
        ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00
        ATOM      2  CA  GLY A   2       1.000   0.000   0.000  1.00  0.00
        TER
        HETATM    3  PA  ATP A   3       2.000   0.000   0.000  1.00  0.00
        TER
        HETATM    4  O   WAT A   4       3.000   0.000   0.000  1.00  0.00
        HETATM    5  O   HOH A   5       4.000   0.000   0.000  1.00  0.00
        HETATM    6 Na+  Na+ A   6       5.000   0.000   0.000  1.00  0.00
        HETATM    7 Cl-  Cl- A   7       6.000   0.000   0.000  1.00  0.00
        END
    """))
    assert solute_residue_count(pdb) == 3      # 2 protein + ATP


def test_emit_disang_angle_takes_three_atoms(tmp_path: Path, monkeypatch) -> None:
    """Three atoms must emit a three-index iat; a 1-3 distance surrogate cannot
    hold an angle whose legs are being sampled."""
    from mdflow import restraints as rlib

    class _Atom:
        def __init__(self, name, res_idx):
            self.name = name
            self.residue = type("R", (), {"idx": res_idx})()

    class _Parm:
        atoms = [_Atom("CAH", 0), _Atom("C66", 0), _Atom("O44", 0)]

    # emit_disang imports _evict_amber_parmed from topology INSIDE the function, and
    # that helper drops "parmed" from sys.modules -- which would also drop the stub
    # below. Patch it where it is defined, not where it is used.
    import sys, types
    monkeypatch.setattr("mdflow.topology._evict_amber_parmed", lambda: None)
    fake = types.ModuleType("parmed")
    fake.load_file = lambda *a, **k: _Parm()
    monkeypatch.setitem(sys.modules, "parmed", fake)

    out = tmp_path / "disang.rst"
    n = rlib.emit_disang([
        {"atoms": [":1@CAH", ":1@C66"], "r3": 3.6, "k": 10.0},
        {"atoms": [":1@O44", ":1@C66", ":1@CAH"],
         "r1": 0.0, "r2": 85.0, "r3": 135.0, "r4": 180.0, "k": 100.0},
    ], "ignored.parm7", out)
    text = out.read_text()
    assert n == 2
    assert "iat=1,2," in text                      # distance
    assert "iat=3,2,1," in text                    # angle, vertex in the middle
    assert "r2=85.0, r3=135.0" in text
    assert "rk2=100.0" in text


def test_emit_disang_rejects_four_atoms(tmp_path: Path, monkeypatch) -> None:
    from mdflow import restraints as rlib
    import sys, types, pytest
    monkeypatch.setattr("mdflow.topology._evict_amber_parmed", lambda: None)
    fake = types.ModuleType("parmed")
    fake.load_file = lambda *a, **k: type("P", (), {"atoms": []})()
    monkeypatch.setitem(sys.modules, "parmed", fake)
    with pytest.raises(ValueError):
        rlib.emit_disang([{"atoms": ["a", "b", "c", "d"]}], "x.parm7", tmp_path / "d.rst")


def test_residue_counts_keep_ligand_sharing_a_residue_number(tmp_path: Path) -> None:
    """A ligand written with the same chain and number as a protein residue is a
    separate residue; dropping the hetero flag counted the pair as one."""
    from mdflow.pdb import SOLVENT_DEFAULT, parse_reference_solute_and_ter, solute_residue_count
    pdb = tmp_path / "same_number.pdb"
    pdb.write_text(textwrap.dedent("""\
        ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
        HETATM    2  C1  LIG A   1       3.000   0.000   0.000  1.00  0.00           C
        HETATM    3  O   HOH A   2       6.000   0.000   0.000  1.00  0.00           O
        END
    """))
    assert solute_residue_count(pdb) == 2
    sol, _ = parse_reference_solute_and_ter(pdb.read_text().splitlines(True), SOLVENT_DEFAULT)
    assert [r.resname_field for r in sol] == ["ALA", "LIG"]


def test_mmpbsa_masks_follow_actual_chain_ranges(tmp_path: Path) -> None:
    """The receptor mask was always `:1-<last receptor residue>`, so a ligand chain
    placed before the receptor fell inside it; crystal waters were counted although
    ante-MMPBSA strips them, shifting the ligand range."""
    import pytest
    from mdflow.pdb import derive_mmpbsa_masks
    pdb = tmp_path / "lig_first.pdb"
    pdb.write_text(textwrap.dedent("""\
        HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C
        TER
        ATOM      2  CA  ALA A   1       3.000   0.000   0.000  1.00  0.00           C
        ATOM      3  CA  GLY A   2       6.000   0.000   0.000  1.00  0.00           C
        HETATM    4  O   HOH A   3       9.000   0.000   0.000  1.00  0.00           O
        TER
        HETATM    5  C1  LG2 B   1      12.000   0.000   0.000  1.00  0.00           C
        END
    """))
    m = derive_mmpbsa_masks(pdb, receptor_chains=["A"], ligand_chains=["L", "B"])
    assert m["receptor_mask"] == ":2-3"
    assert m["ligand_mask"] == ":1-1,4-4"
    with pytest.raises(ValueError, match="not among"):
        derive_mmpbsa_masks(pdb, receptor_chains=["A"], ligand_chains=["Z"])
    with pytest.raises(ValueError, match="both receptor and ligand"):
        derive_mmpbsa_masks(pdb, receptor_chains=["A"], ligand_chains=["A"])


def test_restraint_chain_prefix_is_checked(tmp_path: Path, monkeypatch) -> None:
    """`A:11@OG`, `B:11@OG` and `TYPO:11@OG` all resolved to the same atom: the
    prefix was parsed and dropped."""
    import sys, types
    import pytest
    from mdflow import restraints as rlib

    class _Atom:
        def __init__(self, name, res_idx):
            self.name = name
            self.residue = type("R", (), {"idx": res_idx})()

    class _Parm:   # residues 1, 2 = chain A; 3 = ligand chain B; 4 = water added later
        atoms = [_Atom("CA", 0), _Atom("CA", 1), _Atom("C1", 2), _Atom("O", 3)]

    # Supply the final residue identities for the chain-mapping check.
    _Parm.residues = [a.residue for a in _Parm.atoms]
    for residue, name, atom in zip(_Parm.residues, ["ALA", "GLY", "LIG", "WAT"], _Parm.atoms):
        residue.name, residue.atoms = name, [atom]

    monkeypatch.setattr("mdflow.topology._evict_amber_parmed", lambda: None)
    fake = types.ModuleType("parmed")
    fake.load_file = lambda *a, **k: _Parm()
    monkeypatch.setitem(sys.modules, "parmed", fake)
    ref = tmp_path / "complex_orig.pdb"
    ref.write_text(textwrap.dedent("""\
        ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
        ATOM      2  CA  GLY A   2       3.000   0.000   0.000  1.00  0.00           C
        TER
        HETATM    3  C1  LIG B   1       6.000   0.000   0.000  1.00  0.00           C
        END
    """))
    out = tmp_path / "disang.rst"
    assert rlib.emit_disang([{"atoms": ["A:1@CA", "B:3@C1"]}], tmp_path / "x.parm7", out) == 1
    assert "iat=1,3," in out.read_text()
    assert rlib.emit_disang([{"atoms": [":4@O", ":3@C1"]}], tmp_path / "x.parm7", out) == 1
    for bad, msg in (("B:1@CA", "is in chain 'A'"), ("TYPO:1@CA", "is in chain 'A'"),
                     ("A:4@O", "not in the input structure")):
        with pytest.raises(ValueError, match=msg):
            rlib.emit_disang([{"atoms": [bad, ":3@C1"]}], tmp_path / "x.parm7", out)


def test_ter_follows_the_chains_of_a_pdb_that_lists_a_ligand_after_another_chain(tmp_path: Path) -> None:
    """wwPDB layout: chain A, chain B, then a hetero group that belongs to chain A. A second
    TER pass that counted residues per chain with Bio.PDB (which merges the ligand into A,
    A=4 B=3) put a TER after the first residue of chain B; tleap then capped B1 as a
    C-terminus and B2 as an N-terminus without any error. Only the reference-based pass remains."""
    import inspect

    from mdflow import pdb as pdblib
    from mdflow import topology

    def res(serial, name, chain, num, het=False):
        rec = "HETATM" if het else "ATOM  "
        return (f"{rec}{serial:5d}  CA  {name:>3s} {chain}{num:4d}    {serial * 3.8:8.3f}"
                f"   0.000   0.000  1.00  0.00           C\n")
    lines = [res(i, "ALA", "A", i) for i in (1, 2, 3)] + ["TER\n"]
    lines += [res(i, "ALA", "B", i - 3) for i in (4, 5, 6)] + ["TER\n"]
    lines += [res(7, "LIG", "A", 201, het=True), "END\n"]
    ref = tmp_path / "orig.pdb"
    ref.write_text("".join(lines))
    tgt = tmp_path / "ionized.pdb"
    tgt.write_text("".join(ln for ln in lines if not ln.startswith("TER")))
    pdblib.insert_ter_against_reference(ref, tgt, tgt)
    out = tgt.read_text().splitlines()
    ter_after = [(out[i - 1][21], int(out[i - 1][22:26])) for i, ln in enumerate(out) if ln.startswith("TER")]
    assert ter_after == [("A", 3), ("B", 3)]              # the ends of the chains, nowhere else
    b_rows = [i for i, ln in enumerate(out) if ln.startswith("ATOM") and ln[21] == "B"]
    assert not any(out[i].startswith("TER") for i in range(b_rows[0], b_rows[-1]))   # chain B is whole
    assert not hasattr(pdblib, "insert_ter_by_chain_boundaries")
    assert "insert_ter_by_chain_boundaries" not in inspect.getsource(topology)


def test_parm_residue_names_and_the_solute_prefix_check(tmp_path: Path) -> None:
    import pytest

    from mdflow.pdb import check_solute_prefix, parm_residue_names
    parm = tmp_path / "x.parm7"
    names = ["ALA"] * 22 + ["LIG", "Na+", "Cl-"] + ["WAT"] * 3          # two label lines
    rows = ["".join(f"{n:<4s}" for n in names[i:i + 20]) for i in range(0, len(names), 20)]
    parm.write_text("%FLAG RESIDUE_LABEL\n%FORMAT(20a4)\n" + "\n".join(rows) + "\n%FLAG ATOM_NAME\n")
    assert parm_residue_names(parm) == names
    check_solute_prefix(parm, 23)                       # ALA x22 + LIG, then ions and water
    with pytest.raises(ValueError, match=r"residue 24 \(Na\+\)"):
        check_solute_prefix(parm, 24)                   # the mask would cover an ion
    odd = tmp_path / "odd.parm7"                        # an ion name outside the solvent set, after the solute
    odd.write_text("%FLAG RESIDUE_LABEL\n%FORMAT(20a4)\nALA LIG RB  WAT \n%FLAG ATOM_NAME\n")
    check_solute_prefix(odd, 2)


def test_a_water_model_other_than_opc_needs_its_box_and_frcmods(tmp_path: Path) -> None:
    """`water: tip3p` alone left the OPC box and OPC frcmods in place: a mixed model, no error."""
    import pytest
    from mdflow.config import load_config
    yml = tmp_path / "system.yaml"
    yml.write_text("input: { pdb: complex.cif }\nforcefield: { water: tip3p }\n")
    with pytest.raises(ValueError, match="water_box, water_frcmod, ions_frcmod .*TIP3PBOX"):
        load_config(yml)
    yml.write_text("input: { pdb: complex.cif }\nforcefield: { water: tip3p, water_box: TIP3PBOX }\n")
    with pytest.raises(ValueError, match="water_frcmod, ions_frcmod still name"):
        load_config(yml)
    yml.write_text("input: { pdb: complex.cif }\nforcefield: { water: tip3p, water_box: TIP3PBOX, "
                   "water_frcmod: frcmod.tip3p, ions_frcmod: frcmod.ionsjc_tip3p }\n")
    assert load_config(yml)["forcefield"]["water_box"] == "TIP3PBOX"
    yml.write_text("input: { pdb: complex.cif }\nforcefield: { water: opc }\n")          # the default
    assert load_config(yml)["forcefield"]["water_box"] == "OPCBOX"
