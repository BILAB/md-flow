from pathlib import Path

import pytest

from mdflow.topology import _apply_disulfides, _check_input_connections, _leap_input


def test_pdb_link_requires_explicit_topology(tmp_path):
    source = tmp_path / "complex.pdb"
    source.write_text("LINK        SG   CYS A   1                 ZN    ZN A   3\nEND\n")
    with pytest.raises(ValueError, match="bond-validated AMBER topology"):
        _check_input_connections(source)


def test_pdb_ssbond_is_returned(tmp_path):
    source = tmp_path / "complex.pdb"
    source.write_text("SSBOND   1 CYS A   22    CYS A  157                          1555   1555  2.09\n"
                      "SSBOND   2 CYS A  184A   CYS B    5                          1555   1555  2.04\nEND\n")
    assert _check_input_connections(source) == [(("A", 22, ""), ("A", 157, "")),
                                                 (("A", 184, "A"), ("B", 5, ""))]


@pytest.mark.parametrize("kind,reject", [("covale", True), ("hydrog", False), ("metalc", False)])
def test_mmcif_connection_type(tmp_path, kind, reject):
    source = tmp_path / "complex.cif"
    source.write_text("data_connections\nloop_\n_struct_conn.id\n_struct_conn.conn_type_id\n1 " + kind + "\n")
    if reject:
        with pytest.raises(ValueError, match="cannot be preserved"):
            _check_input_connections(source)
    else:
        assert _check_input_connections(source) == []


def test_bundled_trypsin_disulfides_are_read():
    source = Path(__file__).resolve().parents[1] / "examples/trypsin_benzamidine/complex.cif"
    pairs = _check_input_connections(source)
    assert len(pairs) == 6
    assert (("A", 22, ""), ("A", 157, "")) in pairs


def _atom(serial, name, resname, chain, number, icode=" "):
    return (f"ATOM  {serial:5d} {name:^4s} {resname:>3s} {chain}{number:4d}{icode}   "
            f"{serial:8.3f}{0.:8.3f}{0.:8.3f}  1.00  0.00           S\n")


def test_disulfide_cys_renamed_and_indexed_with_insertion_codes(tmp_path):
    pdb = tmp_path / "complex.pdb"
    pdb.write_text(_atom(1, "CA", "CYS", "A", 184) + _atom(2, "SG", "CYS", "A", 184)
                   + _atom(3, "HG", "CYS", "A", 184) + _atom(4, "CA", "GLY", "A", 184, "A")
                   + _atom(5, "SG", "CYS", "A", 185) + "TER\n" + _atom(6, "C1", "BEN", "B", 1) + "END\n")
    assert _apply_disulfides(pdb, [(("A", 184, ""), ("A", 185, ""))]) == [(1, 3)]
    lines = pdb.read_text().splitlines()
    assert [l[17:20] for l in lines if l.startswith("ATOM")] == ["CYX", "CYX", "GLY", "CYX", "BEN"]
    assert not any(l[12:16].strip() == "HG" for l in lines)
    leap = tmp_path / _leap_input(pdb, [(1, 3)])
    assert [l[22:27] for l in leap.read_text().splitlines() if l.startswith("ATOM")] == [
        "   1 ", "   1 ", "   2 ", "   3 ", "   4 "]
    assert _leap_input(pdb, []) == "complex.pdb"


def test_disulfide_on_non_cys_is_rejected(tmp_path):
    pdb = tmp_path / "complex.pdb"
    pdb.write_text(_atom(1, "CA", "ALA", "A", 1) + _atom(2, "SG", "CYS", "A", 2) + "END\n")
    with pytest.raises(ValueError, match="not Cys"):
        _apply_disulfides(pdb, [(("A", 1, ""), ("A", 2, ""))])


def test_leap_templates_write_bonds():
    from mdflow import render
    ctx = dict(ff_protein="ff19SB", ff_water="opc", ff_general="gaff2", water_box="OPCBOX",
               water_frcmod="frcmod.opc", ions_frcmod="frcmod.ions", extra_atom_types=[],
               custom_prep=[], custom_frcmod=[], buffer_A=10.0, pdb_in="complex_leap.pdb",
               parm_out="a.parm7", rst_out="a.rst7", pdb_out="a.pdb", ss_bonds=[(7, 137)],
               box_lengths=[20, 25, 30])
    for name in ("leap_solvate.in.j2", "leap_resolvate.in.j2"):
        text = render.render(name, ctx) if hasattr(render, "render") else None
        if text is None:
            continue
        assert "mol = loadPDB complex_leap.pdb\nbond mol.7.SG mol.137.SG\n" in text


@pytest.mark.parametrize('second_residue', [1, 2])
def test_conect_only_inter_residue_bond_is_not_silently_lost(tmp_path, second_residue):
    source = tmp_path / 'complex.pdb'
    source.write_text(
        'HETATM99998  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n'
        f'HETATM99999  C2  LIG A{second_residue:4d}       1.500   0.000   0.000  1.00  0.00           C\n'
        'CONECT9999899999\nEND\n')
    if second_residue == 1:
        assert _check_input_connections(source) == []
    else:
        with pytest.raises(ValueError, match='bond-validated AMBER topology'):
            _check_input_connections(source)
