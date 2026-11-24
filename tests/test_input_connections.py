from pathlib import Path

import pytest

from mdflow.topology import _check_input_connections


@pytest.mark.parametrize("record", ["SSBOND   1 CYS A    1    CYS A    2", "LINK        SG   CYS A   1                 ZN    ZN A   3"])
def test_pdb_connection_requires_explicit_topology(tmp_path, record):
    source = tmp_path / "complex.pdb"
    source.write_text(record + "\nEND\n")
    with pytest.raises(ValueError, match="bond-validated AMBER topology"):
        _check_input_connections(source)


@pytest.mark.parametrize("kind,reject", [("disulf", True), ("covale", True), ("hydrog", False), ("metalc", False)])
def test_mmcif_connection_type(tmp_path, kind, reject):
    source = tmp_path / "complex.cif"
    source.write_text("data_connections\nloop_\n_struct_conn.id\n_struct_conn.conn_type_id\n1 " + kind + "\n")
    if reject:
        with pytest.raises(ValueError, match="cannot be preserved"):
            _check_input_connections(source)
    else:
        _check_input_connections(source)


def test_bundled_trypsin_is_not_an_unbonded_success_case():
    source = Path(__file__).resolve().parents[1] / "examples/trypsin_benzamidine/complex.cif"
    with pytest.raises(ValueError, match="6 explicit"):
        _check_input_connections(source)


@pytest.mark.parametrize('second_residue', [1, 2])
def test_conect_only_inter_residue_bond_is_not_silently_lost(tmp_path, second_residue):
    source = tmp_path / 'complex.pdb'
    source.write_text(
        'HETATM99998  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n'
        f'HETATM99999  C2  LIG A{second_residue:4d}       1.500   0.000   0.000  1.00  0.00           C\n'
        'CONECT9999899999\nEND\n')
    if second_residue == 1:
        _check_input_connections(source)
    else:
        with pytest.raises(ValueError, match='bond-validated AMBER topology'):
            _check_input_connections(source)
