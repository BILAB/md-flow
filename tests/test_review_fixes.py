"""Small positive/negative controls for the assigned release-review findings."""
import importlib.util
import json
from pathlib import Path
import shutil
import os

import gemmi
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def atom(serial, name, resname, chain, number):
    record = "ATOM  " if resname in {"ALA", "GLY"} else "HETATM"
    return (f"{record}{serial:5d} {name:^4s} {resname:>3s} {chain}{number:4d}    "
            f"{serial * 3.:8.3f}{0.:8.3f}{0.:8.3f}  1.00  0.00           C\n")


def test_configured_trypsin_preserves_disulfides_and_sequence(tmp_path):
    from mdflow.topology import _check_input_connections
    example = ROOT / "examples/trypsin_benzamidine"
    spec = importlib.util.spec_from_file_location("trypsin_prepare", example / "prepare_input.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.DEST = tmp_path / "generated.cif"
    module.main()
    source = gemmi.read_structure(str(example / "complex.cif"))
    generated = gemmi.read_structure(str(module.DEST))
    configured = gemmi.read_structure(str(example / "complex_2chain.cif"))
    def ss(st):
        return [(str(c.partner1), str(c.partner2)) for c in st.connections
                if c.type == gemmi.ConnectionType.Disulf]
    assert len(ss(source)) == 6
    assert ss(generated) == ss(configured) == ss(source)
    assert generated.entities[0].full_sequence == source.entities[0].full_sequence
    original_atoms = [(r.name, str(r.seqid), a.name, tuple(a.pos)) for r in source[0][0]
                      if r.entity_type == gemmi.EntityType.Polymer for a in r]
    assert [(r.name, str(r.seqid), a.name, tuple(a.pos)) for r in generated[0][0] for a in r] == original_atoms
    for path in (module.DEST, example / "complex_2chain.cif"):
        assert len(_check_input_connections(path)) == 6


def test_author_gaps_with_continuous_source_sequence_do_not_add_ter(tmp_path):
    from mdflow.pdb import cif_to_pdb, insert_ter_against_reference
    raw = ROOT / "examples/trypsin_benzamidine/complex.cif"
    ref = tmp_path / "source.pdb"
    cif_to_pdb(raw, ref)
    before = ref.read_text()
    insert_ter_against_reference(ref, ref, tmp_path / "out.pdb")
    after = (tmp_path / "out.pdb").read_text().splitlines()
    # The six author-number gaps lie inside one continuous 223-residue polymer.
    boundaries = [after[i - 1][22:26].strip() for i, line in enumerate(after) if line.startswith("TER")]
    assert not ({"34", "67", "125", "130", "204", "217"} & set(boundaries))
    assert [l.rstrip() for l in before.splitlines() if l.startswith(("SSBOND", "LINK"))] == [
        l.rstrip() for l in after if l.startswith(("SSBOND", "LINK"))]


def test_ambiguous_author_gap_rejected_but_explicit_break_kept(tmp_path):
    from mdflow.pdb import insert_ter_against_reference
    source = tmp_path / "gap.pdb"
    source.write_text(atom(1, "CA", "ALA", "A", 1) + atom(2, "CA", "GLY", "A", 3) + "END\n")
    with pytest.raises(ValueError, match="sequence|ambiguous"):
        insert_ter_against_reference(source, source, tmp_path / "rejected.pdb")
    source.write_text(atom(1, "CA", "ALA", "A", 1) + "TER\n" + atom(2, "CA", "GLY", "A", 3) + "END\n")
    insert_ter_against_reference(source, source, tmp_path / "broken.pdb")
    assert sum(l.startswith("TER") for l in (tmp_path / "broken.pdb").read_text().splitlines()) == 1


def test_source_sequence_gap_keeps_a_real_break_with_contiguous_author_numbers(tmp_path):
    from mdflow.pdb import insert_ter_against_reference
    source = tmp_path / "source.pdb"
    source.write_text(atom(1, "CA", "ALA", "A", 1) + atom(2, "CA", "GLY", "A", 2) + "END\n")
    st = gemmi.read_structure(str(source))
    st.setup_entities()
    st[0][0][0].label_seq = 1
    st[0][0][1].label_seq = 3
    st.entities[0].full_sequence = ["ALA", "ALA", "GLY"]
    sequence = tmp_path / "sequence.cif"
    st.make_mmcif_document().write_file(str(sequence))
    target = tmp_path / "result.pdb"
    insert_ter_against_reference(source, source, target, sequence_source=sequence)
    assert target.read_text().count("TER ") == 1


def test_sequence_gap_next_to_a_disulfide_cys_keeps_its_break(tmp_path):
    """prepare renames the Cys of a disulfide to CYX before the TER pass, while the
    sequence positions come from the source, which still says CYS."""
    from mdflow.pdb import insert_ter_against_reference

    def line(serial, resname, number):
        return (f"ATOM  {serial:5d}  CA  {resname:>3s} A{number:4d}    "
                f"{serial * 3.:8.3f}{0.:8.3f}{0.:8.3f}  1.00  0.00           C\n")

    source = tmp_path / "source.pdb"
    source.write_text(line(1, "CYS", 1) + line(2, "GLY", 2) + "END\n")
    st = gemmi.read_structure(str(source))
    st.setup_entities()
    st[0][0][0].label_seq = 1
    st[0][0][1].label_seq = 3
    st.entities[0].full_sequence = ["CYS", "ALA", "GLY"]
    sequence = tmp_path / "sequence.cif"
    st.make_mmcif_document().write_file(str(sequence))
    renamed = tmp_path / "renamed.pdb"
    renamed.write_text(line(1, "CYX", 1) + line(2, "GLY", 2) + "END\n")
    target = tmp_path / "result.pdb"
    insert_ter_against_reference(renamed, renamed, target, sequence_source=sequence)
    assert target.read_text().count("TER ") == 1


def interleaved(tmp_path):
    source = tmp_path / "complex_orig.pdb"
    source.write_text(atom(1, "CA", "ALA", "A", 1) + atom(2, "O", "HOH", "A", 2)
                      + "TER\n" + atom(3, "C1", "LIG", "B", 1) + "TER\n"
                      + atom(4, "P", "ATP", "A", 10) + "END\n")
    return source


@pytest.mark.parametrize("format", ["pdb", "cif"])
def test_interleaved_chain_masks_follow_file_order(tmp_path, format):
    from mdflow.pdb import derive_mmpbsa_masks
    source = interleaved(tmp_path)
    if format == "cif":
        st = gemmi.read_structure(str(source))
        st.setup_entities()
        source = tmp_path / "source.cif"
        st.make_mmcif_document().write_file(str(source))
    masks = derive_mmpbsa_masks(source, ["A"], ["B"])
    # gemmi's CIF conversion groups the repeated A chain. PDB input retains
    # file order; pipeline must therefore pass complex_orig.pdb after prepare.
    assert masks["ligand_mask"] == (":2-2" if format == "pdb" else ":3-3")
    assert masks["receptor_mask"] == (":1-1,3-3" if format == "pdb" else ":1-2")


def test_crystal_water_does_not_shift_chain_prefix(tmp_path):
    import parmed as pmd
    from mdflow import restraints
    from mdflow.pdb import topology_residue_chains
    source = interleaved(tmp_path)
    top = pmd.Structure()
    for name, residue in [("CA", "ALA"), ("C1", "LIG"), ("P", "ATP"), ("O", "WAT")]:
        top.add_atom(pmd.Atom(name=name), residue, len(top.residues) + 1)
    chains = topology_residue_chains(top, source)
    assert restraints._resolve_atom_index(top, "B:2@C1", chains) == 2
    assert restraints._resolve_atom_index(top, "A:3@P", chains) == 3
    with pytest.raises(ValueError, match="chain 'B'"):
        restraints._resolve_atom_index(top, "A:2@C1", chains)
    with pytest.raises(ValueError, match="not in the input"):
        restraints._resolve_atom_index(top, "A:4@O", chains)


def test_emit_disang_checks_final_chain_mapping_with_real_topology(tmp_path):
    from test_analysis_sampling_report import _synthetic
    from mdflow.restraints import emit_disang
    _synthetic(tmp_path)
    reference = tmp_path / "complex_orig.pdb"
    reference.write_text(atom(1, "CA", "ALA", "A", 1) + atom(2, "O", "HOH", "A", 99)
                         + "".join(atom(i + 1, "CA", "ALA", "A", i) for i in range(2, 5))
                         + "TER\n" + atom(6, "C1", "LIG", "B", 1)
                         + atom(7, "C2", "LIG", "B", 1) + "END\n")
    out = tmp_path / "disang.rst"
    assert emit_disang([{"atoms": ["A:1@CA", "B:5@C1"]}], tmp_path / "complex.parm7", out) == 1
    assert "iat=1,5," in out.read_text()
    with pytest.raises(ValueError, match="chain 'B'"):
        emit_disang([{"atoms": ["A:1@CA", "A:5@C1"]}], tmp_path / "complex.parm7", out)


def test_custom_strip_uses_atom_mapping_and_rejects_partial_residue(tmp_path):
    import parmed as pmd
    from mdflow.pdb import derive_mmpbsa_masks
    source = interleaved(tmp_path)
    top = pmd.Structure()
    for name, residue, number in [("CA", "ALA", 1), ("C1", "LIG", 2), ("C2", "LIG", 2),
                                   ("P", "ATP", 3), ("O", "WAT", 4)]:
        top.add_atom(pmd.Atom(name=name), residue, number)
    mask = derive_mmpbsa_masks(source, ["A"], ["B"], topology=top, strip_mask=":ATP,WAT")
    assert mask["ligand_mask"] == ":2-2" and mask["receptor_mask"] == ":1-1"
    with pytest.raises(ValueError, match="partial|part of"):
        derive_mmpbsa_masks(source, ["A"], ["B"], topology=top, strip_mask="@C2")
    with pytest.raises(ValueError, match="empty receptor or ligand"):
        derive_mmpbsa_masks(source, ["A"], ["B"], ["LIG"], topology=top, strip_mask=":WAT")


@pytest.fixture
def completed_analysis(tmp_path):
    from test_analysis_sampling_report import _synthetic
    from mdflow.analysis import run_analysis
    path, config = _synthetic(tmp_path)
    out = tmp_path / "analysis"
    result = run_analysis(path, out)
    return tmp_path, path, config, out, result


def test_exported_manifest_resolves_after_move(completed_analysis):
    from mdflow.analysis import file_hash
    from mdflow.report import write_report
    from mdflow.sampling import sample_snapshots
    tmp_path, _, _, out, _ = completed_analysis
    sampling = tmp_path / "sampled"
    original = sample_snapshots(out, sampling, method="cluster", count=2, seed=11)
    bundle = tmp_path / "bundle"
    bundle.mkdir()
    report = write_report(out, bundle / "report.html", sampling_dir=sampling)
    moved = tmp_path / "moved"
    shutil.move(str(bundle), moved)
    assets = moved / Path(report["assets"]).name
    exported = json.loads((assets / "manifest.json").read_text())
    for before, after in zip(original["snapshots"], exported["snapshots"]):
        for key, hashkey in (("coordinates", "coordinate_sha256"), ("pdb", "pdb_sha256")):
            assert not Path(after[key]).is_absolute()
            assert file_hash(assets / after[key]) == before[hashkey] == after[hashkey]
        assert {k: v for k, v in after.items() if k not in {"coordinates", "pdb"}} == {
            k: v for k, v in before.items() if k not in {"coordinates", "pdb"}}
    assert (assets / "pca.json").is_file()
    assert (assets / "atom_mapping.json").read_bytes() == (sampling / "atom_mapping.json").read_bytes()
    assert (assets / "selected.parm7").read_bytes() == (sampling / "selected.parm7").read_bytes()


def write_segment(directory, stem="md", start=0., steps=40, natoms=9):
    from parmed.amber import Rst7, NetCDFTraj
    directory.mkdir(exist_ok=True)
    end = start + steps * .002
    (directory / f"{stem}.in").write_text(f"&cntrl nstlim={steps}, dt=.002, ntwx=10, /\n")
    (directory / f"{stem}.out").write_text(
        f" NSTEP = {steps} TIME(PS) = {end:.6f}\n| Total wall time: 1 second\n")
    restart = Rst7(natom=natoms, time=end)
    restart.time = end  # ParmEd's constructor ignores its time argument.
    restart.coordinates = np.zeros((natoms, 3))
    restart.write(str(directory / f"{stem}.rst7"))
    trajectory = NetCDFTraj.open_new(str(directory / f"{stem}.nc"), natoms, box=False)
    for index in range(steps // 10):
        trajectory.add_coordinates(np.zeros((natoms, 3)))
        trajectory.add_time(start + (index + 1) * .02)
    trajectory.close()


@pytest.mark.parametrize("damage", ["none", "missing", "empty", "garbage", "nan", "truncated", "atoms", "step", "time", "error"])
def test_production_requires_actual_frames_steps_and_times(tmp_path, damage):
    from mdflow.pipeline import _prod_complete
    directory = tmp_path / "f_pr"
    write_segment(directory)
    path = directory / "md.nc"
    if damage == "missing":
        path.unlink()
    elif damage == "empty":
        path.write_bytes(b"")
    elif damage == "garbage":
        path.write_bytes(b"not a NetCDF trajectory")
    elif damage == "nan":
        from scipy.io import netcdf_file
        with netcdf_file(str(path), "a", mmap=False) as nc:
            nc.variables["coordinates"][1, 0, 0] = float("nan")
    elif damage in {"truncated", "atoms", "time"}:
        if damage == "truncated":
            write_segment(directory, steps=20)
            (directory / "md.in").write_text("&cntrl nstlim=40, dt=.002, ntwx=10, /\n")
            (directory / "md.out").write_text("NSTEP = 40 TIME(PS) = .08\nTotal wall time\n")
            from parmed.amber import Rst7
            rst = Rst7.open(str(directory / "md.rst7"))
            rst.time = .08
            rst.write(str(directory / "md.rst7"))
        elif damage == "atoms":
            from parmed.amber import NetCDFTraj
            path.unlink()
            nc = NetCDFTraj.open_new(str(path), 8, box=False)
            for i in range(4):
                nc.add_coordinates(np.zeros((8, 3)))
                nc.add_time((i + 1) * .02)
            nc.close()
        else:
            from scipy.io import netcdf_file
            with netcdf_file(str(path), "a", mmap=False) as nc:
                nc.variables["time"][2] = .01
    elif damage == "step":
        (directory / "md.out").write_text("NSTEP = 20 TIME(PS) = .08\nTotal wall time\n")
    elif damage == "error":
        with (directory / "md.out").open("a") as stream:
            stream.write("ERROR: engine failed\n")
    assert _prod_complete(directory, {"md": {"production": {"split_segments": 1}}}) is (damage == "none")


def test_real_concat_preserves_native_frame_order(tmp_path):
    from test_analysis_sampling_report import _synthetic
    from mdflow.production import _concat_segments, production_complete
    from mdflow.analysis import _nc
    _synthetic(tmp_path)
    directory = tmp_path / "f_pr"
    write_segment(directory, "md1")
    write_segment(directory, "md2", start=.08)
    _concat_segments(directory, tmp_path / "complex.parm7", ["md1", "md2"])
    assert production_complete(directory, {"md": {"production": {"split_segments": 2}}})
    with _nc(directory / "md.nc") as variables:
        np.testing.assert_allclose(variables["time"][:], np.arange(1, 9) * .02)


def test_production_resume_rebuilds_bad_join_and_reruns_only_bad_native_segment(tmp_path, monkeypatch):
    import re
    from test_analysis_sampling_report import _synthetic
    from mdflow import production
    from mdflow.config import _default_config
    from parmed.amber import Rst7
    _synthetic(tmp_path)
    write_segment(tmp_path, "prior")
    cfg = _default_config()
    cfg["md"]["production"].update(total_steps=80, split_segments=2, ntwx=10)
    calls = []
    def fake_engine(cmd, directory):
        stem = cmd[cmd.index("-o") + 1][:-4]
        text = (directory / f"{stem}.in").read_text()
        start = Rst7.open(cmd[cmd.index("-c") + 1]).time
        steps = int(re.search(r"nstlim\s*=\s*(\d+)", text)[1])
        write_segment(directory, stem, start=start, steps=steps)
        (directory / f"{stem}.in").write_text(text)
        calls.append(stem)
    monkeypatch.setattr(production, "_run", fake_engine)
    monkeypatch.setattr(production, "_engine", lambda cfg: ["synthetic-engine"])
    args = (cfg, tmp_path, tmp_path / "complex.parm7", tmp_path / "prior.rst7")
    production.run_production(*args)
    directory = tmp_path / "f_pr"
    assert calls == ["md1", "md2"]
    (directory / "md.nc").write_bytes(b"")
    production.run_production(*args)
    assert calls == ["md1", "md2"] and production.production_complete(directory, cfg)
    (directory / "md2.nc").write_bytes(b"")
    production.run_production(*args)
    assert calls == ["md1", "md2", "md2"] and production.production_complete(directory, cfg)


def test_zero_exit_cpptraj_error_does_not_promote_output(tmp_path, monkeypatch):
    from mdflow.production import _concat_segments
    directory = tmp_path / "f_pr"
    write_segment(directory, "md1")
    write_segment(directory, "md2", start=.08)
    (directory / "md.nc").write_bytes(b"KEEP previous joined file")
    executable = tmp_path / "cpptraj"
    executable.write_text("#!/bin/sh\necho 'Error: synthetic zero-exit failure'\nprintf broken > md.nc.part\nexit 0\n")
    executable.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    with pytest.raises(RuntimeError, match="cpptraj failed"):
        _concat_segments(directory, tmp_path / "complex.parm7", ["md1", "md2"])
    assert (directory / "md.nc").read_bytes() == b"KEEP previous joined file"
    assert "Error: synthetic" in (directory / "concat.cpptraj.log").read_text()


def test_zero_exit_truncated_concat_does_not_promote_output(tmp_path, monkeypatch):
    from mdflow.production import _concat_segments
    directory = tmp_path / "f_pr"
    write_segment(directory, "md1")
    write_segment(directory, "md2", start=.08)
    (directory / "md.nc").write_bytes(b"KEEP previous joined file")
    executable = tmp_path / "cpptraj"
    executable.write_text("#!/bin/sh\ncp md1.nc md.nc.part\nexit 0\n")
    executable.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    with pytest.raises(ValueError, match="frame count"):
        _concat_segments(directory, tmp_path / "complex.parm7", ["md1", "md2"])
    assert (directory / "md.nc").read_bytes() == b"KEEP previous joined file"


