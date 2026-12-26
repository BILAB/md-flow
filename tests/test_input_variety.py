"""Salt, water, disulfides, cofactors and trajectories other than the usual ones."""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest
from example_files import mmpbsa_results, trajectory

from test_parm7_input import _config, _fake_engines, _restart, _system

WATER = [("O", 8), ("H1", 1), ("H2", 1)]


def _parm(path: Path, residues) -> Path:
    """A parm7 whose residues are (name, [(atom name, atomic number), ...]) or a name of one carbon."""
    import parmed as pmd
    from parmed.amber import AmberParm
    from parmed.topologyobjects import AtomType
    top = pmd.Structure()
    for n, entry in enumerate(residues, start=1):
        name, atoms = entry if isinstance(entry, tuple) else (entry, [("CA", 6)])
        for atom_name, z in atoms:
            kind = AtomType(f"T{z}", z, 12.01, z)
            kind.set_lj_params(0.1, 1.5)
            atom = pmd.Atom(name=atom_name, type=f"T{z}", mass=12.01, atomic_number=z, charge=0.0)
            atom.atom_type = kind
            top.add_atom(atom, name, n)
    top.box = [30, 30, 30, 90, 90, 90]
    top.coordinates = np.arange(3 * len(top.atoms), dtype=float).reshape(-1, 3)
    path.unlink(missing_ok=True)
    AmberParm.from_structure(top).save(str(path))
    return path


def _line(i, name, res, chain, n, icode=" "):
    return (f"ATOM  {i:5d} {name:^4s} {res:>3s} {chain}{n:4d}{icode}   {float(i):8.3f}{0:8.3f}{0:8.3f}"
            f"  1.00  0.00\n")


# ---------------------------------------------------------------- names and masks


def test_default_masks_cover_the_solvent_of_the_topology(tmp_path: Path) -> None:
    from mdflow.defaults import DEFAULT_MIN
    from mdflow.pdb import solvent_mask
    default = DEFAULT_MIN["stage1"]["bellymask"]

    def mask(*residues):
        return solvent_mask(_parm(tmp_path / "s.parm7", residues), default)
    assert mask("ALA", "WAT", "Na+", "Cl-") == default          # earlier runs keep their input files
    assert mask("ALA", "HOH", "NA", "CL") == default + ",CL,HOH,NA"
    assert mask("ALA", "WAT", "K+", "BR") == default + ",BR,K+"
    assert mask("ALA", "WAT", "MG", "ZN") == default            # often part of the protein
    assert mask("ALA", "LIG") == default                        # MM/PBSA of a dry system
    assert mask("ALA", ("T4P", [*WATER, ("EPW", 0)])) == default + ",T4P"
    assert mask("ALA", ("WA1", WATER), ("WAT", WATER)) == default       # named apart on purpose
    ligand = ("BR", [("C1", 6), ("C2", 6)])                     # a molecule with the name of an ion
    assert mask("ALA", ligand, "WAT") == default
    assert mask("ALA", ligand, ligand, "WAT", "BR") == default + ",BR&!:2-3"


def test_ligand_with_the_name_of_an_ion_is_solute(tmp_path: Path) -> None:
    from mdflow import pdb
    from mdflow.analysis import load_topology
    source = tmp_path / "in.pdb"
    source.write_text(_line(1, "CA", "ALA", "A", 1) + _line(2, "C1", "BR", "B", 1) + _line(3, "C2", "BR", "B", 1)
                      + _line(4, "BR", "BR", "C", 1) + "END\n")
    parm = _parm(tmp_path / "s.parm7", [("ALA", [("CA", 6), ("CB", 6)]), ("BR", [("C1", 6), ("C2", 6)]),
                                        ("BR", [("BR", 35)])])
    assert pdb.solute_residue_count(source) == pdb.parm_solute_residue_count(parm) == 2
    assert [r["name"] for r in pdb.input_solute_residues(source)] == ["ALA", "BR"]
    masks = pdb.derive_mmpbsa_masks(source, ["A"], ["B"], topology=load_topology(parm),
                                    strip_mask=pdb.solvent_mask(parm, ":WAT,Na+,Cl-"))
    assert (masks["receptor_mask"], masks["ligand_mask"], masks["kept"]) == (":1-1", ":2-2", [])


def test_mask_of_the_user_is_kept_even_if_it_equals_the_default(tmp_path: Path, monkeypatch) -> None:
    from mdflow import mmpbsa, pipeline
    _system(tmp_path, ["ALA", "ALA", "LIG", "HOH", "NA", "CL"])
    _restart(tmp_path / "system.rst7")
    _fake_engines(monkeypatch)
    text = "replicas: 1\ninput: {parm7: system.parm7, rst7: system.rst7}\n"
    chosen = ("md: {minimize: {stage1: {bellymask: ':WAT,Na+,Cl-'}}}\nmmpbsa: {strip_mask: ':WAT,Na+,Cl-'}\n")
    cfg = _config(tmp_path, text + chosen)
    pipeline.run_replicas(cfg, tmp_path / "a", to_stage="minimize")
    assert "bellymask=':WAT,Na+,Cl-'" in (tmp_path / "a/rep01/b_min/min1.in").read_text()
    assert mmpbsa.strip_mask(cfg, tmp_path / "system.parm7") == ":WAT,Na+,Cl-"
    spaced = _config(tmp_path, text + "mmpbsa: {strip_mask: ':WAT,NA & !:5'}\n")
    assert mmpbsa.strip_mask(spaced, tmp_path / "system.parm7") == ":WAT,NA&!:5"
    assert mmpbsa.strip_mask(_config(tmp_path, text), tmp_path / "system.parm7") == ":WAT,Na+,Cl-,CL,HOH,NA"


def test_minimization_finished_with_the_plain_default_mask_is_kept(tmp_path: Path, monkeypatch, capsys) -> None:
    from mdflow import pipeline
    _system(tmp_path, ["ALA", "ALA", "LIG", "HOH", "NA", "CL"])
    _restart(tmp_path / "system.rst7")
    ran = _fake_engines(monkeypatch)
    cfg = _config(tmp_path, "replicas: 1\ninput: {parm7: system.parm7, rst7: system.rst7}\n")
    with monkeypatch.context() as earlier:
        earlier.setattr("mdflow.pdb.solvent_mask", lambda names, default: default)
        pipeline.run_replicas(cfg, tmp_path, to_stage="minimize")
    done = len(ran)
    pipeline.run_replicas(cfg, tmp_path, to_stage="minimize")
    assert len(ran) == done and "held the rest of the solvent still" in capsys.readouterr().err
    cfg["md"]["minimize"]["stage1"]["maxcyc"] = 7               # any other change still stops
    with pytest.raises(RuntimeError, match="different inputs"):
        pipeline.run_replicas(cfg, tmp_path, to_stage="minimize")


def test_bound_ion_is_kept_by_its_number(tmp_path: Path) -> None:
    from mdflow.analysis import load_topology
    from mdflow.pdb import derive_mmpbsa_masks, excluded_by_number, mmpbsa_masks_from_ligand_mask
    assert excluded_by_number(":WAT,K+ & !:7,9-11") == {7, 9, 10, 11}
    assert excluded_by_number("(:WAT,K+) & !(:7)") == {7} and excluded_by_number(":WAT,7") == set()
    top = load_topology(_parm(tmp_path / "s.parm7", [("ALA", [("CA", 6), ("CB", 6)]), ("LIG", [("CA", 6), ("C2", 6)]),
                                                   "K+", "MG", "K+", "WAT"]))
    with pytest.raises(ValueError, match=r"residue 3 \(K\+\).*&!:3"):
        mmpbsa_masks_from_ligand_mask(top, ":LIG", ":WAT,Cl-")
    masks = mmpbsa_masks_from_ligand_mask(top, ":LIG", ":WAT,Cl-,K+ & !:3")
    assert (masks["receptor_mask"], masks["ligand_mask"]) == (":1-1,3-4", ":2-2")
    assert masks["kept"] == ["K+ 3", "MG 4"]
    source = tmp_path / "in.pdb"
    source.write_text(_line(1, "CA", "ALA", "A", 1) + _line(2, "CA", "LIG", "B", 1) + _line(3, "K", "K", "A", 9)
                      + _line(4, "CA", "MG", "A", 10) + "END\n")
    masks = derive_mmpbsa_masks(source, ["A"], ["B"], topology=top, strip_mask=":WAT,Cl-,K+ & !:3")
    assert (masks["receptor_mask"], masks["ligand_mask"]) == (":1-1,3-4", ":2-2")
    with pytest.raises(ValueError, match="spare this residue by its number"):
        derive_mmpbsa_masks(source, ["A"], ["B"], topology=top, strip_mask=":WAT,Cl-")


def test_receptor_extra_wins_over_the_ligand_chain(tmp_path: Path) -> None:
    from mdflow.pdb import derive_mmpbsa_masks
    source = tmp_path / "in.pdb"
    source.write_text("".join(_line(i, "CA", *r) for i, r in enumerate(
        [("ALA", "A", 1), ("ALA", "B", 1), ("LIG", "C", 1), ("COF", "C", 2), ("COF", "C", 3)], start=1)) + "END\n")

    def masks(extra):
        m = derive_mmpbsa_masks(source, ["A", "B"], ["C"], extra)
        return m["receptor_mask"], m["ligand_mask"]
    assert masks([]) == (":1-2", ":3-5")
    assert masks(["COF"]) == (":1-2,4-5", ":3-3")
    assert masks(["C:3"]) == (":1-2,5-5", ":3-4")
    assert masks(["COF", "ATP"]) == masks(["COF"])              # `init --with-cofactor` lists both ATP and MG
    with pytest.raises(ValueError, match="no such residue"):
        masks(["C:9"])


def test_ligand_in_the_chain_of_the_protein(tmp_path: Path, monkeypatch) -> None:
    """Deposited structures give a ligand the chain ID of its protein, so chains cannot tell them apart."""
    from mdflow import mmpbsa
    cfg = _config(tmp_path, "input: {pdb: in.pdb}\nmmpbsa: {ligand_mask: ':LIG', decomp: []}\n")
    source = tmp_path / "in.pdb"
    source.write_text("".join(_line(i, "CA", r, "A", i) for i, r in enumerate(["ALA", "LIG", "MG"], start=1)) + "END\n")
    parm = _parm(tmp_path / "s.parm7", ["ALA", "LIG", "MG", "WAT"])

    def program(cmd, cwd):
        if cmd[0] == "MMPBSA.py":
            (Path(cwd) / cmd[cmd.index("-o") + 1]).write_text(mmpbsa_results())
    monkeypatch.setattr(mmpbsa, "_run", program)
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (2, False))
    monkeypatch.setattr(mmpbsa, "_mpi_invocation", lambda max_ranks=None: ["MMPBSA.py"])
    mmpbsa.run_mmpbsa(cfg, tmp_path, parm, tmp_path / "md.nc", source)
    text = (tmp_path / "g_mmpbsa/mmpbsa.in").read_text()
    assert "receptor_mask=':1-1,3-3', ligand_mask=':2-2'" in text


# ---------------------------------------------------------------- building a system


@pytest.mark.parametrize("name, sign, expected", [
    ("Na+", 1, ("NA", "Na+", "Na+")), ("K+", 1, ("K", "K+", "K+")), ("Li+", 1, ("LI", "LI", "LI")),
    ("Cl-", -1, ("CL", "Cl-", "Cl-")), ("Br-", -1, ("BR", "BR", "BR")), ("BR", -1, ("BR", "BR", "BR")),
    ("I-", -1, ("IOD", "IOD", "I"))])
def test_salt_gets_the_names_of_its_leap_unit(tmp_path: Path, name, sign, expected) -> None:
    from mdflow.topology import _normalize_ions_and_water, salt_ion
    ion = salt_ion(name, sign)
    assert ion == expected
    path = tmp_path / "ions.pdb"
    path.write_text(_line(1, ion[0], ion[0], " ", 1))           # as genion writes it
    _normalize_ions_and_water(path, (ion,))
    line = path.read_text()
    assert (line[17:20].strip(), line[12:16].strip()) == expected[1:]


@pytest.mark.parametrize("name, sign", [("Mg2+", 1), ("MG", 1), ("Cl-", 1), ("Na+", -1), ("SO4", -1)])
def test_other_salt_is_refused_before_anything_is_built(name, sign) -> None:
    from mdflow.topology import salt_ion
    with pytest.raises(ValueError, match="input.parm7"):
        salt_ion(name, sign)


def test_box_too_small_for_one_ion_pair_is_accepted(tmp_path: Path, monkeypatch) -> None:
    from mdflow import topology
    from mdflow.analysis import load_topology
    parm = _parm(tmp_path / "s.parm7", ["ALA", "WAT"])
    top = load_topology(parm)
    top.box = [30, 30, 30, 90, 90, 90]                          # 0.0001 M: 0.002 pairs; 0.15 M: 2.4
    monkeypatch.setattr("parmed.load_file", lambda *a, **k: top)
    cfg = _config(tmp_path, "input: {pdb: in.pdb}\nsolvent: {ion_concentration: 0.0001}\n")
    assert topology._check_final_topology(parm, parm, cfg)["Na+"] == 0
    cfg["solvent"]["ion_concentration"] = 0.15
    with pytest.raises(RuntimeError, match=r"ion_concentration.*requires 2 added Na\+/Cl- pairs"):
        topology._check_final_topology(parm, parm, cfg)


def test_disulfide_is_found_again_after_water_moved(tmp_path: Path) -> None:
    """Crystal water between two chains is behind the solute when tleap reads the system again."""
    from mdflow.topology import _apply_disulfides, _disulfide_indices, _leap_input
    a = [_line(1, "CA", "ALA", "A", 1), _line(2, "SG", "CYS", "A", 2)]
    b = [_line(4, "SG", "CYS", "B", 2, "C"), _line(5, "CA", "ALA", "B", 3)]
    water = [_line(3, "O", "HOH", "W", 1)]
    pairs = [(("A", 2, ""), ("B", 2, "C"))]
    path = tmp_path / "complex.pdb"
    path.write_text("".join(a + water + b))
    assert _apply_disulfides(path, pairs) == [(2, 4)]
    later = tmp_path / "ionized.pdb"
    later.write_text("".join(a + b + water).replace("CYS", "CYX"))
    found = _disulfide_indices(later, pairs)
    assert found == [(2, 3)]
    numbers = [ln[22:26].strip() for ln in (tmp_path / _leap_input(later, found)).read_text().splitlines()
               if ln[17:20] == "CYX"]
    assert numbers == ["2", "3"]
    later.write_text("".join(a + water))
    with pytest.raises(RuntimeError, match="not in this file as CYX"):
        _disulfide_indices(later, pairs)


# ---------------------------------------------------------------- replicas and restarts


def test_one_trajectory_is_one_replica(tmp_path: Path) -> None:
    text = "input: {parm7: s.parm7, trajectory: %s, start: mmpbsa}\nmmpbsa: {ligand_mask: ':LIG'}\n"
    assert _config(tmp_path, text % "md.nc")["replicas"] == 1
    assert _config(tmp_path, text % "[md.nc]")["replicas"] == 1
    assert _config(tmp_path, "replicas: 2\n" + text % "[a.nc, b.nc]")["replicas"] == 2
    for given in ("md.nc", "[md.nc, ./md.nc]"):
        with pytest.raises(ValueError, match="not a second sample"):
            _config(tmp_path, "replicas: 2\n" + text % given)


def test_equal_trajectories_under_two_names_are_refused(tmp_path: Path) -> None:
    import os

    from mdflow.topology import input_trajectory
    trajectory(tmp_path / "a.nc", seed=1)
    trajectory(tmp_path / "b.nc", seed=2)
    trajectory(tmp_path / "copy.nc", seed=1, title="another title", first_time=501.0)
    os.link(tmp_path / "a.nc", tmp_path / "link.nc")
    text = "replicas: 2\ninput: {parm7: s.parm7, trajectory: [a.nc, %s], start: mmpbsa}\n"
    assert input_trajectory(_config(tmp_path, text % "b.nc"), 2).name == "b.nc"
    for other in ("copy.nc", "link.nc"):
        with pytest.raises(ValueError, match="hold the same data"):
            input_trajectory(_config(tmp_path, text % other), 1)


def test_a_replica_that_is_no_longer_used_does_not_count(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline, production
    _system(tmp_path)
    _restart(tmp_path / "a.rst7", velocities=True)
    _restart(tmp_path / "b.rst7", velocities=True, shift=1.0)
    ran = _fake_engines(monkeypatch)
    monkeypatch.setattr(production, "_concat_segments", lambda *a: None)
    text = ("replicas: %d\ninput: {parm7: system.parm7, rst7: [%s], start: production%s}\n"
            "md: {production: {total_steps: 200, split_segments: 1}}\n")
    three = _config(tmp_path, text % (3, "a.rst7, b.rst7, a.rst7", ", coordinates_only: true"))
    pipeline.run_replicas(three, tmp_path, to_stage="prepare")
    two = _config(tmp_path, text % (2, "a.rst7, b.rst7", ""))
    pipeline.run_replicas(two, tmp_path, from_stage="production", to_stage="production")
    assert len(ran) == 2


def test_equal_restarts_are_refused_also_after_prepare(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline, production
    _system(tmp_path)
    _restart(tmp_path / "a.rst7", velocities=True)
    shutil.copy(tmp_path / "a.rst7", tmp_path / "b.rst7")       # the same state under another name
    ran = _fake_engines(monkeypatch)
    monkeypatch.setattr(production, "_concat_segments", lambda *a: None)
    text = ("replicas: 2\ninput: {parm7: system.parm7, rst7: [a.rst7, b.rst7], start: production%s}\n"
            "md: {production: {total_steps: 200, split_segments: 1}}\n")
    with pytest.raises(ValueError, match="listed 2 times"):
        pipeline.run_replicas(_config(tmp_path, text % ""), tmp_path / "x", to_stage="prepare")
    pipeline.run_replicas(_config(tmp_path, text % ", coordinates_only: true"), tmp_path, to_stage="prepare")
    with pytest.raises(ValueError, match="listed 2 times"):
        pipeline.run_replicas(_config(tmp_path, text % ""), tmp_path, from_stage="production", to_stage="production")
    assert not ran


def test_refused_resume_leaves_the_records_of_the_run(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline, production
    _system(tmp_path)
    _restart(tmp_path / "moving.rst7", velocities=True)
    _fake_engines(monkeypatch)
    monkeypatch.setattr(production, "_concat_segments", lambda *a: None)
    text = ("replicas: 1\ninput: {parm7: system.parm7, rst7: moving.rst7, start: production%s}\n"
            "md: {production: {total_steps: 200, split_segments: 1}}\n")
    pipeline.run_replicas(_config(tmp_path, text % ""), tmp_path, to_stage="production")
    summary = tmp_path / "a_top/prepare_summary.json"
    before = summary.read_bytes()
    with pytest.raises(RuntimeError, match="different inputs"):
        pipeline.run_replicas(_config(tmp_path, text % ", coordinates_only: true"), tmp_path, to_stage="production")
    assert summary.read_bytes() == before
    assert "irest=1" in next((tmp_path / "rep01/f_pr").glob("*.in")).read_text().replace(" ", "")


# ---------------------------------------------------------------- MM/PBSA without a decomposition


def _mmpbsa_case(tmp_path: Path, monkeypatch, decomp: str, program):
    from mdflow import mmpbsa, pipeline
    _system(tmp_path)
    (tmp_path / "md.nc").write_bytes(b"x")
    cfg = _config(tmp_path, "input: {parm7: system.parm7, trajectory: md.nc, start: mmpbsa}\n"
                            f"mmpbsa: {{ligand_mask: ':LIG', decomp: {decomp}}}\n")
    monkeypatch.setattr("mdflow.completion.trajectory_summary", lambda *a, **k: [1, 2])
    monkeypatch.setattr(mmpbsa, "trajectory_info", lambda traj: (2, False))
    monkeypatch.setattr(mmpbsa, "_mpi_invocation", lambda max_ranks=None: ["MMPBSA.py"])
    monkeypatch.setattr(mmpbsa, "_run", program)
    pipeline.run_replicas(cfg, tmp_path)
    return tmp_path / "rep01/g_mmpbsa"


def test_mmpbsa_without_decomposition(tmp_path: Path, monkeypatch) -> None:
    def program(cmd, cwd):
        if cmd[0] == "MMPBSA.py":
            assert "-do" not in cmd
            (Path(cwd) / cmd[cmd.index("-o") + 1]).write_text(mmpbsa_results())
    d = _mmpbsa_case(tmp_path, monkeypatch, "[]", program)
    assert "&decomp" not in (d / "mmpbsa.in").read_text() and "&gb" in (d / "mmpbsa.in").read_text()
    assert [p.name for p in d.glob("RESULTS*")] == ["RESULTS_MMPBSA.dat"] and not list(d.glob("DECOMP*"))


def test_atom_type_without_surface_parameters_is_explained(tmp_path: Path, monkeypatch) -> None:
    """sander has none for K+, Mn, Fe, Co, Ni and Cu, and the decomposition needs them."""
    import sys

    from mdflow import mmpbsa
    real = mmpbsa._run

    def program(cmd, cwd):
        if cmd[0] == "MMPBSA.py":
            real([sys.executable, "-c", "import sys; sys.stderr.write(' bad atom type: Mn\\n'); sys.exit(1)"], cwd)
    with pytest.raises(RuntimeError, match=r"atom type\(s\) Mn.*decomp: \[\]"):
        _mmpbsa_case(tmp_path, monkeypatch, "[2]", program)


# ---------------------------------------------------------------- trajectories, scripts, MCP


@pytest.mark.parametrize("times", [None, [1.0, 2.0, 1.0, 2.0], [1.0, 2.0, 3.0, 4.0]])
def test_outside_trajectory_is_counted_by_frames(tmp_path: Path, times) -> None:
    from scipy.io import netcdf_file

    from mdflow.completion import trajectory_summary
    path = tmp_path / "md.nc"
    with netcdf_file(str(path), "w") as nc:
        nc.createDimension("frame", None)
        nc.createDimension("atom", 2)
        nc.createDimension("spatial", 3)
        nc.createVariable("coordinates", "f4", ("frame", "atom", "spatial"))[:] = np.zeros((4, 2, 3))
        if times:
            nc.createVariable("time", "f4", ("frame",))[:] = times
    assert len(trajectory_summary(path, 2, need_time=False)) == 4
    if times == [1.0, 2.0, 3.0, 4.0]:
        assert list(trajectory_summary(path, 2)) == times
    else:
        with pytest.raises(ValueError, match="time records"):
            trajectory_summary(path, 2)


def test_submit_script_asks_for_cpptraj_where_it_is_needed(tmp_path: Path) -> None:
    from mdflow.sites.runner import render_submit_script

    def asks(stage, **kwargs):
        script = render_submit_script({"scheduler": "local", "ngpus": 1}, tmp_path, tmp_path / "system.yaml",
                                      stages=stage, to_stage=stage, **kwargs)
        return "cpptraj not on PATH" in script
    elsewhere = ("minimize", "equilibrate")
    assert all(map(asks, ("equilibrate", "rest_pr", "pre_pr", "production")))
    assert not asks("minimize")
    assert asks("mmpbsa")                       # it makes the molecules of periodic frames whole
    assert not asks("rest_pr", gate=False) and not asks("pre_pr", skip=elsewhere)
    assert asks("production", gate=False) and not asks("production", gate=False, join=False)


def test_submit_script_knows_the_stages_that_the_config_skips(tmp_path: Path) -> None:
    from mdflow.pipeline import script_options
    plain = script_options(_config(tmp_path, "input: {pdb: in.pdb}\nmd: {production: {split_segments: 1}}\n"))
    assert plain == {"skip": ("rest_pr", "pre_pr"), "build": True, "gate": True, "join": False}
    given = script_options(_config(tmp_path, "input: {parm7: s.parm7, trajectory: md.nc, start: mmpbsa}\n"))
    assert given["skip"] == ("minimize", "equilibrate", "rest_pr", "pre_pr", "production") and not given["build"]


def test_mcp_marks_failures(tmp_path: Path) -> None:
    pytest.importorskip("mcp")
    import asyncio

    from mdflow.mcp import server
    _config(tmp_path, "replicas: 2\ninput: {pdb: in.pdb}\n")
    args = {"config_path": str(tmp_path / "system.yaml")}

    def failed(**kwargs):
        return isinstance(asyncio.run(server.call("status", {**args, **kwargs})), server.Failure)
    assert failed(replica=3) and not failed(replica=2)
