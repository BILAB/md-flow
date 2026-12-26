"""What a run decides for the user is written out, and what cannot be decided stops it."""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest
from example_files import mmpbsa_results, trajectory
from test_input_variety import _line, _parm
from test_parm7_input import _config, _fake_engines, _restart, _system

# ---------------------------------------------------------------- restraints


def _window(**entry):
    from mdflow.restraints import resolve_window
    n = entry.pop("n", 2)
    r = resolve_window({"atoms": [":1@A", ":2@B", ":3@C"][:n], **entry})
    return tuple(r[k] for k in ("r1", "r2", "r3", "r4", "k"))


def test_the_outer_wall_lies_beyond_the_window() -> None:
    assert _window() == (0.0, 0.5, 3.2, 8.0, 2.0)            # as before
    assert _window(r3=4.5) == (0.0, 0.5, 4.5, 8.0, 2.0)
    assert _window(r3=8.0)[3] == 11.0                        # was 8.0: no force at all
    assert _window(r3=10)[3] == 13.0                         # was 8.0: pushed the atoms apart
    assert _window(r2=2, r3=3, r4=5, k=7) == (0.0, 2, 3, 5, 7)


def test_an_angle_has_no_window_of_its_own() -> None:
    for missing, given in (("r2, r3, k", {}), ("r3, k", {"r2": 150}), ("k", {"r2": 150, "r3": 180})):
        with pytest.raises(ValueError, match=f"needs {missing} "):
            _window(n=3, **given)
    assert _window(n=3, r2=150, r3=180, k=100) == (0.0, 150, 180, 180.0, 100)
    assert _window(n=3, r2=85, r3=115, k=100)[3] == 180.0


@pytest.mark.parametrize("entry, text", [
    ({"r3": 3.0, "r4": 2.0}, "r1 <= r2 <= r3 <= r4"),
    ({"r2": 4.0}, "r1 <= r2 <= r3 <= r4"),
    ({"r3": 3.0, "r4": 3.0}, "no force above r3"),
    ({"r1": 2.0, "r2": 2.0}, "no force below r2"),
    ({"k": 0}, "k must be positive"),
    ({"k": -2.0}, "k must be positive"),
    ({"r3": float("nan")}, "finite"),
    ({"n": 3, "r2": 150, "r3": 180, "r4": 190, "k": 1}, "above 180"),
])
def test_a_window_without_walls_is_refused(entry, text) -> None:
    with pytest.raises(ValueError, match=text):
        _window(**entry)


def test_one_atom_twice_is_refused() -> None:
    from mdflow.restraints import resolve_window
    with pytest.raises(ValueError, match="listed twice"):
        resolve_window({"atoms": [":1@A", ":1@A"]})


def test_the_configuration_holds_every_number_of_a_restraint(tmp_path: Path) -> None:
    text = "input: {pdb: in.pdb}\nrestraints: {distance: [{atoms: [':1@A', ':2@B']%s}]}\n"
    entry, = _config(tmp_path, text % ", r3: 9.0")["restraints"]["distance"]
    assert {k: entry[k] for k in ("r1", "r2", "r3", "r4", "k")} == {"r1": 0.0, "r2": 0.5, "r3": 9.0, "r4": 12.0, "k": 2.0}
    with pytest.raises(ValueError, match=r"restraints.distance\[0\]: needs 0 <= r1"):
        _config(tmp_path, text % ", r2: 5.0")


# ---------------------------------------------------------------- settings that belong together


def test_radii_and_salt_follow_the_setting_they_belong_to(tmp_path: Path, capsys) -> None:
    head = "input: {pdb: in.pdb}\n"

    def mb(text):
        return _config(tmp_path, head + text)["mmpbsa"]
    assert [mb(f"mmpbsa: {{igb: {n}}}\n")["radii"] for n in (1, 2, 5, 7, 8)] == [
        "mbondi", "mbondi2", "mbondi2", "bondi", "mbondi3"]          # Amber 2024 manual, table 4.1
    assert not capsys.readouterr().err
    assert mb("mmpbsa: {igb: 5, radii: mbondi3}\n")["radii"] == "mbondi3"
    assert "parameterized with mbondi2 radii" in capsys.readouterr().err
    with pytest.raises(ValueError, match="mmpbsa.igb must be one of"):
        mb("mmpbsa: {igb: 3}\n")
    assert mb("solvent: {ion_concentration: 0.05}\n")["saltcon"] == 0.05
    assert mb("solvent: {ion_concentration: 0.05}\nmmpbsa: {saltcon: 0.1}\n")["saltcon"] == 0.1
    assert mb("")["saltcon"] == 0.15


def test_water_that_does_not_suit_the_force_field_is_reported(tmp_path: Path, capsys) -> None:
    tip3p = "water: tip3p, water_box: TIP3PBOX, water_frcmod: frcmod.tip3p, ions_frcmod: frcmod.ionsjc_tip3p"
    _config(tmp_path, f"input: {{pdb: in.pdb}}\nforcefield: {{{tip3p}}}\n")
    assert "ff19SB was developed with OPC" in capsys.readouterr().err
    _config(tmp_path, f"input: {{pdb: in.pdb}}\nforcefield: {{protein: ff14SB, {tip3p}}}\n")
    assert not capsys.readouterr().err


def test_weights_for_the_earlier_stages_still_load(tmp_path: Path) -> None:
    text = "input: {pdb: in.pdb}\nmd: {equilibrate: {restraint_weights: [%s]%s}}\n"
    eq = _config(tmp_path, text % ("20, 15, 5, 2, 1, 0.5, 0.2, 0.1", ""))["md"]["equilibrate"]
    assert eq["restraint_weights"] == [20, 15, 15, 5, 2, 1, 0.5, 0.2, 0.1] and len(eq["npt_steps"]) == 8
    for weights, steps in (("5, 1", ""), ("5, 1", ", npt_steps: [100, 100]")):
        with pytest.raises(ValueError, match="must have one value for NVT"):
            _config(tmp_path, text % (weights, steps))


# ---------------------------------------------------------------- the molecule that is the ligand


def _residue(first: int, name: str, chain: str, number: int, atoms=("N", "CA", "C", "O")) -> str:
    return "".join(_line(first + k, atom, name, chain, number) for k, atom in enumerate(atoms))


def test_the_ligand_is_not_guessed_in_a_dimer(tmp_path: Path) -> None:
    from mdflow.pdb import derive_mmpbsa_masks
    path = tmp_path / "c.pdb"

    def masks(*residues, **kwargs):
        path.write_text("".join(_residue(10 * i + 1, *r) for i, r in enumerate(residues)) + "END\n")
        return derive_mmpbsa_masks(path, **kwargs)
    lig = ("C1", "C2", "O1")
    dimer = [("ALA", "A", 1), ("GLY", "A", 2), ("ALA", "B", 1), ("GLY", "B", 2)]
    with pytest.raises(ValueError, match="which molecule is the ligand.*same sequence"):
        masks(*dimer)
    # the substrate is in the chain of the protein, so two chains cover everything
    with pytest.raises(ValueError, match=r"also holds LIG \(A:3\)"):
        masks(("ALA", "A", 1), ("GLY", "A", 2), ("LIG", "A", 3, lig), ("SER", "B", 1))
    assert masks(*dimer, receptor_chains=["A"], ligand_chains=["B"])["ligand_mask"] == ":3-4"
    for receptor in (["A"], ["B"]):                      # half of the answer is still a guess
        with pytest.raises(ValueError, match="which molecule is the ligand"):
            masks(*dimer, receptor_chains=receptor)
    sugar = ("P", "C1'", "C3'", "C4'")
    with pytest.raises(ValueError, match="same sequence"):
        masks(("A", "A", 1, sugar), ("U", "A", 2, sugar), ("A", "B", 1, sugar), ("U", "B", 2, sugar))
    # nothing else can be meant: a small molecule, or a peptide on its receptor
    assert masks(("ALA", "A", 1), ("GLY", "A", 2), ("LIG", "B", 1, lig))["ligand_mask"] == ":3-3"
    assert masks(("ALA", "A", 1), ("GLY", "A", 2), ("SER", "B", 1))["ligand_mask"] == ":3-3"


# ---------------------------------------------------------------- disulfides and salt


def test_cysteines_at_bond_distance_need_a_record(tmp_path: Path) -> None:
    from mdflow.topology import _check_input_connections
    path = tmp_path / "s.pdb"

    def atom(i, chain, n, x):
        return f"ATOM  {i:5d}  SG  CYS {chain}{n:4d}    {x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00           S\n"
    ssbond = "SSBOND   1 CYS A    3    CYS A   40\n"
    path.write_text(atom(1, "A", 3, 0.0) + atom(2, "A", 40, 2.04) + "END\n")
    with pytest.raises(ValueError, match="A:3-A:40 are closer than 2.5 A, but no disulfide is declared"):
        _check_input_connections(path)
    path.write_text(ssbond + path.read_text())
    assert _check_input_connections(path) == [(("A", 3, ""), ("A", 40, ""))]
    path.write_text(atom(1, "A", 3, 0.0) + atom(2, "A", 40, 3.4) + "END\n")
    assert _check_input_connections(path) == []

    def alternate(i, n, x, loc):
        line = atom(i, "A", n, x)
        return line[:16] + loc + line[17:]
    # 7 A apart in both conformers, and 2 A only between A of one and B of the other
    path.write_text(alternate(1, 3, 0.0, "A") + alternate(2, 3, 5.0, "B")
                    + alternate(3, 40, 7.0, "A") + alternate(4, 40, 12.0, "B") + "END\n")
    assert _check_input_connections(path) == []
    path.write_text(alternate(1, 3, 0.0, "A") + alternate(2, 3, 5.0, "B")
                    + alternate(3, 40, 7.0, "A") + alternate(4, 40, 7.0, "B") + "END\n")
    with pytest.raises(ValueError, match="no disulfide is declared"):
        _check_input_connections(path)


@pytest.mark.parametrize("expected, pairs, ok", [
    (0.4995, 0, True), (0.4995, 1, False), (0.5005, 1, True), (0.5005, 0, False), (0.5, 0, True), (0.5, 1, True),
    (33.2, 33, True), (33.2, 34, False), (33.6, 34, True), (33.6, 33, False)])
def test_the_salt_is_the_nearest_number_of_pairs(tmp_path: Path, monkeypatch, expected, pairs, ok) -> None:
    from mdflow import topology
    volume = expected / (0.15 * 6.02214076e-4)
    edge = volume ** (1 / 3)
    names = ["ALA"] + ["WAT"] * 3 + ["Na+"] * pairs + ["Cl-"] * pairs
    import types
    top = types.SimpleNamespace(
        atoms=[types.SimpleNamespace(charge=0.0, mass=12.0, name="C", residue=None) for _ in names],
        residues=[types.SimpleNamespace(name=n, idx=i, atoms=[None]) for i, n in enumerate(names)],
        box=[edge] * 3 + [90.0] * 3, bonds=[])
    monkeypatch.setattr("parmed.load_file", lambda *a, **k: top)
    monkeypatch.setattr(topology, "_evict_amber_parmed", lambda: None)
    for name in ("s.parm7", "s.rst7"):
        (tmp_path / name).write_text("x")
    cfg = _config(tmp_path, "input: {pdb: in.pdb}\n")
    if ok:
        assert topology._check_final_topology(tmp_path / "s.parm7", tmp_path / "s.rst7", cfg)["Na+"] == pairs
    else:
        with pytest.raises(RuntimeError, match="solvent.ion_concentration"):
            topology._check_final_topology(tmp_path / "s.parm7", tmp_path / "s.rst7", cfg)


# ---------------------------------------------------------------- results and their conditions


def test_periodic_results_without_the_present_processing_are_not_reused(tmp_path: Path, monkeypatch) -> None:
    from mdflow import mmpbsa, pipeline
    _system(tmp_path)
    cfg = _config(tmp_path, "input: {parm7: system.parm7, trajectory: md.nc, start: mmpbsa}\n"
                            "mmpbsa: {ligand_mask: ':1', decomp: []}\n")
    monkeypatch.setattr("mdflow.completion.trajectory_summary", lambda *a, **k: [1, 2])
    monkeypatch.setattr(mmpbsa, "run_mmpbsa", lambda *a, **k: {"results": "computed"})
    e_mm = tmp_path / "rep01/g_mmpbsa"

    def run(box, record):
        trajectory(tmp_path / "md.nc", box=box)
        shutil.rmtree(e_mm, ignore_errors=True)
        pipeline.run_replicas(cfg, tmp_path, to_stage="prepare")
        e_mm.mkdir(parents=True)
        (e_mm / "RESULTS_MMPBSA.dat").write_text(mmpbsa_results())
        if record is not None:
            old = mmpbsa.inputs_fingerprint(cfg, tmp_path / "a_top/complex.parm7", tmp_path / "md.nc")
            (e_mm / "mmpbsa_inputs.json").write_text(json.dumps({k: v for k, v in old.items() if k != record}))
        return pipeline.run_replicas(cfg, tmp_path, from_stage="mmpbsa")["rep01"]["mmpbsa"]
    assert run(True, "").endswith("RESULTS_MMPBSA.dat")                      # made by this version
    for record in ("processing", None):                                      # by a version that split molecules
        with pytest.raises(RuntimeError, match="made with other processing"):
            run(True, record)
        assert run(False, record).endswith("RESULTS_MMPBSA.dat")             # no box, nothing changed
        # 0.1.0 repaired the frames without a note in the record; its cpptraj input shows it
        run(True, "")
        (e_mm / "mmpbsa_image.in").write_text("parm x\ntrajin y\nfiximagedbonds\nautoimage\nstrip :WAT\nrun\nquit\n")
        path = e_mm / "mmpbsa_inputs.json"
        kept = json.loads(path.read_text())
        path.unlink()
        if record:
            path.write_text(json.dumps({k: v for k, v in kept.items() if k != record}))
        assert pipeline.run_replicas(cfg, tmp_path, from_stage="mmpbsa")["rep01"]["mmpbsa"].endswith("RESULTS_MMPBSA.dat")
        (e_mm / "mmpbsa_image.in").write_text("parm x\ntrajin y\nautoimage\nrun\nquit\n")
        with pytest.raises(RuntimeError, match="made with other processing"):
            pipeline.run_replicas(cfg, tmp_path, from_stage="mmpbsa")


def test_results_of_other_radii_are_not_averaged(tmp_path: Path) -> None:
    from mdflow.analysis import _mmpbsa_conditions, _mmpbsa_groups, parse_mmpbsa
    rows = []
    for n, radii in enumerate(("mbondi3", "mbondi3", "bondi", None, "mbondi3 with other values"), 1):
        d = tmp_path / f"rep{n:02d}"
        d.mkdir()
        (d / "RESULTS_MMPBSA.dat").write_text(mmpbsa_results(total=n))
        if radii:
            _parm(d / "complex.parm7", ["ALA", "LIG"])
            text = (d / "complex.parm7").read_text()
            head, _, tail = text.partition("%FLAG RADII")
            head = head.partition("%FLAG RADIUS_SET")[0]
            values, _, rest = tail.partition("%FLAG")
            size = {"mbondi3": 1.7, "bondi": 1.5}.get(radii, 1.75)
            values = f"\n%FORMAT(5E16.8)\n  {size:.8E}  {size:.8E}\n"
            (d / "complex.parm7").write_text(f"{head}%FLAG RADIUS_SET\n%FORMAT(1a80)\nset {radii[:7]}\n"
                                             f"%FLAG RADII{values}%FLAG{rest}")
            (d / "mmpbsa_inputs.json").write_text("{}")
        row = {**parse_mmpbsa(d / "RESULTS_MMPBSA.dat", "gb"), "id": d.name}
        row["settings"].update(_mmpbsa_conditions(d))
        rows.append(row)
    groups = _mmpbsa_groups({"replicas": rows})
    assert [g["replicas"] for g in groups] == [["rep01", "rep02"], ["rep03"], ["rep04"], ["rep05"]]
    assert groups[0]["quantities"]["DELTA TOTAL"]["mean"] == 1.5


@pytest.mark.parametrize("text", ["GENERALIZED BORN:\n", "", mmpbsa_results("pb"),
                                  mmpbsa_results().replace("0.8710", "nan")])
def test_a_result_without_an_energy_is_not_a_result(tmp_path: Path, monkeypatch, text) -> None:
    from mdflow import mmpbsa
    monkeypatch.setattr(mmpbsa, "_run", lambda cmd, cwd: (Path(cwd) / "out.dat").write_text(text))
    with pytest.raises(RuntimeError, match="no binding energy of the gb model"):
        mmpbsa._run_mmpbsa_py(["MMPBSA.py", "-o", "out.dat"], tmp_path, "gb")
    monkeypatch.setattr(mmpbsa, "_run", lambda cmd, cwd: (Path(cwd) / "out.dat").write_text(mmpbsa_results()))
    mmpbsa._run_mmpbsa_py(["MMPBSA.py", "-o", "out.dat"], tmp_path, "gb")


@pytest.mark.parametrize("output, code, works", [("ranks 2\nranks 2\n", 0, True), ("ranks 2\n", 7, False),
                                                 ("ranks 20\n", 0, False)])
def test_the_mpi_probe_reads_the_whole_answer(tmp_path: Path, monkeypatch, output, code, works) -> None:
    import types

    from mdflow import mmpbsa
    script = tmp_path / "MMPBSA.py.MPI"
    script.write_text("#!/usr/bin/env python\n")
    monkeypatch.setattr(mmpbsa.shutil, "which", lambda name: str(script))
    monkeypatch.setattr(mmpbsa.subprocess, "run", lambda *a, **k: types.SimpleNamespace(stdout=output, returncode=code))
    assert (mmpbsa._mpi_problem() is None) == works


def test_the_velocities_are_recorded_by_the_run_that_used_them(tmp_path: Path, monkeypatch) -> None:
    """The option may change between prepare and the first stage."""
    from mdflow import pipeline, production
    _system(tmp_path)
    _restart(tmp_path / "moving.rst7", velocities=True)
    _fake_engines(monkeypatch)
    monkeypatch.setattr(production, "_concat_segments", lambda *a: None)
    text = ("replicas: 1\ninput: {parm7: system.parm7, rst7: moving.rst7, start: production%s}\n"
            "md: {production: {total_steps: 200, split_segments: 1}}\n")
    pipeline.run_replicas(_config(tmp_path, text % ""), tmp_path, to_stage="prepare")
    pipeline.run_replicas(_config(tmp_path, text % ", coordinates_only: true"), tmp_path, to_stage="production")
    log = [json.loads(line) for line in (tmp_path / "rep01/run.log").read_text().splitlines()]
    assert [r["source"] for r in log if r["event"] == "velocities"] == ["drawn"]
    assert "irest=0" in next((tmp_path / "rep01/f_pr").glob("*.in")).read_text()
    assert "new_velocities" not in (tmp_path / "a_top/prepare_summary.json").read_text()


# ---------------------------------------------------------------- job scripts


def test_gpus_requested_among_the_other_uge_resources(tmp_path: Path) -> None:
    from mdflow.sites.runner import render_submit_script

    def script(**site):
        return render_submit_script({"scheduler": "uge", "ngpus": 1, "ncpus": 1, **site}, tmp_path, tmp_path / "system.yaml")
    assert script(uge_resources=["gpu=1"]).count("#$ -l gpu=1") == 1
    assert "#$ -l h_rt=1:0:0,gpu=1" in script(uge_resources=["h_rt=1:0:0,gpu=1"])
    for resources in ([], ["gpu=2"], ["h_rt=1:0:0"]):
        with pytest.raises(ValueError, match="uge_gpu_resource"):
            script(uge_resources=resources)


def test_the_record_names_the_processing_of_each_source() -> None:
    from mdflow.sampling import _processing
    boxed, plain = {"periodic": True}, {"periodic": False}
    assert _processing([boxed]) == "cpptraj: periodic bond repair and imaging, then common-reference fit"
    assert "imaging and" not in _processing([plain]) and "no imaging (no box)" in _processing([plain])
    assert "no imaging (no box) or periodic bond repair" in _processing([plain, boxed])


def test_an_equilibration_with_other_stages_is_explained(tmp_path: Path, monkeypatch) -> None:
    from mdflow import pipeline
    d = tmp_path / "c_eq"
    d.mkdir()
    cfg = _config(tmp_path, "input: {pdb: in.pdb}\n")
    monkeypatch.setattr(pipeline, "completed_prefix", lambda folder, stems: 8)
    text = pipeline._other_stage_count(cfg, d, "equilibrate")
    assert "8 finished stages" in text and "asks for 9" in text and "7 NPT stages" in text
    (d / "md9.in").write_text("x")                       # the ninth stage has begun: only unfinished
    assert pipeline._other_stage_count(cfg, d, "equilibrate") == ""


def test_the_box_is_compared_with_the_length_of_the_solute() -> None:
    import types

    import numpy as np
    from mdflow.topology import _image_distance_when_turned

    def atom(i):
        return types.SimpleNamespace(idx=i, atomic_number=6)
    solute = types.SimpleNamespace(name="LIG", atoms=[atom(0), atom(1)])
    water = types.SimpleNamespace(name="WAT", atoms=[atom(2)])
    top = types.SimpleNamespace(residues=[solute, water], coordinates=np.array([[0, 0, 0], [30.0, 0, 0], [99, 0, 0]]))
    assert _image_distance_when_turned(top, np.diag([50.0, 38.0, 41.0])) == pytest.approx(8.0)
    skew = np.array([[40.0, 0, 0], [20.0, 40 * 3 ** 0.5 / 2, 0], [0, 0, 60.0]])      # width 34.64
    assert _image_distance_when_turned(top, skew) == pytest.approx(40 * 3 ** 0.5 / 2 - 30)


def test_a_heading_is_not_a_finished_stage(tmp_path: Path) -> None:
    from mdflow import mmpbsa, pipeline
    cfg = _config(tmp_path, "input: {pdb: in.pdb}\nmmpbsa: {decomp: [2]}\n")
    e_mm = tmp_path / "g_mmpbsa"
    e_mm.mkdir()
    (e_mm / "DECOMP_MMPBSA_PER_RESIDUE.dat").write_text("x")
    for text, done in (("GENERALIZED BORN:\n", False), (mmpbsa_results(), True), (mmpbsa_results("pb"), True)):
        (e_mm / "RESULTS_MMPBSA.dat").write_text(text)
        assert mmpbsa.finished(e_mm, cfg) is done and pipeline.status(tmp_path, cfg)["mmpbsa"] is done
    (e_mm / "DECOMP_MMPBSA_PER_RESIDUE.dat").unlink()
    assert not mmpbsa.finished(e_mm, cfg)


def test_two_names_of_one_atom_are_found_in_the_topology(tmp_path: Path) -> None:
    from mdflow.restraints import emit_disang
    parm = _parm(tmp_path / "s.parm7", [("ALA", [("N", 7), ("CA", 6)]), "LIG"])
    angle = {"r2": 150, "r3": 180, "k": 100}
    with pytest.raises(ValueError, match="names one atom of the topology twice"):
        emit_disang([{"atoms": [":1@N", ":1@CA", "1@N"], **angle}], parm, tmp_path / "d")
    assert emit_disang([{"atoms": [":1@N", ":1@CA", ":2@CA"], **angle}], parm, tmp_path / "d") == 1


def test_trajectories_that_differ_only_in_the_middle_are_two(tmp_path: Path) -> None:
    import numpy as np
    from parmed.amber import NetCDFTraj

    from mdflow.topology import _refuse_equal_trajectories

    def write(name, middle):
        xyz = np.zeros((121, 2, 3))
        xyz[60] = middle
        out = NetCDFTraj.open_new(str(tmp_path / name), 2, box=False)
        for i, frame in enumerate(xyz):
            out.add_coordinates(frame)
            out.add_time(float(i))
        out.close()
        return tmp_path / name
    a, b, c = write("a.nc", 1.0), write("b.nc", 2.0), write("c.nc", 1.0)
    _refuse_equal_trajectories([a, b])
    with pytest.raises(ValueError, match="hold the same data"):
        _refuse_equal_trajectories([a, b, c])


def test_the_numerical_born_model_has_its_own_section(tmp_path: Path) -> None:
    from mdflow.analysis import AnalysisError, parse_mmpbsa
    path = tmp_path / "r.dat"
    both = "|&gb\n|  igb=%d, saltcon=0.15,\n|/\n" + mmpbsa_results(total=1.0) \
        + mmpbsa_results(total=2.0).replace("GENERALIZED BORN:", "GENERALIZED BORN (GBNSR6):")
    path.write_text(both % 66)
    assert parse_mmpbsa(path, "gb")["delta_total_mean"] == 2.0
    path.write_text(both % 8)
    assert parse_mmpbsa(path, "gb")["delta_total_mean"] == 1.0
    path.write_text("|&gb\n|  igb=66, saltcon=0.15,\n|/\n" + mmpbsa_results())
    with pytest.raises(AnalysisError, match="GBNSR6"):
        parse_mmpbsa(path, "gb")
    cfg = _config(tmp_path, "input: {pdb: in.pdb}\nmmpbsa: {igb: 66, decomp: []}\n")
    assert cfg["mmpbsa"]["igb"] == 66 and cfg["mmpbsa"]["radii"] == "mbondi3"


NET_CHARGE = ("WARNING 1 [file solvated.top, line 36402]:\n  You are using Ewald electrostatics in a system with net charge. "
              "This can\n  lead to severe artifacts, such as ions moving into regions with low\n  dielectric.\n\n")


@pytest.mark.parametrize("text, code, ok", [
    ("NOTE 1 [file ions.mdp]:\n  For a correct single-point energy\n\n", 0, True), (NET_CHARGE, 0, True),
    ("WARNING 1 [file ions.mdp]:\n  Unknown left-hand 'rvdq' in parameter file\n\n", 0, False), ("Fatal error\n", 1, False)])
def test_only_the_warning_about_the_charge_is_passed(tmp_path: Path, monkeypatch, text, code, ok) -> None:
    import types

    from mdflow import topology
    monkeypatch.setattr(topology.subprocess, "run", lambda *a, **k: types.SimpleNamespace(stdout=text, returncode=code))
    if ok:
        topology._grompp_before_ions(["gmx", "grompp"], tmp_path)
    else:
        with pytest.raises(RuntimeError, match="does not accept the solvated system"):
            topology._grompp_before_ions(["gmx", "grompp"], tmp_path)
