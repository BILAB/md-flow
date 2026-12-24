"""Regressions for analysis of small AMBER systems and discontinuous windows."""
from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
import yaml

from mdflow.analysis import AnalysisError, _coordinates, _reference_coords, load_topology, parse_mmpbsa, run_analysis
from mdflow.report import write_report
from mdflow.sampling import sample_snapshots
from test_analysis_sampling_report import MM_RESULT, _solvated, _synthetic, _two_replicas


def _trajectory(path, frames, box=(40, 40, 40, 90, 90, 90)):
    from parmed.amber import NetCDFTraj

    trajectory = NetCDFTraj.open_new(str(path), len(frames[0]), box=box is not None)
    try:
        for i, xyz in enumerate(frames):
            trajectory.add_coordinates(xyz)
            if box is not None:
                trajectory.add_box(box)
            trajectory.add_time(10 * i)
    finally:
        trajectory.close()


def _run(path, cfg):
    path.write_text(yaml.safe_dump(cfg))
    out = path.parent / "analysis"
    return out, run_analysis(path, out)


@pytest.mark.parametrize("angle", [90, 109.471220634, None], ids=["orthogonal", "octahedron", "no_box"])
def test_bond_repair_in_reference_trajectory_and_sampling(tmp_path, angle):
    path, cfg = _synthetic(tmp_path)
    xyz = _coordinates(tmp_path / "reference.nc")[0]
    split = xyz.copy()
    box = None
    if angle is not None:
        box = (40, 40, 40, angle, angle, angle)
        beta = np.deg2rad(angle)
        split[5] += 40 * np.array([np.cos(beta), np.sin(beta), 0])
    _trajectory(tmp_path / "ref.nc", [split], box)
    _trajectory(tmp_path / "frames.nc", [xyz, split], box)
    cfg["reference"]["path"] = "ref.nc"
    cfg["replicas"][0]["trajectories"][0].update(path="frames.nc", end=2)
    cfg["observables"].append({"id": "bond", "kind": "distance", "atoms": ["@5", "@6"]})
    out, result = _run(path, cfg)
    frames = json.loads((out / "frames.json").read_text())
    assert [f["observables"]["bond"] for f in frames] == pytest.approx([1, 1], abs=1e-5)
    assert result["replicas"][0]["substrate_rmsd_A"]["max"] == pytest.approx(0, abs=1e-5)
    snapshots = tmp_path / "snapshots"
    manifest = sample_snapshots(out, snapshots, method="uniform", count=2, seed=1)
    for snapshot in manifest["snapshots"]:
        sampled = _reference_coords(snapshots / snapshot["coordinates"], 1, 9)
        assert np.linalg.norm(sampled[5] - sampled[4]) == pytest.approx(1, abs=1e-5)


def test_hydrogen_bond_across_periodic_boundary(tmp_path):
    path, cfg = _synthetic(tmp_path)
    xyz = _coordinates(tmp_path / "reference.nc")[0]
    xyz[4:6] = [[20.5, 1, 1], [21.5, 1, 1]]
    xyz[6:] = [[-16, 1, 1], [-17, 1, 1], [-16, 2, 1]]
    _trajectory(tmp_path / "edge.nc", [xyz, xyz])
    cfg["replicas"][0]["trajectories"][0].update(path="edge.nc", end=2)
    cfg["hbonds"] = [{"id": "edge", "donor_mask": "@7", "acceptor_mask": "@6", "distance": 3.0, "angle": 135}]
    _, result = _run(path, cfg)
    pair, = result["replicas"][0]["hbonds"]["edge"]["pairs"]
    assert pair["frames"] == 2
    assert pair["mean_distance_A"] == pytest.approx(2.5)
    assert pair["mean_angle_deg"] == pytest.approx(180)


def test_water_bridge_uses_periodic_image(tmp_path):
    path, cfg = _synthetic(tmp_path)
    xyz = _coordinates(tmp_path / "reference.nc")[0]
    xyz[3] = [-16, 3.5, 1]
    xyz[4:6] = [[20, 1, 1], [21.5, 1, 1]]
    xyz[6:] = [[-16, 1, 1], [-17, 1, 1], [-16, 2, 1]]
    _trajectory(tmp_path / "bridge.nc", [xyz, xyz])
    cfg["imaging"]["anchor_mask"] = "@1"
    cfg["replicas"][0]["trajectories"][0].update(path="bridge.nc", end=2)
    cfg["hbonds"] = [{"id": "edge", "donor_mask": "@4", "acceptor_mask": "@4,6", "distance": 3.0,
                      "angle": 135, "bridging_water_mask": ":WAT"}]
    _, result = _run(path, cfg)
    assert result["replicas"][0]["hbonds"]["edge"]["water_bridges"] == [
        {"residues": ["ALA_4", "LIG_5"], "frames": 2, "fraction": 1.0}]


def test_nac_segments_cut_visits_lags_and_bootstrap_blocks(tmp_path):
    path, cfg = _two_replicas(tmp_path, [3, 0, 3, 3, 3, 0, 0, 0, 0, 3, 3], [0, 1])
    cfg["replicas"] = cfg["replicas"][:1]
    window, = cfg["replicas"][0]["trajectories"]
    cfg["replicas"][0]["trajectories"] = [{**window, "end": 2}, {**window, "start": 6}]
    cfg["nac"]["criteria"] = [{"observable": "distance", "op": "<", "value": 2.5}]
    cfg["temperature_K"] = 300
    cfg["nac_statistics"] = {"block_frames": 4, "resamples": 100, "seed": 1, "confidence": 0.95}
    out, result = _run(path, cfg)
    summary = result["nac_statistics"]["definitions"]["nac"]
    assert summary["blocks"] == 3
    with (out / "nac_visits.csv").open() as stream:
        runs = list(csv.DictReader(stream))
    assert [(r["start_time_ps"], r["dwell_ps"], r["censored"]) for r in runs] == [
        ("10.0", "10.0", "True"), ("50.0", "40.0", "True")]
    deviations = np.array([0, 1, 1, 1, 1, 1, 0, 0]) - 5 / 8
    numerator = deviations[0] * deviations[1] + deviations[2:-1] @ deviations[3:]
    lag_two = deviations[2:-2] @ deviations[4:]
    assert numerator > 0 and lag_two < 0
    g = 1 + 2 * numerator / (deviations @ deviations)
    assert result["replicas"][0]["correlated_error"]["nac"]["statistical_inefficiency"] == pytest.approx(g)


def test_closest_water_topologies_follow_selected_parameters(tmp_path):
    path = _solvated(tmp_path)
    cfg = yaml.safe_load(path.read_text())
    top = load_topology(tmp_path / "complex.parm7")
    expected = [-0.82, 0.41, 0.41]
    for atom, charge in zip(top.residues[9].atoms, expected):
        atom.charge = charge
    top.remake_parm()
    top.save(str(tmp_path / "charges.parm7"))
    cfg["topology"] = "charges.parm7"
    out, _ = _run(path, cfg)
    snapshots = tmp_path / "snapshots"
    manifest = sample_snapshots(out, snapshots, method="uniform", count=4, seed=1,
                                closest_waters=1, closest_to="@5-6", water_mask=":WAT")
    first, second, third, _ = manifest["snapshots"]
    chosen = load_topology(snapshots / second.get("topology", "selected.parm7"))
    assert [atom.charge for atom in chosen.atoms[-3:]] == pytest.approx(expected)
    assert first["topology"] == third["topology"] == "selected.parm7"
    assert second["topology"] != first["topology"]
    assert second["closest_waters"][0]["topology_residue"] == 10
    report = write_report(out, tmp_path / "report.html", sampling_dir=snapshots)
    assets = Path(report["assets"])
    exported = json.loads((assets / "manifest.json").read_text())["snapshots"][1]
    assert (assets / exported["topology"]).read_bytes() == (snapshots / second["topology"]).read_bytes()


@pytest.mark.parametrize("difference", ["model", "terms", "split", "decomp", "same"])
def test_mmpbsa_groups_compare_binding_definitions(tmp_path, difference):
    path, cfg = _two_replicas(tmp_path, [0, 1], [2, 3])
    left = MM_RESULT
    right = MM_RESULT.replace("-12.5000", "-7.5000")
    if difference == "model":
        right = right.replace("POISSON BOLTZMANN", "GENERALIZED BORN")
    if difference == "terms":
        right = right.replace("DELTA TOTAL", "VDWAALS 1.0000 2.0000 0.5000\nDELTA TOTAL")
    if difference == "decomp":
        left = "|&decomp\n|  idecomp=1,\n|/\n" + left
        right = "|&decomp\n|  idecomp=2,\n|/\n" + right
    (tmp_path / "left.dat").write_text(left)
    (tmp_path / "right.dat").write_text(right)
    cfg["mmpbsa"] = {"status": "parse", "method": "pb", "source": "synthetic result",
                     "applicability": "two frames", "entropy": "not_included",
                     "receptor_mask": "@1-4", "substrate_mask": "@5-6"}
    common = {k: cfg["mmpbsa"].pop(k) for k in ["status", "method"]}
    cfg["mmpbsa"]["replicas"] = [
        {**common, "id": "r1", "path": "left.dat"},
        {**common, "id": "r2", "path": "right.dat",
         "method": "gb" if difference == "model" else "pb",
         "receptor_mask": "@1-3" if difference == "split" else "@1-4"}]
    out, result = _run(path, cfg)
    across = result["across_replicas"]
    if difference == "same":
        assert across["quantities"]["mmpbsa.DELTA TOTAL"]["mean"] == -10
    else:
        assert "mmpbsa.DELTA TOTAL" not in across["quantities"]
        groups = across["mmpbsa_groups"]
        assert [g["quantities"]["DELTA TOTAL"]["mean"] for g in groups] == [-12.5, -7.5]
    if difference == "model":
        report = write_report(out, tmp_path / "energy.html")
        markdown = Path(report["markdown"]).read_text()
        assert "PB (r1)" in markdown and "GB (r2)" in markdown


def test_single_frame_writes_other_measurements_and_reports(tmp_path):
    path, cfg = _synthetic(tmp_path)
    cfg["replicas"][0]["trajectories"][0]["end"] = 1
    out, result = _run(path, cfg)
    assert result["pca"]["status"] == "not_available"
    assert result["replicas"][0]["substrate_rmsd_A"]["mean"] == pytest.approx(0, abs=1e-5)
    report = write_report(out, tmp_path / "single.html")
    assert "PCA requires at least two analyzed frames" in Path(report["html"]).read_text()
    sample_snapshots(out, tmp_path / "uniform", method="uniform", count=1, seed=1)
    with pytest.raises(AnalysisError, match="method=cluster needs PCA"):
        sample_snapshots(out, tmp_path / "cluster", method="cluster", count=1, seed=1)


def test_dbscan_all_noise_writes_frame_labels_and_report(tmp_path):
    path, cfg = _synthetic(tmp_path)
    cfg["clustering"] = [{"id": "noise", "method": "dbscan", "frames": "all", "mask": "@5-6",
                          "fit": False, "epsilon": 0.03, "min_points": 2}]
    out, result = _run(path, cfg)
    entry = result["clustering"]["noise"]
    assert (entry["status"], entry["clusters"], entry["noise_frames"]) == ("not_available", [], 4)
    assert [f["clusters"]["noise"] for f in json.loads((out / "frames.json").read_text())] == [-1] * 4
    report = write_report(out, tmp_path / "noise.html")
    assert "every frame as noise" in Path(report["html"]).read_text()
    with pytest.raises(AnalysisError, match="no representatives"):
        sample_snapshots(out, tmp_path / "nope", method="rmsd", clustering="noise", count=1, seed=1)


def _gate_case(root, *, ca, backbone=True):
    from parmed.amber import Rst7

    from mdflow.completion import eq_stems
    from mdflow.config import _default_config

    _, config = _synthetic(root)
    xyz = _coordinates(root / "reference.nc")[0]
    top = load_topology(Path(config["topology"]))
    names = ["N", "C", "O", "CB"] if backbone else ["CB", "CG", "CD", "CE"]
    for atom, name in zip(top.atoms[ca:4], names):
        atom.name = name
    top.remake_parm()
    a_top = root / "a_top"
    a_top.mkdir()
    parm = a_top / "complex.parm7"
    top.save(str(parm))
    cfg = _default_config()
    cfg["input"]["parm7"] = str(parm)
    cfg["md"]["equilibrate"]["keep_trajectories"] = False
    directory = root / "c_eq"
    directory.mkdir()
    final = eq_stems(cfg)[-1]
    for name in (root / "ref.rst7", directory / f"{final}.rst7"):
        restart = Rst7(natom=len(xyz))
        restart.coordinates = xyz
        restart.box = [40, 40, 40, 90, 90, 90]
        restart.write(str(name))
    (directory / "md1.in").write_text("restraintmask=':1-5 & !@H='\n")
    (directory / f"{final}.out").write_text("NSTEP = 500 TIME(PS) = 1.0 TEMP(K) = 300.0\n")
    return cfg, a_top


def test_gate_cpptraj_paths_support_spaces_and_japanese(tmp_path):
    from mdflow.gate import run_gate

    root = tmp_path / "日本語 空白"
    root.mkdir()
    cfg, a_top = _gate_case(root, ca=4)
    report = run_gate(cfg, root, a_top, root / "ref.rst7")
    assert report["criteria"]["drift"]["pass"]
    assert report["criteria"]["drift"]["value"] == pytest.approx(0, abs=1e-4)


@pytest.mark.parametrize("backbone,mask", [(True, "@1-4"), (False, "@1-6")])
def test_gate_small_system_fallback_and_explicit_mask(tmp_path, backbone, mask):
    from mdflow.config import validate_user_config
    from mdflow.gate import run_gate

    cfg, a_top = _gate_case(tmp_path, ca=2, backbone=backbone)
    report = run_gate(cfg, tmp_path, a_top, tmp_path / "ref.rst7")
    assert report["criteria"]["drift"]["pass"]
    assert report["criteria"]["drift"]["mask"] == mask
    assert json.loads((tmp_path / "c_eq/gate.json").read_text()) == report
    validate_user_config({"md": {"gate": {"rmsd_mask": "@1,2"}}})
    cfg["md"]["gate"]["rmsd_mask"] = "@1,2"
    with pytest.raises(AnalysisError, match=r"md.gate.rmsd_mask.*three atoms"):
        run_gate(cfg, tmp_path, a_top, tmp_path / "ref.rst7")
    cfg["md"]["gate"]["rmsd_mask"] = "@2-4"
    report = run_gate(cfg, tmp_path, a_top, tmp_path / "ref.rst7")
    assert report["criteria"]["drift"]["mask"] == "@2-4"


@pytest.mark.parametrize("decomp", [[], [2]], ids=["energy", "decomposition"])
def test_mmpbsa_repairs_frames_in_spaced_unicode_paths(tmp_path, monkeypatch, decomp):
    from mdflow.config import _default_config
    from mdflow.mmpbsa import run_mmpbsa

    for tool in ("tleap", "cpptraj", "ante-MMPBSA.py", "MMPBSA.py", "sander"):
        if shutil.which(tool) is None:
            pytest.skip(f"{tool} is required for the MM/PBSA control")
    if not os.environ.get("AMBERHOME"):
        monkeypatch.setenv("AMBERHOME", str(Path(shutil.which("MMPBSA.py")).resolve().parents[1]))
    script = tmp_path / "build.in"
    script.write_text("""source leaprc.protein.ff14SB
source leaprc.water.tip3p
r = sequence { ACE ALA NME }
l = sequence { ACE VAL NME }
translate l { 0.0 9.0 0.0 }
w = sequence { WAT }
translate w { 0.0 0.0 8.0 }
s = combine { r l w }
set s box { 40.0 40.0 40.0 }
saveamberparm s control.parm7 control.rst7
quit
""")
    subprocess.run(["tleap", "-f", script.name], cwd=tmp_path, capture_output=True, check=True)
    parm = tmp_path / "control.parm7"
    top = load_topology(parm)
    xyz = _reference_coords(tmp_path / "control.rst7", 1, len(top.atoms))
    split = xyz.copy()
    split[top.residues[4].atoms[0].idx, 0] += 40
    _trajectory(tmp_path / "plain.nc", [xyz, xyz, xyz, xyz])
    cfg = _default_config()
    cfg["mmpbsa"].update(ligand_mask=":4-6", decomp=decomp, startframe=2, endframe=4, interval=2)
    plain = run_mmpbsa(cfg, tmp_path, parm, tmp_path / "plain.nc", None)
    workdir = tmp_path / "日本語 空白"
    workdir.mkdir()
    copied = workdir / "complex 日本語.parm7"
    shutil.copyfile(parm, copied)
    _trajectory(workdir / "frames 日本語.nc", [xyz, split, xyz, split])
    wrapped = run_mmpbsa(cfg, workdir, copied, workdir / "frames 日本語.nc", None)
    expected = parse_mmpbsa(Path(plain["results"]), "gb")["delta_total_mean"]
    observed = parse_mmpbsa(Path(wrapped["results"]), "gb")["delta_total_mean"]
    assert observed == pytest.approx(expected, abs=1e-4)
    assert ("decomp_per_residue" in wrapped) == bool(decomp)


def test_report_replica_label_fallback_has_mapping(tmp_path, monkeypatch):
    import warnings

    from mdflow import report

    path, cfg = _synthetic(tmp_path)
    cfg["replicas"][0]["id"] = "独立 1"
    out, _ = _run(path, cfg)
    monkeypatch.setattr(report, "_replica_font", lambda names: None, raising=False)
    with warnings.catch_warnings(record=True) as seen:
        result = write_report(out, tmp_path / "labels.html")
    assert not any("Glyph" in str(w.message) for w in seen)
    for key in ("html", "markdown"):
        output = Path(result[key]).read_text()
        assert "Replica labels" in output and "rep1" in output and "独立 1" in output


def test_thermo_averages_use_union_of_selected_time_windows(tmp_path):
    path, cfg = _synthetic(tmp_path)
    window, = cfg["replicas"][0]["trajectories"]
    cfg["replicas"][0].update(trajectories=[{**window, "end": 2}, {**window, "start": 4}],
                              energy_outputs=["records.out"])
    cfg["energy_block_size_records"] = 2
    with (tmp_path / "records.out").open("w") as stream:
        for index in range(7):
            temp = 300 if index <= 2 or index == 6 else 900
            stream.write(f"NSTEP = {index} TIME(PS) = {5 * index} TEMP(K) = {temp}\n")
    out, result = _run(path, cfg)
    thermo = result["replicas"][0]["thermo"]
    assert thermo["quantities"]["temperature_K"]["mean"] == 300
    with (out / thermo["file"]).open() as stream:
        assert [float(row["time_ps"]) for row in csv.DictReader(stream)] == [0, 5, 10, 30]
