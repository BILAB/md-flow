"""Independent numerical controls plus actual cpptraj coordinate/extraction checks."""
from __future__ import annotations

import itertools
import json
import os
from pathlib import Path
import shutil

import numpy as np
import pytest
import yaml

from mdflow.analysis import (AnalysisError, _reference_coords, block_summary, common_pca,
                             evaluate_nac, load_topology, parse_mmpbsa, run_analysis, run_cpptraj)
from mdflow.nac_statistics import GAS_CONSTANT, block_bootstrap, visits
from mdflow.sampling import cluster_representatives, sample_snapshots, spread_representatives
from mdflow.report import write_report


@pytest.mark.parametrize("op,expected", [("<", [1, 0, 0]), ("<=", [1, 1, 0]),
                                        (">", [0, 0, 1]), (">=", [0, 1, 1])])
def test_nac_exact_boundaries(op, expected):
    definition = {"source": "independent boundary control", "criteria": [
        {"observable": "d", "op": op, "value": 2}]}
    np.testing.assert_array_equal(evaluate_nac({"d": np.array([1., 2., 3.])}, definition), expected)


def test_nac_and_zero_hits_and_nonfinite():
    definition = {"source": "control", "criteria": [
        {"observable": "d", "op": "<=", "value": 2},
        {"observable": "a", "op": ">", "value": 150}]}
    np.testing.assert_array_equal(evaluate_nac({"d": np.array([2, 1, 3]),
                                              "a": np.array([150, 151, 180])}, definition), [0, 1, 0])
    definition["criteria"][0]["value"] = 0
    assert evaluate_nac({"d": np.array([1]), "a": np.array([180])}, definition).sum() == 0
    with pytest.raises(AnalysisError, match="finite"):
        evaluate_nac({"d": np.array([np.nan]), "a": np.array([180])}, definition)
    with pytest.raises(AnalysisError, match="source"):
        evaluate_nac({"d": np.array([1])}, {"criteria": definition["criteria"]})


def test_nac_alternative_pairs_keep_same_frame_and_count_overlap_once():
    from mdflow.analysis import evaluate_nac_channels
    definition = {"source": "independent paired-channel control", "any_of": [
        {"id": "pair1", "criteria": [{"observable": "d1", "op": "<=", "value": 3.41},
                                     {"observable": "a1", "op": ">=", "value": 157},
                                     {"observable": "a1", "op": "<=", "value": 180}]},
        {"id": "pair2", "criteria": [{"observable": "d2", "op": "<=", "value": 3.41},
                                     {"observable": "a2", "op": ">=", "value": 157}]}]}
    observations = {"d1": np.array([3.41, 3.4, 4, 3.3, 4]),
                    "a1": np.array([157, 100, 170, 180, 180]),
                    "d2": np.array([3.2, 3.3, 3.4, 4, 4]),
                    "a2": np.array([170, 170, 156, 170, 170])}
    channels = evaluate_nac_channels(observations, definition)
    np.testing.assert_array_equal(channels["pair1"], [1, 0, 0, 1, 0])
    np.testing.assert_array_equal(channels["pair2"], [1, 1, 0, 0, 0])
    # Frame 3 cannot mix pair2's short distance with pair1's valid angle.
    # Frame 1 satisfies both channels, but contributes only one union hit.
    np.testing.assert_array_equal(evaluate_nac(observations, definition), [1, 1, 0, 1, 0])
    assert evaluate_nac(observations, definition).sum() == 3
    observations["d2"] = observations["d2"][:-1]
    with pytest.raises(AnalysisError, match="frame counts"):
        evaluate_nac(observations, definition)


@pytest.mark.parametrize("channels", [[], {}, [{"id": "p", "criteria": []}],
    [{"id": "p", "criteria": [{"observable": "d", "op": "<=", "value": 1}]},
     {"id": "p", "criteria": [{"observable": "d", "op": "<=", "value": 2}]}],
    [{"id": "p", "any_of": []}], [{"id": "bad name", "criteria": []}]])
def test_nac_invalid_alternatives_are_rejected(channels):
    with pytest.raises(AnalysisError):
        evaluate_nac({"d": np.array([1.0])}, {"source": "control", "any_of": channels})
    with pytest.raises(AnalysisError, match="not both"):
        evaluate_nac({"d": np.array([1.0])}, {"source": "control", "criteria": [], "any_of": channels})


def test_block_summaries_are_descriptive():
    summary = block_summary([0, 0, 1, 1, 10], 2)
    assert [block["mean"] for block in summary["blocks"]] == [0, 1, 10]
    assert [block["complete"] for block in summary["blocks"]] == [True, True, False]
    assert summary["mean"] == 2.4
    assert "correlated" in summary["uncertainty"]
    assert not {"ci", "sem", "converged"} & summary.keys()


def test_pca_covariance_and_common_centering():
    coords = np.zeros((4, 1, 3))
    coords[:, 0, 0] = [-3, -1, 1, 3]
    model, projections = common_pca(coords, 1)
    assert model["eigenvalues_A2"] == pytest.approx([20 / 3])
    assert model["explained_fraction"] == [1.0]
    np.testing.assert_allclose(projections[:, 0], [-3, -1, 1, 3])
    np.testing.assert_allclose(model["basis"], [[1, 0, 0]])
    # Each replica's projections are not re-centered separately.
    assert projections[:2].mean() == -2
    assert projections[2:].mean() == 2
    zero, projection = common_pca(np.ones((3, 1, 3)), 2)
    assert zero["zero_variance"] is True
    assert np.count_nonzero(projection) == 0
    with pytest.raises(AnalysisError, match="dimensions"):
        common_pca(coords[:1], 1)


def test_cluster_real_representatives_and_count():
    points = np.array([[0, 0], [0, 1], [0, 2], [10, 0], [10, 1], [10, 2]])
    chosen = cluster_representatives(points, 2, 13)
    assert set(chosen) == {1, 4}
    assert chosen == cluster_representatives(points, 2, 13)
    with pytest.raises(AnalysisError, match="distinct"):
        cluster_representatives(np.zeros((10, 2)), 2, 13)


MM_RESULT = """All units are reported in kcal/mole.
POISSON BOLTZMANN:
Energy Component            Average              Std. Dev.   Std. Err. of Mean
Differences (Complex - Receptor - Ligand):
DELTA TOTAL                  -12.5000              2.5000      0.5000
"""


def test_mmpbsa_headers_units_and_failed_controls(tmp_path):
    path = tmp_path / "RESULTS_MMPBSA.dat"
    path.write_text(MM_RESULT)
    parsed = parse_mmpbsa(path, "pb")
    assert parsed["delta_total_mean"] == -12.5
    assert parsed["reported_std_error"] == 0.5
    assert parsed["units"] == "kcal/mole"
    with pytest.raises(AnalysisError, match="GENERALIZED"):
        parse_mmpbsa(path, "gb")
    for text, message in [(MM_RESULT.replace("kcal/mole", "unknown"), "units"),
                          (MM_RESULT.replace("-12.5000", "nan"), "values"),
                          (MM_RESULT.replace("Energy Component", "Unknown"), "column"),
                          (MM_RESULT + "DELTA TOTAL -5 1 0.5\n", "exactly one")]:
        path.write_text(text)
        with pytest.raises(AnalysisError, match=message):
            parse_mmpbsa(path, "pb")


def test_cpptraj_failure_retains_diagnostics(tmp_path):
    with pytest.raises(RuntimeError, match="cpptraj failed"):
        run_cpptraj(shutil.which("false"), tmp_path, ["parm missing.parm7"], "failure")
    assert (tmp_path / "failure.in").is_file()
    assert (tmp_path / "failure.log").is_file()


@pytest.mark.parametrize("method,name,mean,error", [
    ("pb", "02_Poisson_Boltzmann", -5.6364, 1.3486),
    ("gb", "01_Generalized_Born", -65.9632, 2.1060)])
def test_actual_ambertools_reference_results(method, name, mean, error):
    root = os.environ.get("MDFLOW_TEST_MMPBSA_RESULTS")
    if root is None:
        pytest.skip("Set MDFLOW_TEST_MMPBSA_RESULTS to AmberTools/test/mmpbsa_py")
    result = parse_mmpbsa(Path(root) / name / "FINAL_RESULTS_MMPBSA.dat.save", method)
    assert result["delta_total_mean"] == mean
    assert result["reported_std_error"] == error


def _synthetic(tmp_path):
    import parmed as pmd
    from parmed.amber import AmberParm, NetCDFTraj
    from parmed.topologyobjects import AtomType, Bond, BondType
    structure = pmd.Structure()
    for i, name in enumerate(["CA", "CA", "CA", "CA", "C1", "C2", "O", "H1", "H2"]):
        atomic_number = 1 if name.startswith("H") else 8 if name == "O" else 6
        mass = {1: 1.008, 6: 12.01, 8: 16.0}[atomic_number]
        atom_type = AtomType(f"T{atomic_number}", atomic_number, mass, atomic_number)
        atom_type.set_lj_params(0.1, 1.5)
        atom = pmd.Atom(name=name, type=atom_type.name, mass=mass, atomic_number=atomic_number)
        atom.atom_type = atom_type
        structure.add_atom(atom, "ALA" if i < 4 else "LIG" if i < 6 else "WAT",
                           i + 1 if i < 4 else 5 if i < 6 else 6)
    bond_type = BondType(100.0, 1.5)
    structure.bond_types.append(bond_type)
    for a, b in [(0, 1), (1, 2), (2, 3), (4, 5), (6, 7), (6, 8)]:
        structure.bonds.append(Bond(structure.atoms[a], structure.atoms[b], type=bond_type))
    structure.box = [40, 40, 40, 90, 90, 90]
    native = np.array([[1, 1, 1], [3, 1, 1], [1, 3, 1], [1, 1, 3],
                       [5, 1, 1], [6, 1, 1], [8, 1, 1], [8, 2, 1], [8, 1, 2]], dtype=float)
    structure.coordinates = native
    topology = tmp_path / "complex.parm7"
    AmberParm.from_structure(structure).save(str(topology))

    def trajectory(name, offsets, transformed):
        path = tmp_path / name
        traj = NetCDFTraj.open_new(str(path), 9, box=True)
        for frame, offset in enumerate(offsets):
            xyz = native.copy()
            xyz[4:6, 0] += offset
            if transformed:
                rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
                xyz = xyz @ rotation.T + [20, 12, 4]
                if frame % 2:
                    xyz[4:6, 0] += 40  # image the ligand as a whole molecule
            traj.add_coordinates(xyz)
            traj.add_box([40, 40, 40, 90, 90, 90])
            traj.add_time(frame * 10)
        traj.close()
        return path

    trajectory("reference.nc", [0], False)
    trajectory("rep1.nc", [0, 1, 2, 3], True)
    trajectory("rep2.nc", [4, 5, 6, 7], True)
    executable = os.environ.get("MDFLOW_TEST_CPPTRAJ") or shutil.which("cpptraj")
    if not executable:
        pytest.skip("Real cpptraj check: set MDFLOW_TEST_CPPTRAJ to an AmberTools executable")
    config = {"version": 1, "case": "rigid-body control", "topology": str(topology),
              "cpptraj": executable, "reference": {"path": "reference.nc", "frame": 1},
              "imaging": {"anchor_mask": "@1-4"},
              "masks": {"fit": "@1-4", "protein_rmsd": "@1-4", "substrate_rmsd": "@5-6",
                        "rmsf": "@5", "pca": "@5", "snapshot": "@1-9"},
              "replicas": [{"id": "r1", "stage": "pr", "unrestrained": True,
                            "trajectories": [{"path": "rep1.nc", "start": 1, "end": 4, "stride": 1,
                                              "time_origin_ps": 0, "frame_interval_ps": 10}]}],
              "observables": [{"id": "distance", "kind": "distance", "atoms": ["@2", "@5"]},
                              {"id": "angle", "kind": "angle", "atoms": ["@2", "@5", "@6"]}],
              "nac": {"source": "synthetic control; not a scientific threshold", "occurrence": True,
                      "criteria": [{"observable": "distance", "op": "<=", "value": 3},
                                   {"observable": "angle", "op": ">=", "value": 180}]},
              "block_size_frames": 3, "pca": {"components": 1}}
    path = tmp_path / "analysis.yaml"
    path.write_text(yaml.safe_dump(config))
    return path, config


@pytest.fixture
def real_analysis(tmp_path):
    path, config = _synthetic(tmp_path)
    out = tmp_path / "analysis"
    result = run_analysis(path, out)
    return tmp_path, path, config, out, result


def test_real_alternative_nac_counts_sampling_and_report(tmp_path):
    path, config = _synthetic(tmp_path)
    config["nac"].pop("criteria")
    config["nac"]["any_of"] = [
        {"id": "near", "criteria": [{"observable": "distance", "op": "<=", "value": 3.01}]},
        {"id": "middle", "criteria": [{"observable": "distance", "op": ">=", "value": 2.99},
                                      {"observable": "distance", "op": "<=", "value": 4.01}]}]
    path.write_text(yaml.safe_dump(config))
    out = tmp_path / "analysis"
    result = run_analysis(path, out)
    nac = result["replicas"][0]["nac"]
    assert (nac["count"], nac["denominator"]) == (3, 4)
    assert nac["channels"]["near"]["count"] == nac["channels"]["middle"]["count"] == 2
    frames = json.loads((out / "frames.json").read_text())
    assert frames[1]["nac_channels"] == {"near": True, "middle": True}
    assert "nac_near,nac_middle" in (out / "frames.csv").read_text().splitlines()[0]
    snapshots = sample_snapshots(out, tmp_path / "snapshots", method="uniform", count=3, seed=17, nac_only=True)
    assert [s["frame"] for s in snapshots["snapshots"]] == [1, 2, 3]
    target = tmp_path / "report.html"
    write_report(out, target, sampling_dir=tmp_path / "snapshots")
    assert "Alternative NAC channels" in target.read_text()
    assert "3 / 4" in target.read_text()
    assert "near" in target.with_suffix(".md").read_text()


def test_real_cpptraj_fit_imaging_rmsf_pca_and_native_extraction(real_analysis):
    tmp_path, path, config, out, result = real_analysis
    rep = result["replicas"][0]
    assert rep["protein_rmsd_A"]["max"] < 1e-4
    frames = json.loads((out / "frames.json").read_text())
    np.testing.assert_allclose([f["substrate_rmsd_A"] for f in frames], [0, 1, 2, 3], atol=1e-4)
    np.testing.assert_allclose([f["observables"]["distance"] for f in frames], [2, 3, 4, 5], atol=1e-4)
    np.testing.assert_allclose([f["observables"]["angle"] for f in frames], 180, atol=1e-4)
    assert rep["nac"]["count"] == 2
    assert rep["nac"]["denominator"] == 4
    assert rep["rmsf"][0]["atom"] == 5
    assert rep["rmsf"][0]["rmsf_A"] == pytest.approx(np.sqrt(1.25), abs=1e-4)
    pca = json.loads((out / "pca.json").read_text())
    assert pca["eigenvalues_A2"] == pytest.approx([5 / 3], abs=1e-5)
    manifest = sample_snapshots(out, tmp_path / "snapshots", method="uniform", count=2, seed=12,
                                nac_only=True)
    assert [s["frame"] for s in manifest["snapshots"]] == [1, 2]
    assert all(s["atoms"] == 9 for s in manifest["snapshots"])
    assert manifest["selection_mask"] == "@1-9"  # water explicitly retained
    mapping = json.loads((tmp_path / "snapshots" / "atom_mapping.json").read_text())
    assert mapping[-1]["topology_atom"] == 9
    assert mapping[-1]["resname"] == "WAT"
    for snapshot in manifest["snapshots"]:
        xyz = _reference_coords(tmp_path / "snapshots" / snapshot["coordinates"], 1, 9)
        assert np.linalg.norm(xyz[4] - xyz[1]) == pytest.approx(snapshot["frame"] + 1, abs=1e-5)
        assert snapshot["source_sha256"] == result["sources"][0]["sha256"]
    with pytest.raises(FileExistsError):
        run_analysis(path, out)
    with pytest.raises(AnalysisError, match="only 2 eligible"):
        sample_snapshots(out, tmp_path / "too_many", method="uniform", count=3, seed=1, nac_only=True)


def test_real_multi_replica_common_basis_and_exclusions(tmp_path):
    path, config = _synthetic(tmp_path)
    second = json.loads(json.dumps(config["replicas"][0]))
    second["id"] = "r2"
    second["trajectories"][0]["path"] = "rep2.nc"
    config["replicas"].extend([second, {"id": "failed", "stage": "pr", "unrestrained": True,
                                        "status": "failed", "reason": "control"}])
    path.write_text(yaml.safe_dump(config))
    result = run_analysis(path, tmp_path / "analysis")
    frames = json.loads((tmp_path / "analysis" / "frames.json").read_text())
    assert result["frames"] == 8
    assert result["replicas"][2]["status"] == "failed"
    assert result["replicas"][1]["nac"]["count"] == 0
    assert np.mean([f["pc"][0] for f in frames[:4]]) == pytest.approx(-2, abs=1e-5)
    assert np.mean([f["pc"][0] for f in frames[4:]]) == pytest.approx(2, abs=1e-5)
    manifest = sample_snapshots(tmp_path / "analysis", tmp_path / "clusters", method="cluster",
                                count=2, seed=17)
    assert len(manifest["snapshots"]) == 2
    assert len({(s["replica"], s["frame"]) for s in manifest["snapshots"]}) == 2


def test_real_restart_reference_and_restrained_geometry(tmp_path):
    from parmed.amber import Rst7
    path, config = _synthetic(tmp_path)
    restart = Rst7(natom=9)
    restart.coordinates = _reference_coords(tmp_path / "reference.nc", 1, 9)
    restart.box = [40, 40, 40, 90, 90, 90]
    restart.write(str(tmp_path / "reference.rst7"))
    config["reference"]["path"] = "reference.rst7"
    config["replicas"][0].update(stage="rest_pr", unrestrained=False)
    config["nac"]["occurrence"] = False
    path.write_text(yaml.safe_dump(config))
    result = run_analysis(path, tmp_path / "analysis")
    assert result["replicas"][0]["nac"]["count"] == 2
    assert result["replicas"][0]["nac"]["occurrence"] is False


@pytest.mark.parametrize("change,message", [
    ("empty", "no atoms"), ("injection", "single-token"), ("restrained", "unrestrained production"),
    ("time", "time mismatch"), ("bounds", "exceeds"), ("atoms", "distinct atom"),
    ("duplicate", "Repeated source"), ("reference", "Reference frame")])
def test_real_bad_inputs_fail_explicitly(tmp_path, change, message):
    path, config = _synthetic(tmp_path)
    if change == "empty":
        config["masks"]["pca"] = "@DOESNOTEXIST"
    elif change == "injection":
        config["masks"]["pca"] = "@CA\nquit"
    elif change == "restrained":
        config["replicas"][0]["unrestrained"] = False
    elif change == "time":
        config["replicas"][0]["trajectories"][0]["time_origin_ps"] = 1
    elif change == "bounds":
        config["replicas"][0]["trajectories"][0]["end"] = 10
    elif change == "atoms":
        config["observables"][0]["atoms"] = ["@1-2", "@5"]
    elif change == "duplicate":
        config["replicas"][0]["trajectories"] *= 2
    else:
        config["reference"]["frame"] = 8
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(AnalysisError, match=message):
        run_analysis(path, tmp_path / "bad")
    assert json.loads((tmp_path / "bad" / "status.json").read_text())["status"] == "failed"


def test_real_zero_nac_sampling_and_changed_source(real_analysis):
    tmp_path, path, config, out, result = real_analysis
    config["nac"]["criteria"][0]["value"] = 0
    path.write_text(yaml.safe_dump(config))
    zero = run_analysis(path, tmp_path / "zero")
    assert zero["replicas"][0]["nac"]["fraction"] == 0
    with pytest.raises(AnalysisError, match="only 0 eligible"):
        sample_snapshots(tmp_path / "zero", tmp_path / "zero_snap", method="uniform", count=1,
                         seed=1, nac_only=True)
    with (tmp_path / "rep1.nc").open("ab") as stream:
        stream.write(b"changed")
    with pytest.raises(AnalysisError, match="changed after"):
        sample_snapshots(out, tmp_path / "changed", method="uniform", count=1, seed=1)


def test_real_window_stride_and_paths_with_spaces(tmp_path):
    path, config = _synthetic(tmp_path)
    renamed = tmp_path / "a trajectory with spaces #.nc"
    shutil.copyfile(tmp_path / "rep1.nc", renamed)
    segment = config["replicas"][0]["trajectories"][0]
    segment.update(path=renamed.name, start=2, end=4, stride=2)
    config.pop("nac")
    path.write_text(yaml.safe_dump(config))
    out = tmp_path / "analysis"
    result = run_analysis(path, out)
    frames = json.loads((out / "frames.json").read_text())
    assert result["frames"] == 2
    assert [f["frame"] for f in frames] == [2, 4]
    assert [f["time_ps"] for f in frames] == [10, 30]
    snapshot = sample_snapshots(out, tmp_path / "snapshots", method="uniform", count=1, seed=0)
    assert snapshot["snapshots"][0]["frame"] == 4
    assert snapshot["snapshots"][0]["source_trajectory"] == str(renamed)
    with pytest.raises(FileExistsError):
        sample_snapshots(out, tmp_path / "snapshots", method="uniform", count=1, seed=0)


def test_real_nac_keeps_precision_at_boundary(tmp_path):
    from parmed.amber import NetCDFTraj
    path, config = _synthetic(tmp_path)
    coords = _reference_coords(tmp_path / "reference.nc", 1, 9)
    trajectory = NetCDFTraj.open_new(str(tmp_path / "boundary.nc"), 9, box=True)
    for i, offset in enumerate([0, 0.00002]):
        xyz = coords.copy()
        xyz[4:6, 0] += offset
        trajectory.add_coordinates(xyz)
        trajectory.add_box([40, 40, 40, 90, 90, 90])
        trajectory.add_time(i * 10)
    trajectory.close()
    config["replicas"][0]["trajectories"][0].update(path="boundary.nc", end=2)
    config["nac"]["criteria"] = [{"observable": "distance", "op": "<=", "value": 2.00001}]
    path.write_text(yaml.safe_dump(config))
    result = run_analysis(path, tmp_path / "analysis")
    assert result["replicas"][0]["nac"]["count"] == 1


@pytest.mark.parametrize("kind", ["nonfinite", "atoms", "reference_box"])
def test_real_coordinate_and_box_validation(tmp_path, kind):
    from parmed.amber import NetCDFTraj
    path, config = _synthetic(tmp_path)
    natoms = 8 if kind == "atoms" else 9
    trajectory = NetCDFTraj.open_new(str(tmp_path / "invalid.nc"), natoms,
                                    box=True)
    for i in range(4):
        xyz = np.zeros((natoms, 3))
        if kind == "nonfinite":
            xyz[0, 0] = np.nan
        trajectory.add_coordinates(xyz)
        trajectory.add_box([0 if kind == "reference_box" else 40, 40, 40, 90, 90, 90])
        trajectory.add_time(i * 10)
    trajectory.close()
    if kind == "reference_box":
        config["reference"]["path"] = "invalid.nc"
    else:
        config["replicas"][0]["trajectories"][0]["path"] = "invalid.nc"
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(AnalysisError, match="Nonfinite|atom mismatch|periodic box"):
        run_analysis(path, tmp_path / "bad")


def test_changed_analysis_artifacts_rejected(real_analysis):
    tmp_path, _, _, out, _ = real_analysis
    with (out / "frames.json").open("a") as stream:
        stream.write(" ")
    with pytest.raises(AnalysisError, match="changed after"):
        sample_snapshots(out, tmp_path / "changed", method="uniform", count=1, seed=1)
    with pytest.raises(AnalysisError, match="changed after"):
        write_report(out, tmp_path / "changed.html")


def test_real_noncontiguous_snapshot_mapping(real_analysis):
    tmp_path, _, _, out, _ = real_analysis
    manifest = sample_snapshots(out, tmp_path / "mapped", method="uniform", count=1,
                                seed=0, mask="@2-9")
    mapping = json.loads((tmp_path / "mapped" / "atom_mapping.json").read_text())
    assert [a["topology_atom"] for a in mapping] == list(range(2, 10))
    assert [a["output_atom"] for a in mapping] == list(range(1, 9))
    assert manifest["snapshots"][0]["atoms"] == 8


def test_real_mmpbsa_parse_and_entropy_guard(tmp_path):
    path, config = _synthetic(tmp_path)
    (tmp_path / "RESULTS.dat").write_text(MM_RESULT)
    config["mmpbsa"] = {"status": "parse", "path": "RESULTS.dat", "method": "pb",
                         "receptor_mask": "@1-4", "substrate_mask": "@5-6",
                         "entropy": "not_included", "source": "parser control",
                         "applicability": "synthetic format control, no physical interpretation"}
    path.write_text(yaml.safe_dump(config))
    result = run_analysis(path, tmp_path / "analysis")
    assert result["mmpbsa"]["status"] == "parsed"
    assert result["mmpbsa"]["delta_total_mean"] == -12.5
    assert result["mmpbsa"]["entropy"] == "not_included"
    config["mmpbsa"]["entropy"] = "included"
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(AnalysisError, match="not entropy-corrected"):
        run_analysis(path, tmp_path / "invalid_entropy")


@pytest.mark.parametrize("status", ["failed", "not_applicable"])
def test_real_optional_mmpbsa_status_preserved(tmp_path, status):
    path, config = _synthetic(tmp_path)
    config["mmpbsa"] = {"status": status, "reason": "explicit control reason"}
    path.write_text(yaml.safe_dump(config))
    result = run_analysis(path, tmp_path / "analysis")
    assert result["mmpbsa"] == {"status": status, "reason": "explicit control reason"}


def test_three_replica_mmpbsa_partition_and_reporting(tmp_path):
    from copy import deepcopy

    path, config = _synthetic(tmp_path)
    from parmed.amber import NetCDFTraj

    original = NetCDFTraj.open_old(str(tmp_path / "rep2.nc"))
    third = NetCDFTraj.open_new(str(tmp_path / "rep3.nc"), 9, box=True)
    for index, coordinates in enumerate(original.coordinates):
        xyz = np.array(coordinates, copy=True)
        xyz[4:6, 0] += 0.25
        third.add_coordinates(xyz)
        third.add_box([40, 40, 40, 90, 90, 90])
        third.add_time(index * 10)
    original.close()
    third.close()
    for identifier in ["r2", "r3"]:
        entry = deepcopy(config["replicas"][0])
        entry["id"] = identifier
        entry["trajectories"][0]["path"] = "rep2.nc" if identifier == "r2" else "rep3.nc"
        config["replicas"].append(entry)
    for identifier, mean in [("r1", "-12.5000"), ("r2", "-7.5000")]:
        (tmp_path / f"{identifier}.dat").write_text(MM_RESULT.replace("-12.5000", mean))
    config["mmpbsa"] = {
        "method": "pb", "receptor_mask": "@1-4", "substrate_mask": "@5-6",
        "entropy": "not_included", "source": "format control",
        "applicability": "synthetic numerical control only", "replicas": [
            {"id": "r1", "status": "parse", "path": "r1.dat"},
            {"id": "r2", "status": "parse", "path": "r2.dat"},
            {"id": "r3", "status": "failed", "reason": "deliberate failed result"}]}
    path.write_text(yaml.safe_dump(config))
    out = tmp_path / "analysis"
    result = run_analysis(path, out)
    mb = result["mmpbsa"]
    assert mb["status"] == "by_replica"
    assert [r.get("delta_total_mean") for r in mb["replicas"]] == [-12.5, -7.5, None]
    assert "delta_total_mean" not in mb
    report = write_report(out, tmp_path / "three.html")
    for name in ["html", "markdown"]:
        text = Path(report[name]).read_text()
        assert "-12.5" in text and "-7.5" in text and "deliberate failed result" in text
    config["mmpbsa"]["replicas"].pop()
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(AnalysisError, match="every included replica"):
        run_analysis(path, tmp_path / "missing")


def test_global_mmpbsa_cannot_be_assigned_to_three_replicas(tmp_path):
    from mdflow.analysis import _mmpbsa, load_topology

    _, config = _synthetic(tmp_path)
    top = load_topology(Path(config["topology"]))
    with pytest.raises(AnalysisError, match="multiple replicas"):
        _mmpbsa({"status": "parse", "path": "unassigned.dat"}, tmp_path, top,
                 ["r1", "r2", "r3"])


def test_report_shared_data_portability_and_no_overwrite(real_analysis):
    pytest.importorskip("matplotlib")
    tmp_path, _, _, out, result = real_analysis
    sample_snapshots(out, tmp_path / "snapshots", method="uniform", count=2, seed=12)
    report = write_report(out, tmp_path / "report.html", sampling_dir=tmp_path / "snapshots")
    html = Path(report["html"]).read_text()
    md = Path(report["markdown"]).read_text()
    assert "data:image/png;base64," in html
    assert "data:chemical/x-pdb;base64," in html
    assert "https://" not in html  # no network assets
    assert "2 / 4" in html and "2 / 4" in md
    assert "Not supplied" in html
    assert "absent" in html and "absent" in md
    assert "<img" in html and "report_assets/rmsd.png" in md
    assert Path(report["assets"], "snapshot_001.pdb").is_file()
    assert Path(report["assets"], "writing_template.md").is_file()
    spaced = write_report(out, tmp_path / "report with spaces.md")
    assert "report%20with%20spaces_assets/rmsd.png" in Path(spaced["markdown"]).read_text()
    with pytest.raises(FileExistsError):
        write_report(out, tmp_path / "report.md")


def test_circular_statistics_for_dihedrals():
    from mdflow.analysis import circular_mean, correlated_error, replica_statistics

    mean, length = circular_mean([179, -179])
    assert abs(mean) == pytest.approx(180)
    assert length == pytest.approx(np.cos(np.deg2rad(1)))
    summary = block_summary([170, -170, 175, -175], 2, periodic=True)
    assert summary["circular"] is True
    assert [abs(block["mean"]) for block in summary["blocks"]] == pytest.approx([180, 180])
    assert summary["mean_resultant_length"] > 0.98
    assert block_summary([170, -170], 2)["mean"] == 0  # the arithmetic mean of the same values
    across = replica_statistics({"r1": 179.0, "r2": -179.0}, periodic=True)
    assert abs(across["mean"]) == pytest.approx(180)
    assert across["std_dev"] == pytest.approx(np.sqrt(2))
    wrapped = correlated_error([179, -179, 178, -178, 179, -179, 178, -178], periodic=True)
    assert wrapped["status"] == "estimated" and wrapped["std_error"] < 1


def test_replica_statistics_use_one_value_per_replica():
    from mdflow.analysis import replica_statistics

    statistics = replica_statistics({"r1": 1.0, "r2": 2.0, "r3": 3.0})
    assert (statistics["n"], statistics["mean"], statistics["std_dev"]) == (3, 2.0, 1.0)
    assert statistics["std_error"] == pytest.approx(1 / np.sqrt(3))
    single = replica_statistics({"r1": 4.0})
    assert (single["mean"], single["std_dev"], single["std_error"]) == (4.0, None, None)
    with pytest.raises(AnalysisError):
        replica_statistics({})
    with pytest.raises(AnalysisError, match="finite"):
        replica_statistics({"r1": float("nan")})


def test_correlated_error_counts_effective_samples():
    from mdflow.analysis import correlated_error

    rng = np.random.default_rng(7)
    noise = rng.normal(size=4000)
    white = correlated_error(noise)
    assert white["status"] == "estimated" and white["statistical_inefficiency"] < 1.5
    assert white["std_error"] == pytest.approx(noise.std(ddof=1) / np.sqrt(4000), rel=0.25)
    series = np.zeros(4000)
    for i in range(1, 4000):
        series[i] = 0.9 * series[i - 1] + noise[i]
    slow = correlated_error(series)
    # an AR(1) series with coefficient 0.9 has g = (1 + 0.9) / (1 - 0.9) = 19
    assert 12 < slow["statistical_inefficiency"] < 30
    assert slow["effective_samples"] == pytest.approx(4000 / slow["statistical_inefficiency"])
    assert correlated_error([1.0, 1.0, 1.0, 1.0])["status"] == "not_estimated"
    assert correlated_error([1.0, 2.0, 3.0])["status"] == "not_estimated"
    # a steady drift leaves only a few effective samples
    assert correlated_error(np.arange(100.0))["effective_samples"] < 5


MM_COMPONENTS = """All units are reported in kcal/mole.
POISSON BOLTZMANN:
Differences (Complex - Receptor - Ligand):
Energy Component            Average              Std. Dev.   Std. Err. of Mean
-------------------------------------------------------------------------------
VDWAALS                    -15.2832                1.0440              0.2334
EEL                        -11.9241                1.3279              0.2969
EPB                         28.4056                5.8341              1.3046
ENPOLAR                    -11.2828                0.0826              0.0185
EDISPER                     16.8418                0.4245              0.0949

DELTA G gas                -27.2073                1.4034              0.3138
DELTA G solv                33.9646                5.7515              1.2861

DELTA TOTAL                  6.7573                6.1355              1.3719


-------------------------------------------------------------------------------
"""

MM_DECOMP = """| Run on a test date
idecomp = 2: Per-residue decomp adding 1-4 interactions to EEL and VDW.
Energy Decomposition Analysis (All units kcal/mol): Poisson Boltzmann solvent
DELTAS:
Total Energy Decomposition:
Residue,Location,Internal,,,van der Waals,,,Electrostatic,,,Polar Solvation,,,Non-Polar Solv.,,,TOTAL,,
,,Avg.,Std. Dev.,Std. Err. of Mean,Avg.,Std. Dev.,Std. Err. of Mean,Avg.,Std. Dev.,Std. Err. of Mean,Avg.,Std. Dev.,Std. Err. of Mean,Avg.,Std. Dev.,Std. Err. of Mean
ALA   1,R ALA   1,0.0,0.0,0.0,-0.5,0.1,0.02,-1.5,0.2,0.04,1.0,0.3,0.06,0.0,0.0,0.0,-1.0,0.4,0.08
LIG   5,L LIG   1,0.0,0.0,0.0,-2.0,0.1,0.02,-3.0,0.2,0.04,1.0,0.3,0.06,0.0,0.0,0.0,-4.0,0.4,0.08

Sidechain Energy Decomposition:
Residue,Location,Internal,,,van der Waals,,,Electrostatic,,,Polar Solvation,,,Non-Polar Solv.,,,TOTAL,,
"""


def test_mmpbsa_components_and_per_residue_decomposition(tmp_path):
    from mdflow.analysis import parse_mmpbsa_decomp

    summary = tmp_path / "RESULTS.dat"
    summary.write_text(MM_COMPONENTS)
    parsed = parse_mmpbsa(summary, "pb")
    assert [item["name"] for item in parsed["components"]] == [
        "VDWAALS", "EEL", "EPB", "ENPOLAR", "EDISPER", "DELTA G gas", "DELTA G solv", "DELTA TOTAL"]
    assert parsed["components"][0] == {"name": "VDWAALS", "mean": -15.2832, "reported_std_dev": 1.044,
                                       "reported_std_error": 0.2334}
    assert parsed["components"][-1]["mean"] == parsed["delta_total_mean"] == 6.7573
    decomp = tmp_path / "DECOMP.dat"
    decomp.write_text(MM_DECOMP)
    table = parse_mmpbsa_decomp(decomp, "pb")
    assert table["units"] == "kcal/mol"
    assert [(row["resname"], row["residue"], row["partner"]) for row in table["residues"]] == [
        ("ALA", 1, "receptor"), ("LIG", 5, "ligand")]
    assert table["residues"][1]["van_der_waals"] == {"mean": -2.0, "reported_std_dev": 0.1,
                                                     "reported_std_error": 0.02}
    assert table["residues"][1]["total"]["mean"] == -4.0
    with pytest.raises(AnalysisError, match="Generalized Born"):
        parse_mmpbsa_decomp(decomp, "gb")
    for text, message in [(MM_DECOMP.replace("DELTAS:", "COMPLEX:"), "DELTAS"),
                          (MM_DECOMP.replace("van der Waals", "vdW"), "standard columns"),
                          (MM_DECOMP.replace("-4.0,0.4,0.08", "nan,0.4,0.08"), "Nonfinite"),
                          (MM_DECOMP.replace("L LIG   1", "X LIG   1"), "Malformed")]:
        decomp.write_text(text)
        with pytest.raises(AnalysisError, match=message):
            parse_mmpbsa_decomp(decomp, "pb")


MDOUT = """
 NSTEP =     5000   TIME(PS) =      10.000  TEMP(K) =   301.50  PRESS =     0.0
 Etot   =    -55000.5000  EKtot   =     13500.0000  EPtot      =    -68500.5000
 EKCMT  =         0.0000  VIRIAL  =         0.0000  VOLUME     =    229000.0000
                                                    Density    =         1.0100
 ------------------------------------------------------------------------------

 NSTEP =    10000   TIME(PS) =      20.000  TEMP(K) =   299.50  PRESS =     0.0
 Etot   =    -55010.5000  EKtot   =     13490.0000  EPtot      =    -68501.5000
 EKCMT  =         0.0000  VIRIAL  =         0.0000  VOLUME     =    229100.0000
                                                    Density    =         1.0090
 ------------------------------------------------------------------------------

      A V E R A G E S   O V E R       2 S T E P S

 NSTEP =    10000   TIME(PS) =      20.000  TEMP(K) =   300.50  PRESS =     0.0
 Etot   =    -55005.5000  EKtot   =     13495.0000  EPtot      =    -68501.0000
"""


def test_energy_records_stop_before_the_averages(tmp_path):
    from mdflow.analysis import parse_energy_records

    first, second = tmp_path / "md1.out", tmp_path / "md2.out"
    first.write_text(MDOUT)
    second.write_text(MDOUT.replace("10.000", "30.000").replace("20.000", "40.000"))
    records = parse_energy_records([first, second])
    np.testing.assert_array_equal(records["time_ps"], [10, 20, 30, 40])
    np.testing.assert_array_equal(records["temperature_K"], [301.5, 299.5, 301.5, 299.5])
    assert records["potential_energy_kcal_mol"][1] == -68501.5
    assert records["total_energy_kcal_mol"][0] == -55000.5
    assert records["density_g_cm3"][0] == 1.01 and records["volume_A3"][1] == 229100.0
    with pytest.raises(AnalysisError, match="non-increasing"):
        parse_energy_records([first, first])
    second.write_text(MDOUT.replace("301.50", "******"))
    with pytest.raises(AnalysisError, match="Unreadable"):
        parse_energy_records([second])
    second.write_text("no records")
    with pytest.raises(AnalysisError, match="No MD energy records"):
        parse_energy_records([second])


def test_measure_outputs_are_read_back(tmp_path):
    from mdflow.measures import collect_measures

    (tmp_path / "hbond_0.dat").write_text(
        "#Acceptor                DonorH           Donor   Frames         Frac      AvgDist       AvgAng\n"
        "ASP_124@O             PHE_128@H       PHE_128@N        3       0.7500       3.0240     154.1318\n"
        "ASP_124@OD1           TRP_125@H       TRP_125@N        4       1.0000       2.9040     160.5994\n")
    (tmp_path / "hbond_0_bridge.dat").write_text(
        "#Bridging Solute Residues:\n"
        "Bridge Res 1:MET  2:ILE , 4 frames.\n"
        "Bridge Res 124:ASP  289:HIP , 2 frames.\n")
    (tmp_path / "ss_total.dat").write_text(
        "#Frame   Ss[Extended] Ss[Bridge] Ss[3-10] Ss[Alpha]   Ss[Pi] Ss[Turn] Ss[Bend]\n"
        "       1        0.500      0.000    0.000     0.500    0.000    0.000    0.000\n"
        "       2        0.000      0.000    0.500     0.500    0.000    0.000    0.000\n"
        "       3        0.500      0.000    0.000     0.500    0.000    0.000    0.000\n"
        "       4        0.500      0.000    0.000     0.500    0.000    0.000    0.000\n")
    (tmp_path / "ss_sum.dat").write_text(
        "#Residue     Extended       Bridge         3-10        Alpha           Pi         Turn         Bend\n"
        "     124       0.7500       0.0000       0.2500       0.0000       0.0000       0.0000       0.0000\n"
        "     289       0.0000       0.0000       0.0000       1.0000       0.0000       0.0000       0.0000\n")
    plan = {"hbonds": [{"id": "asp", "donor_mask": ":1-310&@/N,O", "acceptor_mask": ":124&@/O", "distance": 3.5,
                        "angle": 135, "bridging_water_mask": ":WAT", "donor_residues": [1, 2, 125, 128, 289],
                        "acceptor_residues": [124]}],
            "water_sites": [], "radius_of_gyration": [], "sasa": [], "contacts": [],
            "secondary_structure": {"mask": ":124,289", "atom_indices": [], "residues": [124, 289]},
            "correlation": None}
    summary, series = collect_measures(plan, tmp_path, 4)
    pairs = summary["hbonds"]["asp"]["pairs"]
    assert [(pair["donor"], pair["frames"], pair["fraction"]) for pair in pairs] == [
        ("TRP_125@N", 4, 1.0), ("PHE_128@N", 3, 0.75)]
    # only a bridge that joins a donor-mask residue to an acceptor-mask residue is kept
    assert summary["hbonds"]["asp"]["water_bridges"] == [
        {"residues": ["ASP_124", "HIP_289"], "frames": 2, "fraction": 0.5}]
    assert summary["secondary_structure"]["classes"][:4] == ["Extended", "Bridge", "3-10", "Alpha"]
    assert summary["secondary_structure"]["residues"][0]["Extended"] == 0.75
    np.testing.assert_array_equal(series["secondary_structure.Alpha"]["values"], [0.5, 0.5, 0.5, 0.5])
    np.testing.assert_array_equal(series["secondary_structure.3-10"]["values"], [0, 0.5, 0, 0])
    (tmp_path / "hbond_0.dat").write_text("#Acceptor DonorH Donor Frames Frac AvgDist AvgAng\n"
                                          "A@O B@H B@N 5 1.25 3.0 150.0\n")
    with pytest.raises(AnalysisError, match="outside the analyzed frames"):
        collect_measures(plan, tmp_path, 4)


def _extended(tmp_path):
    """The synthetic system with every optional observable and measurement that it supports."""
    path, config = _synthetic(tmp_path)
    second = json.loads(json.dumps(config["replicas"][0]))
    second["id"] = "r2"
    second["trajectories"][0]["path"] = "rep2.nc"
    config["replicas"].append(second)
    config["nac"]["criteria"][1]["value"] = 179
    config["observables"] += [
        {"id": "torsion", "kind": "dihedral", "atoms": ["@2", "@1", "@4", "@3"]},
        {"id": "mass_centre", "kind": "distance", "center": "mass", "atoms": ["@1", "@6-7"]},
        {"id": "geometric_centre", "kind": "distance", "center": "geometry", "atoms": ["@1", "@6-7"]},
        {"id": "closest", "kind": "min_distance", "pairs": [["@2", "@5"], ["@7", "@6"]]}]
    config["hbonds"] = [{"id": "water", "donor_mask": "@7", "acceptor_mask": "@6", "distance": 1.5, "angle": 0}]
    config["water_sites"] = [{"id": "ligand", "site_mask": "@6", "water_mask": ":WAT",
                              "first_shell": 1.5, "second_shell": 2.5}]
    config["radius_of_gyration"] = [{"id": "protein", "mask": "@1-4"}]
    config["sasa"] = [{"id": "ligand", "mask": "@5-6", "solute_mask": "@1-6"}]
    config["contacts"] = [{"id": "ligand_water", "mask_a": "@5-6", "mask_b": "@7", "cutoff": 2.5}]
    config["correlation"] = {"mask": "@5-6"}
    for replica in config["replicas"]:
        name = tmp_path / f"{replica['id']}.out"
        name.write_text(MDOUT)
        replica["energy_outputs"] = [name.name]
    config["energy_block_size_records"] = 1
    path.write_text(yaml.safe_dump(config))
    return path, config


def test_real_extended_observables_measures_and_replica_statistics(tmp_path):
    pytest.importorskip("matplotlib")
    path, config = _extended(tmp_path)
    out = tmp_path / "analysis"
    result = run_analysis(path, out)
    first, second = result["replicas"]
    frames = json.loads((out / "frames.json").read_text())[:4]

    def values(name):
        return [frame["observables"][name] for frame in frames]

    # dihedral of four fixed atoms: 90 degrees in every frame
    np.testing.assert_allclose(np.abs(values("torsion")), 90, atol=1e-4)
    assert first["observables"]["torsion"]["circular"] is True
    assert first["observables"]["torsion"]["mean_resultant_length"] == pytest.approx(1)
    # atom 6 (carbon, 12.01) moves from x = 6 to 9 and atom 7 (oxygen, 16.0) stays at x = 8; atom 1 is at x = 1
    offsets = np.arange(4)
    np.testing.assert_allclose(values("mass_centre"), (12.01 * (6 + offsets) + 16.0 * 8) / 28.01 - 1, atol=1e-4)
    np.testing.assert_allclose(values("geometric_centre"), (14 + offsets) / 2 - 1, atol=1e-4)
    np.testing.assert_allclose(values("closest"), [2, 1, 0, 1], atol=1e-4)
    assert [pair["frames"] for pair in first["observables"]["closest"]["closest_pair_frames"]] == [1, 3]

    def measure(name):
        return [frame["measures"][name] for frame in frames]

    # the water oxygen is 2, 1, 0 and 1 A from atom 6
    assert measure("water_sites.ligand.first_shell") == [0, 1, 1, 1]
    assert measure("water_sites.ligand.second_shell") == [1, 0, 0, 0]
    np.testing.assert_allclose(measure("radius_of_gyration.protein"), 1.5, atol=1e-4)
    assert measure("contacts.ligand_water.native") == [1, 1, 1, 1]
    assert measure("contacts.ligand_water.total") == [1, 2, 2, 2]
    assert all(np.isfinite(measure("sasa.ligand")))
    assert first["sasa"]["default_parameters_used_for_atom_types"] == ["T6"]
    pairs = first["hbonds"]["water"]["pairs"]
    assert [(pair["donor"], pair["frames"], pair["fraction"]) for pair in pairs] == [("WAT_6@O", 3, 0.75)] * 2
    assert second["hbonds"]["water"]["pairs"] == []  # farther than the cutoff in every frame
    assert first["correlation"]["shape"] == [2, 2] and first["correlation"]["min_off_diagonal"] == pytest.approx(1)
    assert first["rmsf_by_residue"] == [{"residue": 5, "resname": "LIG", "rmsf_A": pytest.approx(np.sqrt(1.25), abs=1e-4)}]
    assert result["pca"]["explained_fraction"] == [1.0]
    # energy records at 10 and 20 ps lie inside the analyzed 0-30 ps window
    thermo = first["thermo"]
    assert thermo["records"] == 2 and thermo["quantities"]["temperature_K"]["mean"] == 300.5
    assert (out / thermo["file"]).read_text().splitlines()[0].startswith("time_ps,temperature_K")
    assert set(first["correlated_error"]) >= {"protein_rmsd_A", "observables.torsion", "nac",
                                             "measures.radius_of_gyration.protein", "thermo.temperature_K"}
    assert first["correlated_error"]["substrate_rmsd_A"]["status"] == "estimated"

    across = result["across_replicas"]
    assert across["replicas"] == ["r1", "r2"]
    substrate = across["quantities"]["substrate_rmsd_A"]
    assert substrate["values"] == {"r1": pytest.approx(1.5, abs=1e-4), "r2": pytest.approx(5.5, abs=1e-4)}
    assert (substrate["n"], substrate["mean"]) == (2, pytest.approx(3.5, abs=1e-4))
    assert substrate["std_dev"] == pytest.approx(np.sqrt(8), abs=1e-4)
    assert substrate["std_error"] == pytest.approx(2, abs=1e-4)
    assert across["quantities"]["observables.torsion"]["circular"] is True
    assert across["quantities"]["nac.fraction"]["values"] == {"r1": 0.5, "r2": 0.0}
    assert across["quantities"]["thermo.density_g_cm3"]["mean"] == pytest.approx(1.0095)
    bond = across["hbonds"]["water"][0]
    assert bond["values"] == {"r1": 0.75, "r2": 0.0} and bond["mean"] == 0.375
    assert {"r1.out"} <= {Path(item["path"]).name for item in thermo["sources"]}
    assert {"replica_001/thermo.csv", "replica_002/correlation.dat"} <= set(result["artifact_sha256"])
    header = (out / "frames.csv").read_text().splitlines()[0]
    assert "water_sites.ligand.first_shell" in header and "radius_of_gyration.protein" in header

    report = write_report(out, tmp_path / "report.html")
    html, markdown = Path(report["html"]).read_text(), Path(report["markdown"]).read_text()
    for title in ["Averages across replicas", "Hydrogen bonds: water", "Optional measurements",
                  "Within-replica standard errors", "Residue fluctuations after fitting",
                  "Thermodynamic records of the analyzed window", "Correlated motion of the selected atoms",
                  "Water near the site: ligand", "Contacts: ligand_water"]:
        assert title in html and title in markdown
    assert "| substrate_rmsd_A | Å | 2 | 3.5 |" in markdown
    for name in ["thermo.png", "correlation.png", "measure_0.png", "observable_2.png"]:
        assert Path(report["assets"], name).is_file()


def test_report_of_an_analysis_without_the_optional_results(real_analysis):
    pytest.importorskip("matplotlib")
    tmp_path, _, _, out, result = real_analysis
    for key in ("across_replicas", "measures"):
        result.pop(key)
    result["pca"].pop("explained_fraction")
    for replica in result["replicas"]:
        for key in ("rmsf_by_residue", "correlated_error"):
            replica.pop(key)
    (out / "result.json").write_text(json.dumps(result))
    report = write_report(out, tmp_path / "earlier.html")
    assert "Atomic fluctuations after fitting" in Path(report["markdown"]).read_text()
    assert "Averages across replicas" not in Path(report["html"]).read_text()


@pytest.mark.parametrize("change,message", [
    ("center", "mass or geometry"), ("overlap", "atom groups overlap"), ("one_pair", "at least two"),
    ("dihedral_atoms", "four dihedral"), ("hbond_key", "unknown"), ("hbond_angle", "below 180"),
    ("shells", "exceed first_shell"), ("contacts", "two masks overlap"), ("sasa", "inside solute_mask"),
    ("correlation", "at least two atoms"), ("energy_block", "energy_block_size_records"),
    ("energy_window", "analyzed time window"), ("still_atom", "does not move")])
def test_real_invalid_optional_sections_fail_explicitly(tmp_path, change, message):
    path, config = _extended(tmp_path)
    if change == "center":
        config["observables"][3]["center"] = "centroid"
    elif change == "overlap":
        config["observables"][3]["atoms"] = ["@6", "@6-7"]
    elif change == "one_pair":
        config["observables"][5]["pairs"] = [["@2", "@5"]]
    elif change == "dihedral_atoms":
        config["observables"][2]["atoms"] = ["@2", "@1", "@4"]
    elif change == "hbond_key":
        config["hbonds"][0]["cutoff"] = 3.0
    elif change == "hbond_angle":
        config["hbonds"][0]["angle"] = 180
    elif change == "shells":
        config["water_sites"][0]["second_shell"] = 1.5
    elif change == "contacts":
        config["contacts"][0]["mask_b"] = "@6-7"
    elif change == "sasa":
        config["sasa"][0]["solute_mask"] = "@1-5"
    elif change == "correlation":
        config["correlation"]["mask"] = "@5"
    elif change == "energy_block":
        config.pop("energy_block_size_records")
    elif change == "energy_window":
        (tmp_path / "r1.out").write_text(MDOUT.replace("10.000", "110.000").replace("20.000", "120.000"))
    else:
        config["correlation"]["mask"] = "@1-6"
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(AnalysisError, match=message):
        run_analysis(path, tmp_path / "bad")
    assert json.loads((tmp_path / "bad" / "status.json").read_text())["status"] == "failed"


def _two_replicas(tmp_path, first, second):
    """The synthetic system as replicas r1 and r2, the ligand shifted along x by the given offsets (A)."""
    from parmed.amber import NetCDFTraj
    path, config = _synthetic(tmp_path)
    reference = NetCDFTraj.open_old(str(tmp_path / "reference.nc"))
    native = np.array(reference.coordinates[0])
    reference.close()
    config["replicas"].append({**json.loads(json.dumps(config["replicas"][0])), "id": "r2"})
    for replica, offsets in zip(config["replicas"], (first, second)):
        name = f"shifted_{replica['id']}.nc"
        traj = NetCDFTraj.open_new(str(tmp_path / name), 9, box=True)
        for frame, offset in enumerate(offsets):
            xyz = native.copy()
            xyz[4:6, 0] += offset
            traj.add_coordinates(xyz)
            traj.add_box([40, 40, 40, 90, 90, 90])
            traj.add_time(frame * 10)
        traj.close()
        replica["trajectories"][0].update({"path": name, "end": len(offsets)})
    return path, config


def _clustered(tmp_path):
    """Two replicas whose ligand stays near its reference position or about 3 A away from it."""
    path, config = _two_replicas(tmp_path, [0, 0.1, 0.2, 3.0], [0.3, 0.4, 3.1, 3.3])
    # atom 2 is 2 A from the ligand at its reference position: only the frame shifted by 3.3 A fails
    config["nac"]["criteria"] = [{"observable": "distance", "op": "<=", "value": 5.15}]
    config["clustering"] = [
        {"id": "pose", "mask": "@5-6", "method": "hierarchical", "linkage": "average", "clusters": 2},
        {"id": "nac_pose", "mask": "@5-6", "method": "hierarchical", "linkage": "complete", "epsilon": 1.0,
         "frames": "nac"},
        {"id": "means", "mask": "@5-6", "method": "kmeans", "clusters": 2},
        {"id": "density", "mask": "@5-6", "method": "dbscan", "epsilon": 0.15, "min_points": 2},
        {"id": "refitted", "mask": "@1-6", "method": "hierarchical", "linkage": "average", "clusters": 2,
         "fit": True, "sieve": 2}]
    path.write_text(yaml.safe_dump(config))
    return path, config


def test_real_rmsd_clustering_representatives_sampling_and_report(tmp_path):
    pytest.importorskip("matplotlib")
    path, _ = _clustered(tmp_path)
    out = tmp_path / "analysis"
    result = run_analysis(path, out)
    frames = json.loads((out / "frames.json").read_text())

    def labels(name):
        return [frame["clusters"][name] for frame in frames]

    pose = result["clustering"]["pose"]
    assert labels("pose") == labels("means") == [0, 0, 0, 1, 0, 0, 1, 1]
    assert [(c["cluster"], c["frames"], c["fraction"], c["by_replica"]) for c in pose["clusters"]] == [
        (0, 5, 0.625, {"r1": 3, "r2": 2}), (1, 3, 0.375, {"r1": 1, "r2": 2})]
    # the frames with the smallest summed distance to the others are those shifted by 0.2 and 3.1 A
    assert [(c["representative"]["replica"], c["representative"]["frame"], c["representative"]["time_ps"])
            for c in pose["clusters"]] == [("r1", 3, 20.0), ("r2", 3, 20.0)]
    # mean pairwise distance: shifts of 0 to 0.4 A in steps of 0.1 A, and of 3.0, 3.1 and 3.3 A
    assert [c["average_distance_A"] for c in pose["clusters"]] == pytest.approx([0.2, 0.2], abs=1e-3)
    assert pose["atoms"] == 2 and pose["frames_clustered"] == pose["frames_analyzed"] == 8
    assert "nofit" in pose["cpptraj_command"] and "bestrep cumulative" in pose["cpptraj_command"]
    assert pose["quality"]["dbi"] == pytest.approx(0.0788, abs=1e-3)
    assert all(c["silhouette"] > 0.8 for c in pose["clusters"])

    nac_pose = result["clustering"]["nac_pose"]
    assert labels("nac_pose") == [0, 0, 0, 1, 0, 0, 1, None]
    assert (nac_pose["frames_clustered"], nac_pose["frames_analyzed"]) == (7, 8)
    density = result["clustering"]["density"]
    assert labels("density") == [0, 0, 0, -1, 0, 0, -1, -1]
    assert density["noise_frames"] == 3 and [c["frames"] for c in density["clusters"]] == [5]
    assert density["quality"] == {"dbi": None, "psf": None, "ssr_sst": None}
    refitted = result["clustering"]["refitted"]
    assert refitted["atoms"] == 6 and sum(c["frames"] for c in refitted["clusters"]) == 8
    assert "sieve 2 closestcentroid bestrep centroid" in refitted["cpptraj_command"]
    assert "nofit" not in refitted["cpptraj_command"]
    header = (out / "frames.csv").read_text().splitlines()[0]
    assert "cluster_pose,cluster_nac_pose,cluster_means,cluster_density,cluster_refitted" in header
    assert {"clustering_001/cnum.dat", "clustering_005/summary.dat"} <= set(result["artifact_sha256"])

    manifest = sample_snapshots(out, tmp_path / "poses", method="rmsd", count=2, seed=1, clustering="pose",
                                nac_only=True)
    assert [(s["replica"], s["frame"]) for s in manifest["snapshots"]] == [("r1", 3), ("r2", 3)]
    assert manifest["snapshots"][1]["selection_reason"] == (
        "NAC-filtered representative frame of RMSD cluster 1 (3 frames) of clustering pose")
    assert manifest["rmsd_clustering"]["settings"] == {
        "mask": "@5-6", "method": "hierarchical", "linkage": "average", "clusters": 2, "fit": False, "frames": "all"}
    assert manifest["rmsd_clustering"]["id"] == "pose" and "clusters" not in manifest["rmsd_clustering"]
    for arguments, message in [({"method": "rmsd"}, "requires the ID"),
                               ({"method": "uniform", "clustering": "pose"}, "requires the ID"),
                               ({"method": "rmsd", "clustering": "absent"}, "No clustering entry"),
                               ({"method": "rmsd", "clustering": "pose", "count": 3}, "has 2 clusters"),
                               ({"method": "rmsd", "clustering": "pose", "replicas": ["r1"]}, "omit replicas")]:
        with pytest.raises(AnalysisError, match=message):
            sample_snapshots(out, tmp_path / "rejected", **{"count": 2, "seed": 1, **arguments})

    report = write_report(out, tmp_path / "report.html", sampling_dir=tmp_path / "poses")
    html, markdown = Path(report["html"]).read_text(), Path(report["markdown"]).read_text()
    for title in ["RMSD clusters: pose", "RMSD clusters over time: density", "RMSD clustering"]:
        assert title in html and title in markdown
    assert "| 0 | 5 | 0.625 | 3 | 2 | 0.2 |" in markdown
    assert "| pose | @5-6 | 2 | method: hierarchical; linkage: average; clusters: 2; fit: false; frames: all |" in markdown
    assert "7 of 8 analyzed frames (the NAC frames)" in markdown and "3 frames belong to no cluster" in markdown
    assert Path(report["assets"], "clustering_4.png").is_file()


def test_real_rmsd_sampling_requires_nac_representatives(tmp_path):
    path, config = _clustered(tmp_path)
    config["nac"]["criteria"][0]["value"] = 3
    config["clustering"] = config["clustering"][:1]
    path.write_text(yaml.safe_dump(config))
    run_analysis(path, tmp_path / "analysis")
    with pytest.raises(AnalysisError, match="not a NAC frame"):
        sample_snapshots(tmp_path / "analysis", tmp_path / "poses", method="rmsd", count=2, seed=1,
                         clustering="pose", nac_only=True)


@pytest.mark.parametrize("change,message", [
    ({"method": "gromos"}, "hierarchical, kmeans or dbscan"),
    ({"linkage": None}, "hierarchical takes"),
    ({"clusters": None}, "clusters, epsilon or both"),
    ({"linkage": "ward"}, "average, complete or single"),
    ({"method": "kmeans", "linkage": None, "epsilon": 1.0}, "kmeans takes"),
    ({"method": "kmeans", "linkage": None, "clusters": 1}, "integer >= 2"),
    ({"method": "dbscan", "linkage": None, "clusters": None, "epsilon": 0.0, "min_points": 2}, "must be positive"),
    ({"sieve": 1}, "2 or more"), ({"fit": True}, "at least three atoms"), ({"fit": "yes"}, "true or false"),
    ({"frames": "production"}, "all or nac"), ({"seed": 3}, "unknown"), ({"mask": "@99"}, "@99"),
    ({"frames": "nac", "no_nac": True}, "requires a nac definition"),
    ({"frames": "nac", "nac_value": 2.05}, "1 frames selected")])
def test_real_invalid_clustering_fails_explicitly(tmp_path, change, message):
    path, config = _clustered(tmp_path)
    entry = config["clustering"][0]
    if change.pop("no_nac", False):
        config.pop("nac")
    if "nac_value" in change:
        config["nac"]["criteria"][0]["value"] = change.pop("nac_value")
    for key, value in change.items():
        if value is None:
            entry.pop(key)
        else:
            entry[key] = value
    config["clustering"] = [entry]
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(AnalysisError, match=message):
        run_analysis(path, tmp_path / "analysis")


def _population(tmp_path):
    """Two replicas of eight frames; the observable ``distance`` is 2 A plus the ligand shift."""
    path, config = _two_replicas(tmp_path, [0, 0, 1, 2, 0, 0, 0, 2], [2, 1, 0, 2, 2, 2, 1, 2])
    config["observables"].append({"id": "second", "kind": "distance", "atoms": ["@4", "@6"]})
    config["nac"]["criteria"] = [{"observable": "distance", "op": "<=", "value": 2.5}]
    config["nac_variants"] = [
        {"id": "wide", "source": "synthetic control",
         "criteria": [{"observable": "distance", "op": "<=", "value": 3.5}]},
        {"id": "never", "source": "synthetic control",
         "any_of": [{"id": "close", "criteria": [{"observable": "distance", "op": "<=", "value": 1}]}]}]
    config["nac_statistics"] = {"block_frames": 4, "resamples": 20000, "seed": 7, "confidence": 0.9}
    config["temperature_K"] = 300
    config["distributions"] = [{"id": "approach", "x": "distance", "y": "second", "bins": [3, 2],
                                "x_range": [1.5, 4.5]}]
    path.write_text(yaml.safe_dump(config))
    return path, config


def test_nac_visits_and_block_bootstrap():
    hits = np.array([1, 1, 0, 0, 1, 1, 1, 0], dtype=bool)
    summary, runs = visits(hits, np.arange(8) * 10.0)
    assert summary == {"status": "estimated", "frame_step_ps": 10.0, "visits": 2, "entries": 1, "exits": 2,
                       "censored_visits": 1, "mean_dwell_ps": 25.0, "median_dwell_ps": 25.0, "max_dwell_ps": 30.0}
    assert runs == [{"start_time_ps": 0.0, "end_time_ps": 10.0, "frames": 2, "dwell_ps": 20.0, "censored": True},
                    {"start_time_ps": 40.0, "end_time_ps": 60.0, "frames": 3, "dwell_ps": 30.0, "censored": False}]
    empty, runs = visits(np.zeros(8, dtype=bool), np.arange(8) * 10.0)
    assert (empty["visits"], empty["entries"], empty["mean_dwell_ps"], runs) == (0, 0, None, [])
    assert visits(hits, np.array([0, 10, 20, 30, 40, 50, 60, 80.0]))[0]["status"] == "not_estimated"
    # every block holds the same fraction, so every resample gives that fraction
    constant = block_bootstrap([np.tile([1.0, 0.0], 6)], 4, 200, 1, 0.95)
    assert constant == {"blocks": 3, "interval": [0.5, 0.5]}
    # blocks of 4, 4 and 2 frames with 4, 0 and 2 hits: a resample of three blocks is weighted by their frames
    weighted = block_bootstrap([np.array([1.0] * 4 + [0.0] * 4 + [1.0] * 2)], 4, 5000, 3, 0.99)
    assert weighted["blocks"] == 3 and weighted["interval"] == [0.0, 1.0]
    assert block_bootstrap([np.ones(8)], 4, 100, 5, 0.9) == block_bootstrap([np.ones(8)], 4, 100, 5, 0.9)
    with pytest.raises(AnalysisError, match="at least two blocks"):
        block_bootstrap([np.ones(4)], 4, 100, 1, 0.9)


def test_spread_representatives_cover_the_ranks():
    values = np.column_stack([np.arange(5.0), 10 * np.arange(5.0)])
    # rank fractions 0.1 to 0.9 in both columns: the median frame, then the two ends
    assert spread_representatives(values, 3) == [2, 0, 4]
    # a tie shares the mean rank: 0.25, 0.25 and 0.8333; the nearest to 0.5 comes first
    assert spread_representatives(np.array([[1.0], [1.0], [7.0]]), 2) == [0, 2]
    with pytest.raises(AnalysisError, match="only 5 eligible"):
        spread_representatives(values, 6)


def test_real_nac_variants_population_distribution_and_sampling(tmp_path):
    pytest.importorskip("matplotlib")
    path, _ = _population(tmp_path)
    out = tmp_path / "analysis"
    result = run_analysis(path, out)
    first, second = result["replicas"]
    frames = json.loads((out / "frames.json").read_text())
    assert (first["nac"]["count"], second["nac"]["count"]) == (5, 1)
    assert {name: item["count"] for name, item in first["nac_variants"].items()} == {"wide": 6, "never": 0}
    assert second["nac_variants"]["wide"]["fraction"] == 0.375
    assert frames[2]["nac"] is False and frames[2]["nac_variants"] == {"wide": True, "never": False}
    assert "nac_variant_wide,nac_variant_never" in (out / "frames.csv").read_text().splitlines()[0]
    assert result["across_replicas"]["quantities"]["nac_variants.wide"]["mean"] == 0.5625
    assert "nac_variants.wide" in first["correlated_error"]

    rt = GAS_CONSTANT * 300
    population = result["nac_statistics"]["definitions"]
    nac, wide, never = population["nac"], population["wide"], population["never"]
    assert (nac["count"], nac["frames"], nac["fraction"], nac["blocks"]) == (6, 16, 0.375, 4)
    assert nac["free_energy_kcal_mol"] == pytest.approx(-rt * np.log(0.375))
    # the blocks hold the fractions 0.5, 0.75, 0.25 and 0; all 256 resamples of four are equally likely
    exact = [np.mean(draw) for draw in itertools.product([0.5, 0.75, 0.25, 0.0], repeat=4)]
    low, high = nac["interval"]
    assert low == pytest.approx(np.quantile(exact, 0.05), abs=0.063)
    assert high == pytest.approx(np.quantile(exact, 0.95), abs=0.063)
    assert 0 < low < 0.375 < high
    assert nac["free_energy_interval_kcal_mol"] == pytest.approx([-rt * np.log(high), -rt * np.log(low)])
    assert (wide["count"], wide["fraction"]) == (9, 0.5625)
    assert (never["count"], never["interval"], never["free_energy_kcal_mol"]) == (0, [0.0, 0.0], None)
    assert never["free_energy_interval_kcal_mol"] is None
    assert never["free_energy_limit_kcal_mol"] == pytest.approx(rt * np.log(16))
    assert never["statistical_inefficiency_frames"] == {"r1": None, "r2": None}
    assert nac["statistical_inefficiency_frames"]["r1"] >= 1
    assert nac["visits"]["r1"] == {"status": "estimated", "frame_step_ps": 10.0, "visits": 2, "entries": 1,
                                   "exits": 2, "censored_visits": 1, "mean_dwell_ps": 25.0,
                                   "median_dwell_ps": 25.0, "max_dwell_ps": 30.0}
    assert [nac["visits"]["r2"][key] for key in ("visits", "entries", "exits", "max_dwell_ps")] == [1, 1, 1, 10.0]
    assert [wide["visits"]["r2"][key] for key in ("visits", "entries", "mean_dwell_ps", "max_dwell_ps")] == [
        2, 2, 15.0, 20.0]
    rows = (out / "nac_visits.csv").read_text().splitlines()
    assert len(rows) == 8 and rows[1] == "nac,r1,0.0,10.0,2,20.0,True"
    assert any("resamples time blocks" in limit for limit in result["limits"])

    approach = result["distributions"]["approach"]
    assert (approach["frames"], approach["frames_outside"], approach["occupied_bins"]) == (16, 0, 3)
    assert approach["most_populated_bin"]["x"] == [3.5, 4.5] and approach["most_populated_bin"]["frames"] == 7
    assert approach["y_range"] == pytest.approx([np.sqrt(29), np.sqrt(53)], abs=1e-4)
    table = np.loadtxt(out / approach["file"], delimiter=",", skiprows=1, usecols=(4, 5))
    assert table[:, 0].tolist() == [6, 0, 3, 0, 0, 7] and table[0, 1] == 0.375
    cells = [row.split(",")[6] for row in (out / approach["file"]).read_text().splitlines()[1:]]
    assert cells[1] == "" and float(cells[5]) == 0.0
    assert float(cells[0]) == pytest.approx(-rt * np.log(6 / 7))
    assert {"nac_visits.csv", approach["file"]} <= set(result["artifact_sha256"])

    def picked(name, **arguments):
        manifest = sample_snapshots(out, tmp_path / name, **{"count": 2, "seed": 1, **arguments})
        return [(snapshot["replica"], snapshot["frame"]) for snapshot in manifest["snapshots"]], manifest

    each, manifest = picked("each", method="uniform", per_replica=True)
    assert each == [("r1", 1), ("r1", 8), ("r2", 1), ("r2", 8)] and manifest["per_replica"] is True
    # ranks: 2 A (six frames) 0.1875, 3 A (three) 0.46875, 4 A (seven) 0.78125
    spread, manifest = picked("spread", method="spread", count=3, observables=["distance"])
    assert spread == [("r1", 3), ("r1", 4), ("r1", 1)] and manifest["observables"] == ["distance"]
    assert manifest["snapshots"][0]["selection_reason"] == "frame nearest the median of distance in rank space"
    assert "farthest in the rank space of distance" in manifest["snapshots"][2]["selection_reason"]
    assert picked("nac_each", method="spread", count=1, observables=["distance", "second"], per_replica=True,
                  nac_only=True)[0] == [("r1", 1), ("r2", 3)]
    for arguments, message in [({"method": "uniform", "per_replica": True, "nac_only": True}, "in replica r2"),
                               ({"method": "spread"}, "requires observable IDs"),
                               ({"method": "uniform", "observables": ["distance"]}, "requires observable IDs"),
                               ({"method": "spread", "observables": ["absent"]}, "unique observable IDs"),
                               ({"method": "uniform", "closest_waters": 1}, "given together")]:
        with pytest.raises(AnalysisError, match=message):
            picked("rejected", **arguments)

    report = write_report(out, tmp_path / "report.html")
    html, markdown = Path(report["html"]).read_text(), Path(report["markdown"]).read_text()
    for title in ["NAC population", "NAC visits", "NAC variants", "Joint distribution: approach"]:
        assert title in html and title in markdown
    assert "| nac | 6 / 16 | 0.375 |" in markdown and "| never | 0 / 16 | 0 | 0 to 0 | &gt; 1.65 | — |" in markdown
    assert "| nac | r1 | 2 | 1 | 2 | 25 | 25 | 30 | 1 |" in markdown
    assert "| never | close: (distance &lt;= 1) | synthetic control |" in markdown
    assert "| nac_variants.wide | fraction of frames | 2 | 0.5625 |" in markdown
    assert Path(report["assets"], "distribution_0.png").is_file()


@pytest.mark.parametrize("change,message", [
    ("no_nac", "define nac"), ("variant_named_nac", "other than nac"), ("variant_key", "takes id, source"),
    ("variant_source", "nac.source"), ("variant_observable", "Unknown NAC observable"),
    ("variant_channel", "share the frames.csv column"),
    ("statistics_key", "takes exactly"), ("restrained", "occurrence: true"),
    ("confidence", "between 0 and 1"), ("no_temperature", "set temperature_K"),
    ("temperature", "must be positive"), ("same_axes", "two different observable IDs"),
    ("one_bin_count", "number of bins"), ("single_bin", "integer >= 2"), ("range", "lower < upper"),
    ("constant", "is constant"), ("outside", "no frame lies inside")])
def test_real_invalid_population_sections_fail_explicitly(tmp_path, change, message):
    path, config = _population(tmp_path)
    variant, distribution = config["nac_variants"][0], config["distributions"][0]
    if change == "no_nac":
        config.pop("nac")
        config.pop("nac_statistics")
    elif change == "variant_named_nac":
        variant["id"] = "nac"
    elif change == "variant_key":
        variant["occurrence"] = True
    elif change == "variant_source":
        variant.pop("source")
    elif change == "variant_observable":
        variant["criteria"][0]["observable"] = "absent"
    elif change == "variant_channel":
        config["nac"]["any_of"] = [{"id": "variant_wide", "criteria": config["nac"].pop("criteria")}]
    elif change == "statistics_key":
        config["nac_statistics"].pop("seed")
    elif change == "restrained":
        config["nac"]["occurrence"] = False
    elif change == "confidence":
        config["nac_statistics"]["confidence"] = 1
    elif change == "no_temperature":
        config.pop("temperature_K")
    elif change == "temperature":
        config["temperature_K"] = 0
    elif change == "same_axes":
        distribution["y"] = "distance"
    elif change == "one_bin_count":
        distribution["bins"] = [3]
    elif change == "single_bin":
        distribution["bins"] = [1, 2]
    elif change == "range":
        distribution["x_range"] = [4.5, 1.5]
    elif change == "constant":
        distribution["y"] = "angle"
    elif change == "outside":
        distribution["x_range"] = [10, 11]
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(AnalysisError, match=message):
        run_analysis(path, tmp_path / "analysis")


def _solvated(tmp_path):
    """Four protein atoms, a two-atom ligand, and four waters with one ion between the second and third.

    Frames 1 to 4 place the water oxygens at the listed positions; the ligand atoms are at x = 5 and 6.
    """
    import parmed as pmd
    from parmed.amber import AmberParm, NetCDFTraj
    from parmed.topologyobjects import AtomType, Bond, BondType
    executable = os.environ.get("MDFLOW_TEST_CPPTRAJ") or shutil.which("cpptraj")
    if not executable:
        pytest.skip("Real cpptraj check: set MDFLOW_TEST_CPPTRAJ to an AmberTools executable")
    water = ["O", "H1", "H2"]
    names = ["CA"] * 4 + ["C1", "C2"] + water * 2 + ["Na+"] + water * 2
    residues = [("ALA", i + 1) for i in range(4)] + [("LIG", 5)] * 2 + [("WAT", 6)] * 3 + [("WAT", 7)] * 3 + [
        ("Na+", 8)] + [("WAT", 9)] * 3 + [("WAT", 10)] * 3
    structure = pmd.Structure()
    for name, (resname, number) in zip(names, residues):
        atomic_number = {"H": 1, "C": 6, "O": 8, "N": 11}[name[0]]
        mass = {1: 1.008, 6: 12.01, 8: 16.0, 11: 22.99}[atomic_number]
        atom_type = AtomType(f"T{atomic_number}", atomic_number, mass, atomic_number)
        atom_type.set_lj_params(0.1, 1.5)
        atom = pmd.Atom(name=name, type=atom_type.name, mass=mass, atomic_number=atomic_number)
        atom.atom_type = atom_type
        structure.add_atom(atom, resname, number)
    bond_type = BondType(100.0, 1.0)
    structure.bond_types.append(bond_type)
    oxygens = [6, 9, 13, 16]
    for a, b in [(0, 1), (1, 2), (2, 3), (4, 5)] + [(o, o + 1) for o in oxygens] + [(o, o + 2) for o in oxygens]:
        structure.bonds.append(Bond(structure.atoms[a], structure.atoms[b], type=bond_type))
    structure.box = [40, 40, 40, 90, 90, 90]

    def coordinates(positions):
        xyz = np.zeros((19, 3))
        xyz[:6] = [[1, 1, 1], [3, 1, 1], [1, 3, 1], [1, 1, 3], [5, 1, 1], [6, 1, 1]]
        xyz[12] = [20, 20, 20]
        for oxygen, position in zip(oxygens, positions):
            xyz[oxygen:oxygen + 3] = np.array(position) + [[0, 0, 0], [0, 1, 0], [0, 0, 1]]
        return xyz

    line = [[8, 1, 1], [10, 1, 1], [12, 1, 1], [14, 1, 1]]
    structure.coordinates = coordinates(line)
    AmberParm.from_structure(structure).save(str(tmp_path / "complex.parm7"))
    for name, frames in [("reference.nc", [line]),
                         ("waters.nc", [line, line[::-1],
                                        [[-33, 1, 1]] + line[1:],       # the periodic image of x = 7
                                        [[-18, 20, 20]] + line[1:]])]:  # 2 A from the ion across the box face
        traj = NetCDFTraj.open_new(str(tmp_path / name), 19, box=True)
        for index, positions in enumerate(frames):
            traj.add_coordinates(coordinates(positions))
            traj.add_box([40, 40, 40, 90, 90, 90])
            traj.add_time(index * 10)
        traj.close()
    config = {"version": 1, "case": "closest waters", "topology": "complex.parm7", "cpptraj": executable,
              "reference": {"path": "reference.nc", "frame": 1}, "imaging": {"anchor_mask": "@1-4"},
              "masks": {"fit": "@1-4", "protein_rmsd": "@1-4", "substrate_rmsd": "@5-6", "rmsf": "@5",
                        "pca": "@5-7", "snapshot": "@1-6"},
              "replicas": [{"id": "r1", "stage": "pr", "unrestrained": True,
                            "trajectories": [{"path": "waters.nc", "start": 1, "end": 4, "stride": 1,
                                              "time_origin_ps": 0, "frame_interval_ps": 10}]}],
              "observables": [], "block_size_frames": 2, "pca": {"components": 1}}
    path = tmp_path / "analysis.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_real_closest_waters_give_every_snapshot_the_same_atoms(tmp_path):
    out = tmp_path / "analysis"
    run_analysis(_solvated(tmp_path), out)
    # a snapshot mask without water and ions drops their atom types; the written topology must read back
    plain = sample_snapshots(out, tmp_path / "plain", method="uniform", count=1, seed=1)
    assert plain["snapshots"][0]["atoms"] == 6 and plain["closest_waters"] is None
    assert load_topology(tmp_path / "plain" / "selected.parm7").ptr("ntypes") == 1
    site = {"method": "uniform", "count": 4, "seed": 1, "closest_waters": 2, "closest_to": "@5-6",
            "water_mask": ":WAT"}
    manifest = sample_snapshots(out, tmp_path / "waters", **site)
    kept = [[(water["topology_residue"], water["distance_A"]) for water in snapshot["closest_waters"]]
            for snapshot in manifest["snapshots"]]
    # distances from the ligand atom at x = 6; frame 3 holds the first water at x = 7 after imaging
    assert kept == [[(6, 2.0), (7, 4.0)], [(10, 2.0), (9, 4.0)], [(6, 1.0), (7, 4.0)], [(7, 4.0), (9, 6.0)]]
    assert [snapshot["atoms"] for snapshot in manifest["snapshots"]] == [12] * 4
    assert manifest["closest_waters"]["count"] == 2 and manifest["selection_mask"] == "@1-6"
    mapping = json.loads((tmp_path / "waters" / "atom_mapping.json").read_text())
    assert [atom["topology_atom"] for atom in mapping["snapshot_002"]] == [*range(1, 7), *range(14, 20)]
    assert [atom["topology_residue"] for atom in mapping["snapshot_004"][6:]] == [7, 7, 7, 9, 9, 9]
    # imaging moves the centre of the anchor atoms, (1.5, 1.5, 1.5), to the origin
    for index, oxygens in enumerate([[8, 10], [10, 8], [7, 10], [10, 12]], 1):
        xyz = _reference_coords(tmp_path / "waters" / f"snapshot_{index:03d}" / "structure.rst7", 1, 12)
        np.testing.assert_allclose(xyz[[6, 9], 0] + 1.5, oxygens, atol=1e-4)
        np.testing.assert_allclose(xyz[4:6, 0] + 1.5, [5, 6], atol=1e-4)
    from parmed.amber import AmberParm
    full, part = AmberParm(str(tmp_path / "complex.parm7")), AmberParm(str(tmp_path / "waters" / "selected.parm7"))
    assert [atom.name for atom in part.atoms] == ["CA", "CA", "CA", "CA", "C1", "C2", "O", "H1", "H2", "O", "H1", "H2"]
    # the selection drops the ion, the atom type with the highest index: the Lennard-Jones tables shrink with it
    assert (full.ptr("ntypes"), part.ptr("ntypes"), len(part.parm_data["LENNARD_JONES_ACOEF"])) == (4, 3, 6)

    def coefficient(topology, first, second):
        types = topology.ptr("ntypes")
        pair = topology.parm_data["NONBONDED_PARM_INDEX"][types * (first.nb_idx - 1) + second.nb_idx - 1]
        return topology.parm_data["LENNARD_JONES_ACOEF"][pair - 1]

    for first, second in [(0, 4), (4, 6), (6, 7), (7, 11), (6, 9)]:
        assert coefficient(part, part.atoms[first], part.atoms[second]) == coefficient(
            full, full.atoms[first], full.atoms[second])
    # a water already in the snapshot mask is kept and is no candidate
    manifest = sample_snapshots(out, tmp_path / "with_first", mask=":1-6", **{**site, "count": 1})
    assert [water["topology_residue"] for water in manifest["snapshots"][0]["closest_waters"]] == [7, 9]
    assert manifest["snapshots"][0]["atoms"] == 15
    for arguments, message in [({"water_mask": ":WAT@O"}, "whole water residues"),
                               ({"closest_waters": 5}, "offers 4"),
                               ({"closest_to": "@13"}, "across the periodic boundary")]:
        with pytest.raises(AnalysisError, match=message):
            sample_snapshots(out, tmp_path / f"rejected_{len(message)}", **{**site, **arguments})
    with_ion = sample_snapshots(out, tmp_path / "with_ion", mask="@1-6,13", **site)
    assert with_ion["snapshots"][1]["topology"] != with_ion["snapshots"][0]["topology"]
