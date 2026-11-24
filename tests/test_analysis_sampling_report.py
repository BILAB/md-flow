"""Independent numerical controls plus actual cpptraj coordinate/extraction checks."""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil

import numpy as np
import pytest
import yaml

from mdflow.analysis import (AnalysisError, _reference_coords, block_summary, common_pca,
                             evaluate_nac, parse_mmpbsa, run_analysis, run_cpptraj)
from mdflow.sampling import cluster_representatives, sample_snapshots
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
                                    box=kind != "reference_box")
    for i in range(4):
        xyz = np.zeros((natoms, 3))
        if kind == "nonfinite":
            xyz[0, 0] = np.nan
        trajectory.add_coordinates(xyz)
        if kind != "reference_box":
            trajectory.add_box([40, 40, 40, 90, 90, 90])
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
