"""Periodic coordinates, restart provenance and source residue identities."""
from __future__ import annotations

import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from mdflow import mdstage, pdb, production, restraints, topology
from mdflow.config import _default_config
from test_parm7_input import _config, _system


def _tools(*names):
    missing = [name for name in names if not shutil.which(name)]
    if missing:
        pytest.skip("Needs " + ", ".join(missing))


def _leap(directory, body, output):
    _tools("tleap")
    script = directory / "build.in"
    script.write_text("source leaprc.protein.ff19SB\nsource leaprc.water.opc\n"
                      + body + "\nquit\n")
    proc = subprocess.run(["tleap", "-f", script.name], cwd=directory, check=True,
                          capture_output=True, text=True)
    assert "Exiting LEaP: Errors = 0;" in proc.stdout, proc.stdout
    return directory / output


def _peptide(directory, sequence="ACE ALA VAL NME"):
    return _leap(directory, f"p = sequence {{ {sequence} }}\nsavePdb p peptide.pdb", "peptide.pdb")


def _prepare(directory, source, settings=""):
    _tools("tleap")
    cfg = _config(directory, f"replicas: 1\ninput: {{pdb: {source.name}}}\n" + settings)
    result = topology.prepare_topology(cfg, directory)
    return Path(result["parm"])


def _production_cfg(engine, splits=1):
    cfg = _default_config()
    cfg["md"]["engine"] = engine
    cfg["md"]["openmm"].update(platform="CPU")
    cfg["md"]["production"].update(total_steps=6 * splits, split_segments=splits, ntwx=3,
                                   ntpr=3, ntwr=6, cut=7, dt=0.001)
    return cfg


@pytest.fixture
def periodic_peptides(tmp_path):
    from parmed import load_file

    parm = _leap(tmp_path, """a = sequence { ACE ALA VAL NME }
b = copy a
translate b { 9 0 0 }
p = combine { a b }
solvateBox p OPCBOX 8.0
saveAmberParm p peptide.parm7 peptide.rst7""", "peptide.parm7")
    return parm, load_file(str(parm), str(parm.with_suffix(".rst7")))


@pytest.mark.parametrize("water", ["opc", "tip3p", "spce", "tip4pew"])
def test_salt_replaces_water_in_the_same_box(tmp_path, water):
    import parmed
    from parmed.amber import Rst7
    from scipy.spatial import cKDTree

    box = {"opc": "OPCBOX", "tip3p": "TIP3PBOX", "spce": "SPCBOX", "tip4pew": "TIP4PEWBOX"}[water]
    ion_parameters = "frcmod.ionslm_126_opc" if water == "opc" else f"frcmod.ionsjc_{water}"
    parm = _prepare(tmp_path, _peptide(tmp_path, "ACE LYS LYS VAL NME"),
                    f"forcefield: {{water: {water}, water_box: {box}, water_frcmod: frcmod.{water}, "
                    f"ions_frcmod: {ion_parameters}}}\nsolvent: {{buffer_A: 12, ion_concentration: 0.15}}\n")
    top = parmed.load_file(str(parm))
    rst = Rst7.open(str(parm.with_suffix(".rst7")))
    placed = [line for line in parm.with_name("ionized.pdb").read_text().splitlines() if line.startswith("ATOM")]
    np.testing.assert_allclose(top.box, rst.box, atol=1e-6, rtol=0)
    # LEaP may reorder ions and water, so compare the complete coordinate multiset.
    positions = lambda xyz: sorted(map(tuple, np.round(np.asarray(xyz, dtype=float).reshape(-1, 3), 3)))
    file = [[float(line[k:k + 8]) for k in (30, 38, 46)] for line in placed]
    assert positions(rst.coordinates) == positions(file)
    count = {name: sum(r.name == name for r in top.residues) for name in ("Na+", "Cl-", "WAT")}
    assert count["Cl-"] == count["Na+"] + 2 and count["Na+"] == round(0.15 * count["WAT"] / 55.34)
    xyz = np.asarray(rst.coordinates).reshape(-1, 3)
    ions = xyz[[r.atoms[0].idx for r in top.residues if r.name in ("Na+", "Cl-")]] % top.box[:3]
    solute = xyz[[a.idx for r in top.residues if r.name not in ("Na+", "Cl-", "WAT") for a in r.atoms]] % top.box[:3]
    assert cKDTree(solute, boxsize=top.box[:3]).query(ions)[0].min() > 5.99
    assert not cKDTree(ions, boxsize=top.box[:3]).query_pairs(5.99)
    # no empty space at the faces, and no overlap across them
    np.testing.assert_allclose(np.ptp(np.array(file), axis=0), top.box[:3], atol=1.5)
    oxygen = np.asarray(rst.coordinates).reshape(-1, 3)[[r.atoms[0].idx for r in top.residues if r.name == "WAT"]]
    oxygen %= top.box[:3]
    assert cKDTree(oxygen, boxsize=top.box[:3]).query_pairs(2.45) <= cKDTree(oxygen).query_pairs(2.45)


@pytest.mark.parametrize("shape", ["distance_between_molecules", "distance", "angle", "position"])
def test_amber_and_openmm_periodic_restraint_energy(tmp_path, periodic_peptides, shape):
    _tools("sander")
    mm = pytest.importorskip("openmm")
    from openmm import app, unit
    from mdflow import openmm_engine as om
    from mdflow.amber_input import parse_disang, parse_mdin
    from parmed.amber import Rst7

    parm, top = periodic_peptides
    original = top.coordinates.copy()
    xyz = original.copy()
    n, ca, cb = [next(a.idx for a in top.residues[1].atoms if a.name == name)
                 for name in ("N", "CA", "CB")]
    other = next(a.idx for a in top.residues[5].atoms if a.name == "N")
    if shape == "distance_between_molecules":
        moved = [a.idx for r in top.residues[4:8] for a in r.atoms]
        xyz[moved, 0] += top.box[0]
        parameters = f"iat={n+1},{other+1}, r1=7,r2=8,r3=8.5,r4=12,rk2=2,rk3=5"
    else:
        xyz[n, 0] += top.box[0]
        parameters = (f"iat={n+1},{ca+1},{cb+1}, r1=30,r2=60,r3=80,r4=100,rk2=2,rk3=20"
                      if shape == "angle" else
                      f"iat={n+1},{ca+1}, r1=0.8,r2=1.2,r3=1.4,r4=1.8,rk2=2,rk3=5")
    positional = shape == "position"
    disang = "" if positional else f"&rst {parameters}, /\n"
    distance_input = "" if positional else " &wt type='END' /\nDISANG=disang.rst\n"
    text = (f"Single point\n &cntrl\n imin=1,maxcyc=0,ncyc=0,ntb=1,cut=7,ntxo=2,"
            f"ntr={int(positional)},restraint_wt=2,restraintmask='@{n+1}',nmropt={int(not positional)},\n"
            f" /\n{distance_input}")
    start = tmp_path / "wrapped.rst7"
    ref = tmp_path / "reference.rst7"
    vel = np.full_like(xyz, 0.25)
    om.write_ncrst(str(start), xyz, vel, top.box, 123.456, "wrapped")
    om.write_ncrst(str(ref), original, None, top.box, 0, "reference")
    mdin = parse_mdin(text)
    system = om.build_system(app.AmberPrmtopFile(str(parm)), mdin, 1e-5)
    if positional:
        om.add_positional_restraints(system, top, mdin, original)
    else:
        om.add_nmr_restraints(system, parse_disang(disang))
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    context.setPositions(xyz * unit.angstrom)
    energy = context.getState(getEnergy=True, groups={om.POSRES_GROUP, om.NMR_GROUP}).getPotentialEnergy()
    expected = energy.value_in_unit(unit.kilocalorie_per_mole)
    calls = []

    def run(cmd, cwd):
        calls.append(cmd)
        subprocess.run(cmd, cwd=cwd, check=True, capture_output=True)

    if positional:
        # The pipeline uses its start as -ref. Also check a separate reference
        # in the original image, which is where raw Cartesian energies differ.
        (tmp_path / "point.in").write_text(text)
        helper = getattr(restraints, "image_amber_restraints", None)
        coords, aligned_ref = helper(parm, start, text, tmp_path, "point", ref) if helper else (start, ref)
        run(["sander", "-O", "-i", "point.in", "-o", "point.out", "-p", str(parm),
             "-c", str(coords), "-ref", str(aligned_ref), "-r", "point.rst7"], tmp_path)
    else:
        mdstage.run_segments(tmp_path, ["point"], {"point": text}, parm, start, ["sander"], run,
                             aux={"disang.rst": disang})
    output = (tmp_path / "point.out").read_text()
    energy_amber = float(re.findall(r"RESTRAINT\s*=\s*([-+.0-9E]+)", output)[-1])
    assert energy_amber == pytest.approx(expected, abs=1e-3)
    imaged = Rst7.open(calls[0][calls[0].index("-c") + 1])
    np.testing.assert_array_equal(imaged.velocities, Rst7.open(str(start)).velocities)
    np.testing.assert_array_equal(imaged.box, top.box)
    assert float(imaged.time) == pytest.approx(123.456)
    if not positional:
        assert "imaged_start" in json.loads((tmp_path / "run_record.jsonl").read_text())["sha256"]
        mdstage.run_segments(tmp_path, ["point"], {"point": text}, parm, start, ["sander"], run,
                             aux={"disang.rst": disang})
        assert len(calls) == 1


def test_amber_keeps_unshifted_restart_path(tmp_path, periodic_peptides):
    _tools("sander")
    parm, _ = periodic_peptides
    start = parm.with_suffix(".rst7")
    text = ("Point\n &cntrl imin=1,maxcyc=0,ncyc=0,ntb=1,cut=7,"
            "ntr=1,restraint_wt=2,restraintmask=':1-8', /\n")
    before = start.read_bytes()
    calls = []

    def run(cmd, cwd):
        calls.append(cmd)
        subprocess.run(cmd, cwd=cwd, check=True, capture_output=True)

    mdstage.run_segments(tmp_path, ["point"], {"point": text}, parm, start, ["sander"], run, ref=True)
    for flag in ("-c", "-ref"):
        assert calls[0][calls[0].index(flag) + 1] == str(start)
    assert start.read_bytes() == before
    assert not (tmp_path / "point.imaged.rst7").exists()


@pytest.mark.parametrize("gamma", [90, 60])
def test_trace_matches_periodic_distance_and_angle_force(gamma):
    mm = pytest.importorskip("openmm")
    from openmm import unit
    from openmm.app.internal.unitcell import computePeriodicBoxVectors
    from mdflow.amber_input import parse_disang
    from mdflow import openmm_engine as om

    system = mm.System()
    for _ in range(3):
        system.addParticle(1)
    vectors = computePeriodicBoxVectors(4, 4, 4, np.pi / 2, np.pi / 2, np.deg2rad(gamma))
    system.setDefaultPeriodicBoxVectors(*vectors)
    nmr = parse_disang("&rst iat=1,2, r1=0,r2=0,r3=0,r4=10,rk2=1,rk3=1, /\n"
                       "&rst iat=1,2,3, r1=0,r2=0,r3=0,r4=180,rk2=1,rk3=1, /\n")
    om.add_nmr_restraints(system, nmr)
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    xyz = np.asarray(vectors.value_in_unit(unit.angstrom))[1] + [1.4534, 0, 0]
    context.setPositions(np.array([xyz, [0, 0, 0], [1, 1, 0]]) * unit.angstrom)
    trace = om.restraint_values(context, nmr)
    assert trace == pytest.approx([1.4534, 45])
    energy = context.getState(getEnergy=True, groups={om.NMR_GROUP}).getPotentialEnergy()
    assert energy.value_in_unit(unit.kilocalorie_per_mole) == pytest.approx(trace[0] ** 2 + np.deg2rad(trace[1]) ** 2)


@pytest.mark.parametrize("legacy", [False, True])
def test_finished_segment_refuses_engine_change(tmp_path, periodic_peptides, monkeypatch, legacy):
    _tools("sander")
    parm, _ = periodic_peptides
    cfg = _production_cfg("sander")
    production.run_production(cfg, tmp_path, parm, parm.with_suffix(".rst7"), new_velocities=True)
    record_file = tmp_path / "f_pr/run_record.jsonl"
    if legacy:
        record = json.loads(record_file.read_text())
        for key in ("engine_name", "engine", "argv"):
            record.pop(key, None)
        record_file.write_text(json.dumps(record) + "\n")

    def no_engine(_cfg):
        pytest.fail("A finished segment tried to resolve an engine binary")

    monkeypatch.setattr(production, "_engine", no_engine)
    run = lambda: production.run_production(cfg, tmp_path, parm, parm.with_suffix(".rst7"),
                                             new_velocities=True)
    run()
    before = record_file.read_bytes()
    cfg["md"]["engine"] = "openmm"
    with pytest.raises(RuntimeError, match=r"sander.*openmm.*new output directory.*md.engine: sander"):
        run()
    assert record_file.read_bytes() == before


@pytest.mark.parametrize("ascii_copy", [False, True])
def test_duplicate_restart_state_ignores_title_and_time(tmp_path, ascii_copy):
    from mdflow.openmm_engine import write_ncrst, write_rst7
    from parmed.amber import Rst7

    _system(tmp_path)
    first, second = [tmp_path / name for name in ("a.rst7", "b.rst7")]
    xyz = np.arange(18).reshape(6, 3) / 10
    vel = np.ones_like(xyz)
    box = [30, 30, 30, 90, 90, 90]
    write_ncrst(str(first), xyz, vel, box, 10, "first")
    writer = write_rst7 if ascii_copy else write_ncrst
    writer(str(second), xyz, vel, box, 20, "second")
    assert first.read_bytes() != second.read_bytes()
    a, b = (Rst7.open(str(p)) for p in (first, second))
    np.testing.assert_allclose(a.coordinates, b.coordinates, atol=5e-8, rtol=0)
    np.testing.assert_allclose(a.velocities, b.velocities, atol=1.03e-6, rtol=0)
    np.testing.assert_array_equal(a.box, b.box)
    cfg = _config(tmp_path, "replicas: 2\ninput: {parm7: system.parm7, rst7: [a.rst7, b.rst7], start: production}\n")
    with pytest.raises(ValueError, match=r"input.rst7.*same coordinates and velocities"):
        topology.import_topology(cfg, tmp_path / "duplicate")
    write_ncrst(str(second), xyz, vel * 2, box, 20, "second")
    assert len(topology.import_topology(cfg, tmp_path / "different")["rst"]) == 2


@pytest.mark.parametrize("engine", ["openmm", "sander"])
def test_new_start_and_continuation_restart_clock(tmp_path, periodic_peptides, monkeypatch, engine):
    if engine == "openmm":
        pytest.importorskip("openmm")
    else:
        _tools("sander")
    from mdflow import openmm_engine
    from parmed.amber import Rst7, NetCDFTraj

    parm, top = periodic_peptides
    start = tmp_path / "old_clock.rst7"
    monkeypatch.setenv("PYTHONPATH", str(Path(openmm_engine.__file__).resolve().parents[1]))
    openmm_engine.write_ncrst(str(start), top.coordinates, np.zeros_like(top.coordinates),
                             top.box, 123.456, "old clock")
    cfg = _production_cfg(engine)
    for new, t0 in ((True, 0), (False, 123.456)):
        run = tmp_path / ("new" if new else "continued")
        rst = production.run_production(cfg, run, parm, start, new_velocities=new)
        assert float(Rst7.open(str(rst)).time) == pytest.approx(t0 + 0.006, abs=2e-6)
        traj = NetCDFTraj.open_old(str(rst.with_suffix(".nc")))
        try:
            assert traj.time == pytest.approx([t0 + 0.003, t0 + 0.006], abs=1e-5)
        finally:
            traj.close()


def _cif(directory, chains, *, disulfide=False):
    import gemmi

    path = _peptide(directory, "ACE CYS ALA CYS NME" if disulfide else "ACE ALA VAL NME")
    source = gemmi.read_structure(str(path))
    chain = source[0][0].clone()
    del source[0][0]
    for i, name in enumerate(chains):
        chain.name = name
        for j, residue in enumerate(chain):
            residue.seqid = gemmi.SeqId(j + (10000 if disulfide else 1), "A" if disulfide and j == 1 else " ")
            for atom in residue:
                atom.pos.x += 9 * i
        source[0].add_chain(chain)
    source.setup_entities()
    if disulfide:
        chain = source[0][0]
        sulfur = chain[1].find_atom("SG", "*")
        chain[3].find_atom("SG", "*").pos = sulfur.pos + gemmi.Position(2.03, 0, 0)
        bond = gemmi.Connection()
        bond.name = "ss"
        bond.type = gemmi.ConnectionType.Disulf
        bond.partner1 = gemmi.AtomAddress(chain.name, chain[1].seqid, "CYS", "SG")
        bond.partner2 = gemmi.AtomAddress(chain.name, chain[3].seqid, "CYS", "SG")
        source.connections.append(bond)
    out = directory / "solute.cif"
    source.make_mmcif_document().write_file(str(out))
    return out


def test_mmcif_large_disulfide_with_insertion_code(tmp_path):
    import parmed

    source = _cif(tmp_path, ["A"], disulfide=True)
    parm = _prepare(tmp_path, source)
    final = parmed.load_file(str(parm))
    sulfur = [b for b in final.bonds if b.atom1.name == b.atom2.name == "SG"]
    assert len(sulfur) == 1
    assert {sulfur[0].atom1.residue.idx + 1, sulfur[0].atom2.residue.idx + 1} == {2, 4}
    out = tmp_path / "disang.rst"
    restraints.emit_disang([{"atoms": ["A:2@SG", ":4@SG"]}], parm, out)
    assert {int(i) - 1 for i in re.search(r"iat=(\d+),(\d+)", out.read_text()).groups()} == {
        sulfur[0].atom1.idx, sulfur[0].atom2.idx}
    mapping = json.loads(parm.with_name("residue_map.json").read_text())
    assert (mapping[1]["chain"], mapping[1]["residue_number"], mapping[1]["insertion_code"],
            mapping[1]["leap_index"], mapping[1]["topology_index"]) == ("A", 10001, "A", 2, 2)


def test_mmcif_full_chain_restraint_selector(tmp_path):
    import parmed

    parm = _prepare(tmp_path, _cif(tmp_path, ["AA", "BB"]))
    final = parmed.load_file(str(parm))
    out = tmp_path / "disang.rst"
    restraints.emit_disang([{"atoms": ["AA:2@N", "BB:6@N"]}], parm, out)
    assert [int(i) - 1 for i in re.search(r"iat=(\d+),(\d+)", out.read_text()).groups()] == [
        next(a.idx for a in final.residues[j].atoms if a.name == "N") for j in (1, 5)]


@pytest.mark.parametrize("chains", [("AA", "BA"), ("AAA", "BBA")])
def test_mmcif_distinct_full_chains_split_mmpbsa(tmp_path, chains):
    import parmed

    parm = _prepare(tmp_path, _cif(tmp_path, chains))
    final = parmed.load_file(str(parm))
    masks = pdb.derive_mmpbsa_masks(parm.with_name("complex.cif"), [chains[0]], [chains[1]], topology=final)
    assert (masks["receptor_mask"], masks["ligand_mask"]) == (":1-4", ":5-8")


def test_mmcif_too_many_leap_chains_gives_input_remedy(tmp_path):
    from string import ascii_letters, digits

    source = _cif(tmp_path, [*ascii_letters, *digits, "another"])
    with pytest.raises(ValueError, match=r"input.pdb.*62.*input.parm7.*input.rst7"):
        _prepare(tmp_path, source)


def test_cpptraj_concatenates_segments_in_path_with_spaces(tmp_path, periodic_peptides):
    _tools("sander", "cpptraj")
    parm, _ = periodic_peptides
    ref = tmp_path / "external topology"
    ref.mkdir()
    alias = ref / "complex.parm7"
    alias.symlink_to(parm)
    cfg = _production_cfg("sander", splits=2)
    production.run_production(cfg, tmp_path / "run with spaces", alias, parm.with_suffix(".rst7"),
                              new_velocities=True)
    out = tmp_path / "run with spaces/f_pr"
    assert production.production_complete(out, cfg)
    assert "parm " in (out / "concat.cpptraj.in").read_text()


def test_every_equilibration_stage_writes_its_energies(tmp_path, monkeypatch):
    from mdflow import config, equilibrate

    cfg = config._default_config()
    seen = {}
    monkeypatch.setattr(equilibrate.pdblib, "parm_solute_residue_count", lambda parm: 3)
    monkeypatch.setattr(equilibrate.pdblib, "check_solute_prefix", lambda parm, n: None)
    def stop(directory, stems, inputs, *args, **kwargs):
        seen.update(inputs)
        raise StopIteration
    monkeypatch.setattr(equilibrate, "run_segments", stop)
    with pytest.raises(StopIteration):
        equilibrate.run_equilibrate(cfg, tmp_path, tmp_path / "x.parm7", tmp_path / "x.rst7", None)
    values = [{k: int(v) for k, v in re.findall(r"(nstlim|ntpr|ntwx|ntwr)=(\d+)", text)} for text in seen.values()]
    assert sum(v["nstlim"] for v in values) == 500000        # 1 ns
    assert all(v[key] <= v["nstlim"] for v in values for key in ("ntpr", "ntwx", "ntwr"))
    assert values[1]["nstlim"] == values[1]["ntpr"] == 5000
