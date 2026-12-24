"""Configuration, submission and installation regressions."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from click.testing import CliRunner
import pytest

from mdflow import config, pipeline
from mdflow.cli import cli


ROOT = Path(config.__file__).resolve().parents[2]


def _config(tmp_path, settings=""):
    path = tmp_path / "system.yaml"
    path.write_text("input: {pdb: complex.cif}\n" + settings)
    return path


@pytest.mark.parametrize("settings,key", [
    ('md: {production: {restraints: "false"}}', "md.production.restraints"),
    ('md: {gate: {enabled: "true"}}', "md.gate.enabled"),
    ('md: {equilibrate: {keep_trajectories: 0}}', "md.equilibrate.keep_trajectories"),
    ('md: {minimize: {stage2: {maxcyc: true}}}', "md.minimize.stage2.maxcyc"),
    ('solvent: {buffer_A: "10.0"}', "solvent.buffer_A"),
    ('forcefield: {protein: false}', "forcefield.protein"),
    ('forcefield: {custom_prep: ligand.prep}', "forcefield.custom_prep"),
    ('md: {equilibrate: {npt_steps: [20, 1.5]}}', "md.equilibrate.npt_steps[1]"),
    ('mmpbsa: {pb: {scale: null}}', "mmpbsa.pb.scale"),
    ('mmpbsa: {ligand_chains: [true]}', "mmpbsa.ligand_chains[0]"),
    ('restraints: {distance: [{atoms: ["1@CA", "2@CA"], k: "2"}]}',
     "restraints.distance[0].k"),
    ('hpc: {mpi_np_minimize: "2"}', "hpc.mpi_np_minimize"),
])
def test_config_rejects_wrong_scalar_and_list_types(tmp_path, settings, key):
    with pytest.raises(ValueError, match=re.escape(key)):
        config.load_config(_config(tmp_path, settings))


def test_number_fields_accept_integers(tmp_path):
    cfg = config.load_config(_config(tmp_path, "solvent: {buffer_A: 10}\n"))
    assert cfg["solvent"]["buffer_A"] == 10


@pytest.mark.parametrize("replicas", ["1.9", "true", '"2"', "0"])
def test_config_rejects_invalid_replica_count(tmp_path, replicas):
    with pytest.raises(ValueError, match="replicas"):
        config.load_config(_config(tmp_path, f"replicas: {replicas}\n"))


@pytest.mark.parametrize("settings,key", [
    ("replicas: 2\nreplicas: 1\n", "replicas"),
    ("md: {production: {restraints: true, restraints: false}}\n", "restraints"),
])
def test_config_rejects_duplicate_yaml_keys(tmp_path, settings, key):
    with pytest.raises(ValueError, match=f"duplicate key.*{key}"):
        config.load_config(_config(tmp_path, settings))


def test_config_warns_about_unused_input_keys(tmp_path, capsys):
    path = tmp_path / "system.yaml"
    path.write_text("input: {pdb: complex.cif, ligand_resnames: [LIG], coordinates_only: false}\n")
    assert config.load_config(path)["input"]["coordinates_only"] is False
    warnings = capsys.readouterr().err
    assert "input.ligand_resnames" in warnings
    assert "input.coordinates_only" in warnings


def _submit(path, *options):
    return CliRunner().invoke(cli, ["submit", "-c", str(path), "-w", str(path.parent),
                                   "--dry-run", "--replica", "1", *options])


def test_pbs_docs_keep_custom_profile_and_cli_warns_on_override(tmp_path):
    (tmp_path / "ours.yaml").write_text(
        'scheduler: pbs\nqueue: customqueue\nncpus: 2\nngpus: 0\nwalltime: "00:20:00"\n')
    path = _config(tmp_path, "hpc: {site_file: ours.yaml}\n")
    for page in ("hpc.md", "hpc.ja.md"):
        command = next(line for line in (ROOT / "docs" / page).read_text().splitlines()
                       if line.startswith("mdflow submit") and "--dry-run" in line)
        assert "--site" not in command
    result = _submit(path)
    assert result.exit_code == 0, result.output
    script = (tmp_path / "submit_mdflow_r01.sh").read_text()
    assert "#PBS -q customqueue" in script
    assert "ncpus=2:ngpus=0" in script
    assert "#PBS -l walltime=00:20:00" in script
    result = _submit(path, "--site", "pbs")
    assert result.exit_code == 0, result.output
    assert "--site" in result.stderr and "hpc.site_file" in result.stderr
    assert "#PBS -q default" in (tmp_path / "submit_mdflow_r01.sh").read_text()


@pytest.mark.parametrize("site", ["pbs", "local"])
def test_bundled_site_ignores_namesake_directory(tmp_path, monkeypatch, site):
    monkeypatch.chdir(tmp_path)
    (tmp_path / site).mkdir()
    path = _config(tmp_path, f"hpc: {{site: {site}}}\n")
    result = _submit(path, *(["--site", site] if site == "pbs" else []))
    assert result.exit_code == 0, result.exception


@pytest.mark.parametrize("site", ["local", "pbs", "torque", "slurm"])
def test_submit_defaults_mpi_ranks_to_merged_cpus(tmp_path, site):
    path = _config(tmp_path, f"hpc: {{site: {site}, ncpus: 2, ngpus: 0}}\n")
    result = _submit(path)
    assert result.exit_code == 0, result.exception
    assert "export MDFLOW_MPI_NP=2\n" in (tmp_path / "submit_mdflow_r01.sh").read_text()


def test_submit_rejects_explicit_ranks_over_cpu_allocation(tmp_path):
    (tmp_path / "ours.yaml").write_text("scheduler: pbs\nncpus: 4\nmpi_np_minimize: 3\n")
    path = _config(tmp_path, "hpc: {site_file: ours.yaml, ncpus: 2}\n")
    result = _submit(path)
    assert result.exit_code != 0
    assert "mpi_np_minimize" in str(result.exception) and "ncpus" in str(result.exception)


def test_uge_script_requests_queue_gpu_and_slots(tmp_path):
    (tmp_path / "ours.yaml").write_text("scheduler: uge\nqueue: gpuq\nngpus: 2\nncpus: 3\n"
                                       "uge_gpu_resource: accelerator\nuge_parallel_env: threaded\n")
    result = _submit(_config(tmp_path, "hpc: {site_file: ours.yaml}\n"))
    assert result.exit_code == 0, result.exception
    script = tmp_path / "submit_mdflow_r01.sh"
    for directive in ("#$ -q gpuq", "#$ -l accelerator=2", "#$ -pe threaded 3"):
        assert directive in script.read_text()
    subprocess.run(["bash", "-n", str(script)], check=True)


@pytest.mark.parametrize("resources,key", [
    ("ngpus: 1, ncpus: 1", "uge_gpu_resource"),
    ("ngpus: 0, ncpus: 2", "uge_parallel_env"),
])
def test_uge_requires_names_for_requested_resources(tmp_path, resources, key):
    result = _submit(_config(tmp_path, f"hpc: {{site: uge, {resources}}}\n"))
    assert result.exit_code != 0
    assert key in str(result.exception)


def test_prepare_reclaims_lock_after_sigkill(tmp_path, monkeypatch):
    monkeypatch.setenv("PBS_JOBID", "42.batch")
    owner = subprocess.Popen(
        [sys.executable, "-c",
         "import sys, time; from pathlib import Path; from mdflow.pipeline import _prepare_lock\n"
         "with _prepare_lock(Path(sys.argv[1])):\n print('locked', flush=True); time.sleep(8)",
         str(tmp_path)],
        stdout=subprocess.PIPE, text=True,
    )
    lock = tmp_path / ".prepare.lock"
    try:
        assert owner.stdout.readline().strip() == "locked"
    finally:
        owner.kill()
        owner.wait(timeout=2)
    with pipeline._prepare_lock(tmp_path, wait_s=0.01, give_up_s=0.05):
        current = json.loads(next(lock.iterdir()).read_text())
        assert current["pid"] == os.getpid()
        assert current["job_id"] == "42.batch"
        assert current["host"] and current["started"]
    assert not lock.exists()


def test_prepare_reports_remote_owner_and_leaves_lock(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(pipeline.socket, "gethostname", lambda: "node1")
    with pipeline._prepare_lock(tmp_path):
        monkeypatch.setattr(pipeline.socket, "gethostname", lambda: "node2")
        lock = tmp_path / ".prepare.lock"
        with pytest.raises(RuntimeError, match=r"node1.*rm -r"):
            with pipeline._prepare_lock(tmp_path, wait_s=0.01, give_up_s=0.02):
                pytest.fail("Acquired another host's prepare lock")
        waiting = capsys.readouterr().err
        assert "node1" in waiting and str(lock) in waiting and "rm -r" in waiting
        assert lock.is_dir()


@pytest.mark.skipif(not shutil.which("sander"), reason="AmberTools is required")
def test_bundled_install_check_selects_installed_sander(monkeypatch):
    from mdflow.equilibrate import _engine
    from mdflow.minimize import _pmemd_mpi

    monkeypatch.setenv("MDFLOW_MPI_NP", "1")
    path = ROOT / "examples" / "1ubq_protein" / "system.yaml"
    cfg = config.load_config(path)
    assert cfg["md"]["engine"] == "sander"
    for invocation in (_engine(cfg), _pmemd_mpi(cfg)):
        assert invocation[-1] in ("sander", "sander.MPI")
        assert shutil.which(invocation[-1])


@pytest.mark.skipif(not shutil.which("agy"), reason="Antigravity validator is unavailable")
def test_documented_antigravity_plugin_passes_strict_validation(tmp_path):
    def command(page):
        content = (ROOT / "docs" / page).read_text()
        for block in re.findall(r"```bash\n(.*?)```", content, re.S):
            if "agy plugin validate --strict" in block:
                return block
        return re.search(r"`(agy plugin validate --strict [^`]+)`", content)[1]

    english = command("agents.md")
    assert english == command("agents.ja.md")
    result = subprocess.run(["bash", "-e", "-c", english], cwd=ROOT, text=True,
                            capture_output=True, env={**os.environ, "TMPDIR": str(tmp_path)},
                            timeout=25)
    assert result.returncode == 0, result.stdout + result.stderr
    assert re.search(r"skills\s+2", result.stdout)
