"""Submitted runs honor the requested endpoint, including their preflight."""
import os
from pathlib import Path
import subprocess

from click.testing import CliRunner
import pytest

from mdflow.cli import cli
from mdflow.sites.runner import render_submit_script


@pytest.mark.parametrize("first,last,tools", [
    ("prepare", "prepare", ["gmx", "tleap"]),
    ("mmpbsa", "mmpbsa", ["cpptraj", "ante-MMPBSA.py", "MMPBSA.py"]),
])
def test_generated_script_needs_only_requested_tools(tmp_path, first, last, tools):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name in tools:
        executable = bindir / name
        executable.write_text("#!/bin/sh\nexit 0\n")
        executable.chmod(0o755)
    capture = tmp_path / "arguments"
    executable = bindir / "mdflow"
    executable.write_text('#!/bin/sh\nprintf "%s\\n" "$@" > "$MDFLOW_TEST_CAPTURE"\n')
    executable.chmod(0o755)
    script = tmp_path / "job.sh"
    script.write_text(render_submit_script(
        {"scheduler": "local"}, tmp_path, tmp_path / "system.yaml",
        stages=first, to_stage=last, replica=2,
    ))
    result = subprocess.run(["/bin/bash", str(script)], capture_output=True, text=True,
                            env={**os.environ, "PATH": str(bindir) + os.pathsep + os.defpath,
                                 "MDFLOW_TEST_CAPTURE": str(capture)})
    assert result.returncode == 0, result.stderr
    args = capture.read_text().splitlines()
    assert args[args.index("--from") + 1] == first
    assert args[args.index("--to") + 1] == last
    assert args[args.index("--replica") + 1] == "2"


def test_dry_run_endpoint_for_three_replicas(tmp_path: Path):
    cfg = tmp_path / "system.yaml"
    cfg.write_text("input:\n  pdb: complex.pdb\nreplicas: 3\n")
    result = CliRunner().invoke(cli, ["submit", "-c", str(cfg), "--dry-run",
                                     "--to", "production"])
    assert result.exit_code == 0, result.output
    scripts = sorted(tmp_path.glob("submit_*.sh"))
    assert len(scripts) == 3
    for replica, script in enumerate(scripts, 1):
        text = script.read_text()
        assert f"--to production --replica {replica}" in text
        assert "command -v MMPBSA.py" not in text


def test_site_option_wins_over_site_file(tmp_path: Path):
    (tmp_path / "ours.yaml").write_text("scheduler: pbs\nqueue: ours\n")
    cfg = tmp_path / "system.yaml"
    cfg.write_text("input:\n  pdb: complex.pdb\nhpc:\n  site_file: ours.yaml\n")
    runner = CliRunner()
    assert runner.invoke(cli, ["submit", "-c", str(cfg), "--dry-run"]).exit_code == 0
    assert "#PBS -N mdflow_r01" in (tmp_path / "submit_mdflow_r01.sh").read_text()
    result = runner.invoke(cli, ["submit", "-c", str(cfg), "--dry-run", "--site", "slurm"])
    assert result.exit_code == 0, result.output
    text = (tmp_path / "submit_mdflow_r01.sh").read_text()
    assert "#SBATCH --job-name=mdflow_r01" in text and "#PBS" not in text


def test_reversed_range_refused_before_writing_script(tmp_path):
    with pytest.raises(ValueError, match="follows end"):
        render_submit_script({}, tmp_path, tmp_path / "system.yaml",
                             stages="production", to_stage="prepare")
