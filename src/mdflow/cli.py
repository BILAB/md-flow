"""mdflow CLI. Click DefaultGroup so `mdflow` (no subcommand) shows help.

Usage:
    mdflow init <name>
    mdflow prepare -c system.yaml
    mdflow minimize -c system.yaml
    mdflow equilibrate -c system.yaml
    mdflow production -c system.yaml
    mdflow mmpbsa -c system.yaml
    mdflow run -c system.yaml [--from STAGE] [--to STAGE] [--force]
    mdflow status -c system.yaml
    mdflow submit -c system.yaml [--site PROFILE] [--dry-run]
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from typing import Optional

import click
from click_default_group import DefaultGroup

from . import config as cfgmod
from . import pipeline
from .sites import merge_site_into_hpc
from .sites.runner import SUBMIT_COMMAND, render_submit_script


def _load(config_path: str):
    cfg = cfgmod.load_config(config_path)
    return cfg


def _workdir(cfg: dict, override: Optional[str] = None) -> Path:
    if override:
        return Path(override).resolve()
    return Path(cfg["_root"]).resolve()


@click.group(cls=DefaultGroup, default="help", default_if_no_args=True)
@click.version_option(package_name="mdflow")
def cli() -> None:
    """AMBER enzyme–substrate MD, trajectory analysis, sampling and reports."""


@cli.command()
def help() -> None:  # noqa: A001
    """Print top-level help."""
    click.echo(cli.get_help(click.Context(cli)))


@cli.command()
@click.argument("name")
@click.option("--with-cofactor", is_flag=True,
              help="Emit a skeleton including ATP/MG-style cofactor entries.")
@click.option("--workdir", "-w", type=click.Path(), default=None,
              help="Directory where system.yaml will be written.")
def init(name: str, with_cofactor: bool, workdir: Optional[str]) -> None:
    """Write a starter system.yaml for `name`."""
    from .render import atomic_write_text
    target = Path(workdir or ".").resolve() / name
    target.mkdir(parents=True, exist_ok=True)
    yaml_path = target / "system.yaml"
    if with_cofactor:
        cofactor_block = (
            "  custom_prep: [ATP.prep]\n  custom_frcmod: [frcmod.phos]\n"
            "  extra_atom_types: ['\"O3\" \"O\" \"sp3\"']\n"
        )
        receptor_extra = "[ATP, MG]    # cofactors carried by the receptor"
    else:
        cofactor_block = (
            "  custom_prep: []\n  custom_frcmod: []\n  extra_atom_types: []\n"
        )
        receptor_extra = "[]            # add cofactor resnames if they belong to receptor"
    atomic_write_text(
        yaml_path,
        f"# mdflow system configuration for `{name}`\n"
        f"input:\n  pdb: complex.cif        # or .pdb — relative to this file\n\n"
        f"forcefield:\n  protein: ff19SB\n  water: opc\n  general: gaff2\n"
        f"{cofactor_block}\n"
        f"solvent:\n  buffer_A: 10.0\n  ion_concentration: 0.15\n\n"
        f"md:\n"
        f"  # default procedure: rest_pr 50 ns -> pre_pr ~10 ns -> production 200 ns;\n"
        f"  # rest_pr and pre_pr run only when restraints are configured\n"
        f"  production:\n    total_steps: 100000000   # 200 ns at 2 fs\n"
        f"    split_segments: 20       # 10 ns segments; resubmit to resume\n\n"
        f"mmpbsa:\n  receptor_chains: null   # null = first chain\n"
        f"  ligand_chains: null     # null = second chain\n"
        f"  receptor_extra: {receptor_extra}\n"
        f"  startframe: 1\n  endframe: null   # null = last production frame\n  interval: 1\n"
        f"  decomp: [2, 4]\n\n"
        f"hpc:\n  site: local             # or 'pbs' / 'torque' / 'slurm' / 'uge' / path to your own profile YAML\n",
    )
    click.echo(f"wrote {yaml_path}")


_STAGE_HELP = {
    "prepare": "Run a_top: tleap + gmx genion -> complex.{parm7,rst7,pdb}. With input.parm7: "
               "check the given system and copy it.",
    "minimize": "Run b_min.",
    "equilibrate": "Run c_eq.",
    "rest_pr": "Run d_rest_pr (full-strength restraints, no positional restraints).",
    "pre_pr": "Run e_pre_pr (release ladder).",
    "production": "Run f_pr (production).",
    "mmpbsa": "Run g_mmpbsa.",
}

_config_opt = click.option("-c", "--config", "config_path", required=True,
                           type=click.Path(exists=True, dir_okay=False))
_workdir_opt = click.option("-w", "--workdir", "workdir", type=click.Path(), default=None)
_replica_opt = click.option("--replica", type=int, default=None,
                            help="Only this replica (1..replicas); default: all, one after another.")


def _stage_command(stage: str):
    @_config_opt
    @_workdir_opt
    @_replica_opt
    def cmd(config_path: str, workdir: Optional[str], replica: Optional[int]) -> None:
        cfg = _load(config_path)
        out = pipeline.run_replicas(cfg, _workdir(cfg, workdir), from_stage=stage,
                                    to_stage=stage, replica=replica)
        click.echo(json.dumps(out, indent=2, default=str))
    cmd.__doc__ = _STAGE_HELP[stage]
    return cli.command(name=stage)(cmd)


for _stage in pipeline.STAGES:
    _stage_command(_stage)


@cli.command()
@_config_opt
@_workdir_opt
@click.option("--from", "from_stage",
              type=click.Choice(pipeline.STAGES), default="prepare")
@click.option("--to", "to_stage",
              type=click.Choice(pipeline.STAGES), default="mmpbsa")
@click.option("--force", is_flag=True, help="Redo every stage from --from to --to even if outputs exist (a bare --force starts at prepare).")
@_replica_opt
def run(config_path: str, workdir: Optional[str], from_stage: str,
        to_stage: str, force: bool, replica: Optional[int]) -> None:
    """Run the full pipeline (or a subrange via --from/--to). Re-running the same
    command resumes at the first unfinished segment."""
    cfg = _load(config_path)
    out = pipeline.run_replicas(cfg, _workdir(cfg, workdir), from_stage=from_stage,
                                to_stage=to_stage, force=force, replica=replica)
    click.echo(json.dumps(out, indent=2, default=str))


@cli.command()
@_config_opt
@_workdir_opt
@_replica_opt
def gate(config_path: str, workdir: Optional[str], replica: Optional[int]) -> None:
    """Check finished equilibrations against the acceptance gate (exit 1 on REJECT)."""
    cfg = _load(config_path)
    out = pipeline.gate_replicas(cfg, _workdir(cfg, workdir), replica)
    click.echo(json.dumps(out, indent=2))
    sys.exit(0 if all(out.values()) else 1)


@cli.command()
@_config_opt
@_workdir_opt
@_replica_opt
def status(config_path: str, workdir: Optional[str], replica: Optional[int]) -> None:
    """Print, per replica, which stages finished (or were skipped)."""
    cfg = _load(config_path)
    s = pipeline.status_replicas(_workdir(cfg, workdir), cfg, replica)
    click.echo(json.dumps(s, indent=2))


@cli.command()
@click.option("-a", "--analysis", "analysis_path", required=True,
              type=click.Path(exists=True, dir_okay=False))
@click.option("-o", "--output", "output_path", required=True, type=click.Path())
def analyze(analysis_path: str, output_path: str) -> None:
    """Analyze explicit trajectory windows from an analysis YAML."""
    from .analysis import run_analysis
    result = run_analysis(Path(analysis_path), Path(output_path))
    click.echo(json.dumps(result, indent=2, default=str))


@cli.command()
@click.option("-a", "--analysis", "analysis_path", required=True,
              type=click.Path(exists=True, file_okay=False))
@click.option("-o", "--output", "output_path", required=True, type=click.Path())
@click.option("--method", type=click.Choice(["uniform", "cluster", "spread", "rmsd"]), required=True)
@click.option("--count", type=click.IntRange(min=1), required=True)
@click.option("--seed", type=int, required=True)
@click.option("--nac-only", is_flag=True, help="Select only native frames passing the configured NAC criteria.")
@click.option("--clustering", default=None,
              help="With --method rmsd: ID of the clustering entry whose representative frames are taken.")
@click.option("--observable", "observables", multiple=True,
              help="With --method spread: ID of an observable to cover; repeat for several.")
@click.option("--per-replica", is_flag=True, help="Select --count frames from every replica separately.")
@click.option("--closest-waters", type=click.IntRange(min=1), default=None,
              help="Add this many water molecules closest to --closest-to in each frame.")
@click.option("--closest-to", default=None, help="With --closest-waters: mask of the site atoms.")
@click.option("--water-mask", default=None, help="With --closest-waters: mask of the water residues.")
def sample(analysis_path: str, output_path: str, method: str, count: int,
           seed: int, nac_only: bool, clustering: Optional[str], observables: tuple,
           per_replica: bool, closest_waters: Optional[int], closest_to: Optional[str],
           water_mask: Optional[str]) -> None:
    """Select actual trajectory frames with provenance; never PCA-mode frames."""
    from .sampling import sample_snapshots
    result = sample_snapshots(Path(analysis_path), Path(output_path), method=method,
                              count=count, seed=seed, nac_only=nac_only, clustering=clustering,
                              observables=list(observables) or None, per_replica=per_replica,
                              closest_waters=closest_waters, closest_to=closest_to, water_mask=water_mask)
    click.echo(json.dumps(result, indent=2, default=str))


@cli.command()
@click.option("-a", "--analysis", "analysis_path", required=True,
              type=click.Path(exists=True, file_okay=False))
@click.option("-o", "--output", "output_path", required=True, type=click.Path())
@click.option("--snapshots", type=click.Path(exists=True, file_okay=False), default=None)
def report(analysis_path: str, output_path: str, snapshots: Optional[str]) -> None:
    """Generate a data-backed HTML report, editable Markdown and portable assets."""
    from .report import write_report
    result = write_report(Path(analysis_path), Path(output_path),
                          sampling_dir=Path(snapshots) if snapshots else None)
    click.echo(json.dumps(result, indent=2, default=str))


@cli.command()
@_config_opt
@_workdir_opt
@click.option("--site", "site_override", default=None,
              help="Override hpc.site. Short name (local/pbs/torque/slurm/uge) or path to a profile YAML.")
@click.option("--jobname", default="mdflow")
@click.option("--from", "from_stage", default=None,
              type=click.Choice(pipeline.STAGES))
@click.option("--to", "to_stage", default="mmpbsa",
              type=click.Choice(pipeline.STAGES), show_default=True)
@_replica_opt
@click.option("--dry-run", is_flag=True,
              help="Write the submit scripts but do not invoke qsub.")
def submit(config_path: str, workdir: Optional[str], site_override: Optional[str],
           jobname: str, from_stage: Optional[str], replica: Optional[int],
           to_stage: str, dry_run: bool) -> None:
    """Render one job script per replica for the chosen site and submit them.
    The replica jobs share a_top; the first to start builds it."""
    cfg = _load(config_path)
    if site_override:
        cfg["hpc"]["site"] = site_override
        cfg["hpc"]["site_file"] = None      # an explicit --site also wins over hpc.site_file
    cfg = merge_site_into_hpc(cfg)
    site = cfg["hpc_resolved"]
    wdir = _workdir(cfg, workdir)
    cfg_abs = Path(config_path).resolve()
    stages = from_stage or "all"
    # stages before input.start do not run, so their tools are not required of the job
    entry = pipeline.STAGES.index(cfgmod.entry_stage(cfg))
    skip = tuple(s for s in pipeline.STAGES[1:entry])
    from .render import atomic_write_text
    sched = site.get("scheduler", "local")
    rc = 0
    for rd in pipeline.replica_dirs(cfg, wdir, replica):
        r = int(rd.name[3:])
        name = f"{jobname}_r{r:02d}"
        script = render_submit_script(site, wdir, cfg_abs, jobname=name, stages=stages,
                                      replica=r, engine=cfg["md"].get("engine", "pmemd"),
                                      to_stage=to_stage,
                                      nonbonded=cfg["md"]["openmm"]["nonbonded"],
                                      skip=skip, build=not cfg["input"].get("parm7"),
                                      gate=cfg["md"]["gate"].get("enabled", True))
        out_path = wdir / f"submit_{name}.sh"
        atomic_write_text(out_path, script)
        out_path.chmod(0o755)
        click.echo(f"wrote {out_path}")
        if dry_run:
            continue
        cmd = [SUBMIT_COMMAND[sched], str(out_path)]
        click.echo("$ " + " ".join(cmd))
        res = subprocess.run(cmd, capture_output=True, text=True)
        sys.stdout.write(res.stdout)
        sys.stderr.write(res.stderr)
        rc = rc or res.returncode
    sys.exit(rc)


if __name__ == "__main__":
    cli()
