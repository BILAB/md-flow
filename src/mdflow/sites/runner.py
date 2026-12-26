"""PBS Pro / TORQUE / UGE / SLURM / local job-script renderer.

Generates a single submit script that loads modules, sources amber.sh,
activates conda, and invokes `mdflow run -c system.yaml`. Site-specific
identifiers (queue / select / walltime / amber path / conda env) come from
the merged site profile, never from hard-coded constants.
"""
from __future__ import annotations

import os
import re
import shlex
from pathlib import Path
from typing import Dict, List


_HEADERS = {
    "pbs": """#!/bin/bash
#PBS -N {jobname}
#PBS -q {queue}
#PBS -l {select_clause}
#PBS -l walltime={walltime}
#PBS -j oe
""",
    "torque": """#!/bin/bash
#PBS -N {jobname}
#PBS -q {queue}
#PBS -l {nodes_clause}
#PBS -l walltime={walltime}
#PBS -j oe
""",
    "uge": """#!/bin/bash
#$ -N {jobname}
#$ -cwd
#$ -l h_rt={walltime}
""",
    "slurm": """#!/bin/bash
#SBATCH --job-name={jobname}
#SBATCH --nodes=1
#SBATCH --ntasks={ncpus}
#SBATCH --time={walltime}
""",
    "local": "#!/bin/bash\n",
}

SCHEDULERS = tuple(_HEADERS)
SUBMIT_COMMAND = {"pbs": "qsub", "torque": "qsub", "uge": "qsub", "slurm": "sbatch", "local": "bash"}

_BODY = """{extra_directives}

set -eo pipefail
cd "{workdir}"

# guard against `set -u` x amber.sh interaction
export PERL5LIB="${{PERL5LIB-}}"
export PYTHONPATH="${{PYTHONPATH-}}"
export GMXLDLIB="${{GMXLDLIB-}}"
export LD_LIBRARY_PATH="${{LD_LIBRARY_PATH-}}"

{modules_block}
{amber_block}
{conda_block}
set -u

{extra_env_block}

# preflight: check what this run needs before burning walltime
{preflight}

export GMX={gmx_bin}
export MDFLOW_MPI_NP={mpi_np}
{cpu_export}

{run_command}
"""

_PMEMD_HINT = ("pmemd is distributed separately from AmberTools (free for non-commercial use, "
               "https://ambermd.org/GetAmber.php); set pmemd_sh in the site profile")


def _need(cmds: List[str], what: str) -> str:
    test = " || ".join(f"command -v {c} >/dev/null" for c in cmds)
    return f'{{ {test}; }} || {{ echo "ERROR: {what}" >&2; exit 1; }}'


def _stage_range(stages: str, to_stage: str) -> list[str]:
    from ..pipeline import STAGES
    first = "prepare" if stages in ("all", "", None) else stages
    if first not in STAGES or to_stage not in STAGES:
        raise ValueError("unknown pipeline stage")
    start, end = STAGES.index(first), STAGES.index(to_stage)
    if start > end:
        raise ValueError(f"start stage {first!r} follows end stage {to_stage!r}")
    return STAGES[start:end + 1]


def _preflight(site: Dict, stages: str, engine: str, to_stage: str = "mmpbsa",
               nonbonded: str = "openmm", skip: tuple = (), build: bool = True, gate: bool = True,
               join: bool = True) -> str:
    """Check the tools used by the requested inclusive stage range. `skip` names
    stages of the range that do not run (those before input.start, or without
    restraints); `build` is False when prepare only copies a system built elsewhere
    (input.parm7); `gate` is md.gate.enabled; `join` says whether the production
    has several segments. `pipeline.script_options` gives all four."""
    selected = set(_stage_range(stages, to_stage)) - set(skip)
    env = site.get("extra_env") or {}
    cpu = int(site.get("ngpus", 1)) == 0 or bool(env.get("MDFLOW_FORCE_CPU"))
    lines = []
    if "prepare" in selected and build:
        lines.append(_need([site.get("gromacs_bin") or "gmx"], "gmx not on PATH (needed by prepare)"))
        lines.append(_need(["tleap"], "tleap not on PATH (source AmberTools' amber.sh)"))
    if selected & {"minimize", "equilibrate"}:
        lines.append(_need(["ambpdb"], "ambpdb not on PATH (source AmberTools' amber.sh)"))
    # the gate measures c_eq again before the first later stage, also on a resume
    gated = gate and "equilibrate" not in skip and selected & {"equilibrate", "rest_pr", "pre_pr", "production"}
    if gated or (join and "production" in selected) or "mmpbsa" in selected:
        lines.append(_need(["cpptraj"], "cpptraj not on PATH (needed by the equilibration gate, the "
                                        "production join and MM/PBSA; source AmberTools' amber.sh)"))
    uses_md = bool(selected & {"minimize", "equilibrate", "rest_pr", "pre_pr", "production"})
    if not uses_md:
        pass
    elif engine == "openmm":
        lines.append('python -c "import openmm" 2>/dev/null || { echo "ERROR: OpenMM is not '
                     'importable (conda install -c conda-forge openmm)" >&2; exit 1; }')
        if nonbonded == "cupotential":
            lines.append('python -c "import nv_openmm_plugin" 2>/dev/null || { echo "ERROR: '
                         'nv_openmm_plugin is not importable (pip install nv-openmm-plugin)" >&2; exit 1; }')
    elif engine == "sander":
        lines.append(_need(["sander.MPI", "sander"], "sander not on PATH (source AmberTools' amber.sh)"))
    elif cpu:
        lines.append(_need(["pmemd.MPI"], f"pmemd.MPI not on PATH. {_PMEMD_HINT}"))
        lines.append(_need(["mpirun"], "mpirun not on PATH (needed by pmemd.MPI)"))
    else:
        if "minimize" in selected:
            lines.append(_need(["pmemd.MPI"], f"pmemd.MPI not on PATH (minimize runs on CPU). {_PMEMD_HINT}"))
            lines.append(_need(["mpirun"], "mpirun not on PATH (minimize runs pmemd.MPI)"))
        if selected & {"equilibrate", "rest_pr", "pre_pr", "production"}:
            lines.append(_need(["pmemd.cuda_SPFP", "pmemd.cuda"], f"no pmemd.cuda* on PATH. {_PMEMD_HINT}"))
    if "mmpbsa" in selected:
        lines.append(_need(["ante-MMPBSA.py"], "ante-MMPBSA.py not on PATH"))
        lines.append(_need(["MMPBSA.py.MPI", "MMPBSA.py"], "MMPBSA.py not on PATH (source AmberTools' amber.sh)"))
    return "\n".join(lines)


def _modules_block(modules: List[str]) -> str:
    if not modules:
        return ""
    out = ["source /etc/profile.d/modules.sh", "module purge"]
    for m in modules:
        out.append(f"module load {m}")
    return "\n".join(out)


def _amber_block(amber_sh: str | None, pmemd_sh: str | None = None) -> str:
    """Source AmberTools first, then (optionally) the separate pmemd install.

    Since AMBER 24, AmberTools and pmemd are distributed as separate trees;
    sourcing AmberTools first sets `$AMBERHOME` to the toolkit and then
    pmemd's `amber.sh` prepends its own bin to `$PATH` so `pmemd.cuda_*`
    binaries resolve from the pmemd tree."""
    if not amber_sh and not pmemd_sh:
        return "# (amber.sh sourcing skipped — assumed pre-loaded)"
    lines: List[str] = []
    if amber_sh:
        lines.append(f'source "{amber_sh}"')
    if pmemd_sh:
        lines.append(f'source "{pmemd_sh}"')
    return "\n".join(lines)


def _conda_block(conda_init: str | None, conda_env: str | None) -> str:
    if not conda_init or not conda_env:
        return "# (conda activation skipped)"
    conda_init = os.path.expanduser(conda_init)   # "~" does not expand inside the quotes below
    return (
        f'source "{conda_init}"\n'
        f'set +u\n'
        f'conda activate {conda_env}\n'
        f'set -u'
    )


def _extra_env_block(extra_env: Dict | None) -> str:
    """Render arbitrary `export K=V` lines from `extra_env: {K: V}`. Useful for
    LD_LIBRARY_PATH additions (e.g. cluster-local libnccl), CUDA_VISIBLE_DEVICES,
    MDFLOW_FORCE_CPU, etc."""
    if not extra_env:
        return ""
    out = []
    for k, v in extra_env.items():
        # use double quotes so $-expansion works (e.g. "$LD_LIBRARY_PATH" tail)
        out.append(f'export {k}="{v}"')
    return "\n".join(out)


_JOBNAME = re.compile(r"^[A-Za-z][A-Za-z0-9_.-]{0,62}$")


def render_submit_script(
    site: Dict,
    workdir: Path,
    config_path: Path,
    jobname: str = "mdflow",
    stages: str = "all",
    replica: int | None = None,
    engine: str = "pmemd",
    to_stage: str = "mmpbsa",
    nonbonded: str = "openmm",
    skip: tuple = (),
    build: bool = True,
    gate: bool = True,
    join: bool = True,
) -> str:
    """Render a submit script as a string. Caller writes it to disk."""
    _stage_range(stages, to_stage)
    scheduler = site.get("scheduler", "local")
    if scheduler not in _HEADERS:
        raise ValueError(f"scheduler {scheduler!r} is not supported; use one of {', '.join(SCHEDULERS)}")
    if not _JOBNAME.match(jobname):
        raise ValueError(f"job name {jobname!r} must start with a letter and use only letters, "
                         f"digits, '_', '.', '-' (at most 63 characters)")
    walltime = site.get("walltime") or "08:00:00"
    queue = site.get("queue") or "default"
    ngpus = site.get("ngpus", 1)
    ncpus = site.get("ncpus", 16)
    if ncpus < 1:
        raise ValueError("hpc.ncpus must be at least 1")
    if ngpus < 0:
        raise ValueError("hpc.ngpus must be 0 or more")
    mpi_np = site.get("mpi_np_minimize")
    if mpi_np is None:
        mpi_np = ncpus
    if not 1 <= mpi_np <= ncpus:
        raise ValueError(f"hpc.mpi_np_minimize must be between 1 and hpc.ncpus ({ncpus}). "
                         "Omit it to use all allocated CPUs.")
    node_select = (site.get("node_select") or "").strip()
    select_clause = (
        f"select=1:ncpus={ncpus}:ngpus={ngpus}"
        + (f":host={node_select}" if node_select else "")
    )
    nodes_clause = (f"nodes={node_select or 1}:ppn={ncpus}" + (f":gpus={ngpus}" if ngpus else ""))
    directives = list(site.get("extra_pbs_directives", []) or [])
    if scheduler == "slurm":
        if site.get("queue"):
            directives.insert(0, f"#SBATCH --partition={queue}")
        if ngpus:
            directives.insert(0, f"#SBATCH --gres=gpu:{ngpus}")
    if scheduler == "uge":
        uge = []
        if site.get("queue"):
            uge.append(f"#$ -q {queue}")
        if ngpus:
            gpu_resource = (site.get("uge_gpu_resource") or "").strip()
            # a profile may request the GPUs among its other resources, e.g. `gpu=1`
            requested = any("gpu" in r.split("=")[0].lower() and r.split("=")[1].strip() == str(ngpus)
                            for entry in site.get("uge_resources") or [] for r in entry.split(",") if "=" in r)
            if gpu_resource:
                uge.append(f"#$ -l {gpu_resource}={ngpus}")
            elif not requested:
                raise ValueError("Set hpc.uge_gpu_resource to the UGE GPU resource name, "
                                 "or set hpc.ngpus to 0.")
        if ncpus > 1:
            parallel_env = (site.get("uge_parallel_env") or "").strip()
            if not parallel_env:
                raise ValueError("Set hpc.uge_parallel_env to the UGE parallel environment name, "
                                 "or set hpc.ncpus to 1.")
            uge.append(f"#$ -pe {parallel_env} {ncpus}")
        directives = uge + [f"#$ -l {r}" for r in (site.get("uge_resources") or [])] + directives
    modules_block = _modules_block(site.get("modules", []) or [])
    amber_block = _amber_block(site.get("amber_sh"), site.get("pmemd_sh"))
    conda_block = _conda_block(site.get("conda_init"), site.get("conda_env"))
    extra_env_block = _extra_env_block(site.get("extra_env"))
    gmx_bin = site.get("gromacs_bin") or "gmx"

    cli = ("mdflow run -c " + shlex.quote(str(config_path))
           + " -w " + shlex.quote(str(workdir)))
    if stages and stages != "all":
        cli += " --from " + stages
    cli += " --to " + to_stage
    if replica is not None:
        cli += f" --replica {int(replica)}"

    fields = dict(
        jobname=jobname, queue=queue, walltime=walltime, ngpus=ngpus, ncpus=ncpus,
        select_clause=select_clause, nodes_clause=nodes_clause,
        extra_directives="\n".join(directives), modules_block=modules_block,
        amber_block=amber_block, conda_block=conda_block, extra_env_block=extra_env_block,
        preflight=_preflight(site, stages or "all", engine, to_stage, nonbonded, skip, build, gate, join),
        gmx_bin=gmx_bin, mpi_np=mpi_np, run_command=cli, workdir=str(workdir),
        # a site without GPUs runs pmemd.MPI, which is what the preflight checked
        cpu_export="export MDFLOW_FORCE_CPU=1" if ngpus == 0 else "",
    )
    return (_HEADERS[scheduler] + _BODY).format(**fields)
