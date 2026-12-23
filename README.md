# mdflow

English | [日本語](README.ja.md)

<img src="https://raw.githubusercontent.com/BILAB/mdflow/main/docs/figures/overview.svg" alt="mdflow run reads system.yaml and a structure (CIF or PDB), or a parm7 and rst7 built elsewhere. prepare builds the solvated, neutralized system once in a_top. For each of three independent replicas, mdflow then runs minimize, equilibrate, the equilibration gate, rest_pr (restraints at full strength, 50 ns), pre_pr (restraints released stepwise, about 10 ns), production (unrestrained, 200 ns) and mmpbsa; rest_pr and pre_pr run only when restraints are set, and the MD engine is pmemd, sander or OpenMM. mdflow analyze, mdflow sample and mdflow report then turn the production trajectories and analysis.yaml into analysis results, snapshots and report.html.">

**mdflow** runs **AMBER-force-field molecular dynamics** of an enzyme–substrate
complex, from one structure and one `system.yaml` to **MM/PBSA** binding energies,
trajectory analysis, native-frame snapshots and a reproducible report.
MD runs on pmemd, sander or OpenMM, optionally accelerated by NVIDIA cuPotential.
The Python package, the CLI and the agent skill are all called `mdflow`.

The bundled 1UBQ example uses CPU sander from the environment in
`conda-env.yml`. Run this command to check MD through production:

```bash
cd examples/1ubq_protein && mdflow run -c system.yaml --to production
```

For your own complex, use pmemd, the recommended engine for production runs:

```bash
mdflow init mysys                 # writes mysys/system.yaml
cp my_complex.cif mysys/complex.cif  # drop your structure
mdflow run -c mysys/system.yaml --to production  # MD for every replica
mdflow status -c mysys/system.yaml
```

`mdflow run` builds the system once and then runs the stages below for each of
3 independent replicas, each stage starting from the previous stage's final restart:

**prepare → minimize → equilibrate → rest_pr → pre_pr → production → mmpbsa**

| stage | directory | what it does | default length |
|---|---|---|---|
| `prepare` | `a_top/` | solvates and neutralizes the complex (tleap, `gmx genion`) once for all replicas | |
| `minimize` | `b_min/` | two-stage minimization | |
| `equilibrate` | `c_eq/` | NVT heating to 300 K, NPT with positional restraints stepped down, then the equilibration gate | 1 ns |
| `rest_pr` | `d_rest_pr/` | MD with the configured restraints at full strength | 50 ns |
| `pre_pr` | `e_pre_pr/` | release ladder: restraint force constants scaled from 1 to 0.01 | ~10 ns |
| `production` | `f_pr/` | unrestrained MD | 200 ns |
| `mmpbsa` | `g_mmpbsa/` | MM/PBSA (GB or PB) with per-residue and pairwise decomposition | |

`rest_pr` and `pre_pr` run only when restraints are configured.

## Features

- Start from a CIF or PDB structure, or from a `parm7` and `rst7` built elsewhere ([Systems built elsewhere](docs/imported_systems.md)).
- Hold distance and angle restraints at full strength through `rest_pr` and release them stepwise before unrestrained production ([Configuration](docs/configuration.md)).
- Check each equilibration against an acceptance gate, and resume an interrupted run with the same command ([Running the pipeline](docs/running.md)).
- Choose pmemd, sander or OpenMM, with optional NVIDIA cuPotential ([Engines and AMBER builds](docs/engines.md)).
- Submit one job per replica to local, PBS, TORQUE, Slurm or UGE ([HPC submission](docs/hpc.md)).
- Analyze trajectories, sample native frames and write an HTML report from an explicit `analysis.yaml` with atom masks, trajectory windows and chemistry-specific criteria ([Trajectory analysis and reports](docs/analysis.md)).
- Let AI agents run the workflow with the bundled skills and MCP server ([Agent skills](#agent-skills)).

All documentation pages are listed in [docs/index.md](docs/index.md).

## Installation

```bash
git clone https://github.com/BILAB/mdflow
cd mdflow
conda env create -n mdflow -f conda-env.yml   # AmberTools + GROMACS from conda-forge
conda activate mdflow
pip install -e '.[report]'  # plotting and HTML/Markdown reports; MCP is optional
```

`conda-env.yml` installs AmberTools (tleap, antechamber, cpptraj, sander,
MMPBSA.py) and GROMACS (`gmx`, used by `prepare` to place ions). pmemd, the
default MD engine, is installed separately from <https://ambermd.org/GetAmber.php>;
[Engines and AMBER builds](docs/engines.md) describes pmemd, sander and OpenMM.

The [`examples/`](examples/) directory holds an install-verification system
(`1ubq_protein/`, ubiquitin, protein only) and a protein–ligand workflow
(`trypsin_benzamidine/`, GAFF2 + ABCG2 ligand preparation).

## CLI subcommands

| subcommand | role |
|---|---|
| `init NAME` | write a starter `NAME/system.yaml` |
| `run` | run every stage, or a range with `--from` and `--to`; re-running resumes |
| `prepare`, `minimize`, `equilibrate`, `rest_pr`, `pre_pr`, `production`, `mmpbsa` | run one stage |
| `status` | show, per replica, which stages finished or were skipped |
| `gate` | check finished equilibrations against the gate |
| `submit` | write one job script per replica and submit it |
| `analyze`, `sample`, `report` | analyze trajectories, select native frames, write the report |

The MD subcommands take `-c system.yaml`. `analyze` takes `-a analysis.yaml -o DIR`,
and `sample` and `report` read that directory with `-a`.
`mdflow SUBCOMMAND --help` lists the options.

## Agent skills

`skills/` holds the `mdflow` skill and the supporting `mdflow-parameters`
bundle for ligands, cofactors and modified residues that tleap does not know.
Copy both into `~/.claude/skills/` for Claude Code or `~/.agents/skills/` for
Codex. Structure prediction and docking belong to the separate `pairzyme`
skill. [Agent skills and MCP](docs/agents.md) describes the MCP server and the
files in each bundle.

## License

MIT (see `LICENSE`). AMBER itself is licensed separately by the AMBER
consortium — this package only orchestrates AMBER binaries you have
legitimate access to.

## Citation

If you publish results obtained with this pipeline, cite at minimum:

- Miller III, B. R.; McGee, T. D.; Swails, J. M.; Homeyer, N.; Gohlke, H.;
  Roitberg, A. E. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER Reference Manual — <https://ambermd.org/Manuals.php>
