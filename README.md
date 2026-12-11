# md-flow

English | [日本語](README.ja.md)

AMBER-force-field molecular dynamics for enzyme–substrate complexes (run with
pmemd, sander or OpenMM, optionally accelerated by NVIDIA cuPotential), with trajectory
analysis, MM/PBSA, native-frame snapshot sampling, and reproducible reports.
The public agent skill is **md-flow**; the Python package and CLI are `mdflow`.
Structure prediction and docking belong to the separate **enzy-rx-pair** skill.
MD uses `system.yaml`; analysis uses an explicit `analysis.yaml` with atom masks,
trajectory windows, and chemistry-specific criteria.

<img src="https://raw.githubusercontent.com/BILAB/md-flow/main/docs/figures/overview.svg" alt="mdflow run reads system.yaml and a structure (CIF or PDB), or a parm7 and rst7 built elsewhere. prepare builds the solvated, neutralized system once in a_top. For each of three independent replicas, mdflow then runs minimize, equilibrate, the equilibration gate, rest_pr (restraints at full strength, 50 ns), pre_pr (restraints released stepwise, about 10 ns), production (unrestrained, 200 ns) and mmpbsa; rest_pr and pre_pr run only when restraints are set, and the MD engine is pmemd, sander or OpenMM. mdflow analyze, mdflow sample and mdflow report then turn the production trajectories and analysis.yaml into analysis results, snapshots and report.html.">

## install

```bash
git clone https://github.com/BILAB/md-flow
cd md-flow
conda env create -n mdflow -f conda-env.yml   # AmberTools + GROMACS from conda-forge
conda activate mdflow
pip install -e '.[report]'  # plotting and HTML/Markdown reports; MCP is optional
```

`conda-env.yml` installs AmberTools (tleap, antechamber, cpptraj, sander,
MMPBSA.py) and GROMACS (`gmx`, used by `prepare` to place ions).

The MD engine can be pmemd, sander or OpenMM. pmemd is free for non-commercial
use; sander and OpenMM are free and open source. To use pmemd, the default
engine, install it from <https://ambermd.org/GetAmber.php> and source its
`amber.sh`. If `md.engine` is not set and pmemd is missing, mdflow stops and
says so. `md.engine: sander` runs AmberTools' `sander` on CPU instead, but it is
slow and not recommended except for tests and small systems.

[Engines and AMBER builds](docs/engines.md) describes OpenMM, AmberTools with MPI
and the choice of AMBER versions.

## quickstart

```bash
mdflow init mysys                 # writes mysys/system.yaml
cp my_complex.cif mysys/complex.cif  # drop your structure
mdflow run -c mysys/system.yaml --to production  # MD for every replica
mdflow status -c mysys/system.yaml
```

The default protocol is minimize → equilibrate → rest_pr (50 ns at full
restraint strength) → pre_pr (release ladder, ~10 ns) → production (200 ns,
unrestrained), for 3 independent replicas built from one topology. rest_pr and
pre_pr run only when restraints are configured. Each stage starts from the
previous stage's final restart.

[Running the pipeline](docs/running.md) describes the stages, their output
directories, the equilibration gate, resuming and watching a run.

For a working starting point, see [`examples/`](examples/) — both an
install-verification system (`1ubq_protein/`, ubiquitin / protein-only)
and a real protein–ligand workflow (`trypsin_benzamidine/`, GAFF2 +
ABCG2 ligand prep) ship with the package.

## config minimum

```yaml
input: { pdb: complex.cif }
forcefield: { protein: ff19SB, water: opc, general: gaff2 }
mmpbsa:
  receptor_chains: [A]
  ligand_chains: [B]
  method: gb             # or pb (Poisson-Boltzmann; settings under mmpbsa.pb)
hpc: { site: local }     # or pbs / torque / slurm / uge / path to your own profile YAML
```

[Configuration](docs/configuration.md) describes the other settings.

## documentation

| page | content |
|---|---|
| [Running the pipeline](docs/running.md) | stages and output directories, equilibration gate, resuming, watching a run |
| [Configuration](docs/configuration.md) | water models, input structure, restraints, equilibration options, defaults |
| [Systems built elsewhere](docs/imported_systems.md) | `input.parm7` and `input.rst7`, the start stage, velocities |
| [Engines and AMBER builds](docs/engines.md) | OpenMM and cuPotential, AmberTools with MPI, AMBER versions, engine selection |
| [HPC submission](docs/hpc.md) | site profiles, `mdflow submit` |
| [Trajectory analysis and reports](docs/analysis.md) | `analysis.yaml`, `mdflow analyze`, `mdflow sample`, `mdflow report` |
| [Scope and known limits](docs/scope_and_limits.md) | supported force fields, other stacks, what can stop or mislead a run |
| [Agent skills and MCP](docs/agents.md) | MCP server, the `md-flow` and `mdflow-parameters` skills |
| [Validation scope](benchmark.md) | systems, models and tests of the release validation |
| [Validation record](docs/validation.md) | what was run on which engine, platform and version, and the results |

## license

MIT (see `LICENSE`). AMBER itself is licensed separately by the AMBER
consortium — this package only orchestrates AMBER binaries you have
legitimate access to.

## citation

If you publish results obtained with this pipeline, cite at minimum:

- Miller III, B. R.; McGee, T. D.; Swails, J. M.; Homeyer, N.; Gohlke, H.;
  Roitberg, A. E. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER Reference Manual — <https://ambermd.org/Manuals.php>
