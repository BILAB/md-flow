# md-flow

English | [日本語](README.ja.md)

AMBER-force-field molecular dynamics for enzyme–substrate complexes (run with
pmemd, sander or OpenMM, optionally accelerated by NVIDIA cuPotential), with trajectory
analysis, MM/PBSA, native-frame snapshot sampling, and reproducible reports.
The public agent skill is **md-flow**; the Python package and CLI are `mdflow`.
Structure prediction and docking belong to the separate **enzy-rx-pair** skill.
MD uses `system.yaml`; analysis uses an explicit `analysis.yaml` with atom masks,
trajectory windows, and chemistry-specific criteria.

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

**OpenMM** runs the same stages with `md.engine: openmm` (see
[engine selection](#engine-selection) and `skills/md-flow/engines.md`):

```bash
conda install -c conda-forge openmm       # or: pip install -e '.[openmm]'
python -m openmm.testInstallation         # on the GPU node: is the CUDA platform usable?
pip install nv-openmm-plugin              # optional: NVIDIA cuPotential (Linux, Python 3.12, OpenMM 8.4)
```

conda-forge builds AmberTools without MPI, so MM/PBSA runs the serial
`MMPBSA.py` by default. An AmberTools build with `MMPBSA.py.MPI` (and `mpirun`)
earlier on `PATH`, such as a cluster install, is used instead:

```bash
source /path/to/ambertools/amber.sh   # optional: AmberTools with MMPBSA.py.MPI
source /path/to/pmemd/amber.sh        # pmemd, pmemd.cuda_SPFP, pmemd.MPI
export GMX=/path/to/gromacs/bin/gmx   # optional: another gmx
```

### picking AMBER versions

- **Use the newest AmberTools and pmemd available** in your environment.
  pmemd follows a 2-year release cadence (AmberTools 25 + pmemd 24,
  AmberTools 26 + pmemd 26, …). If `pmemd 26` (or newer) is on your cluster,
  use that — it is the cleanest path. AmberTools 24 ships a `parmed` that
  breaks under numpy 2.x; AmberTools 25 fixes this and ships `mpi4py`
  inside `<AMBERHOME>/miniconda/`.
- **Blackwell GPUs (compute capability 12.0)** need a pmemd built with `sm_120`
  kernels (CUDA ≥ 12.8; how to check is under "engine selection" below). Three options:
  1. **Use the newest available pmemd** (pmemd 26+ ships Blackwell kernels).
  2. **Rebuild pmemd from source** using your cluster's AMBER source tree (or
     <https://ambermd.org/GetAmber.php>) with
     `-DCMAKE_CUDA_ARCHITECTURES="80;86;89;90;120-real"` against CUDA ≥ 12.8
     and driver ≥ 565. Validate against a short CPU trajectory before
     trusting paper-grade numbers; pmemd is non-free under the AMBER
     consortium license, so do not redistribute the rebuilt binary.
  3. **Run on a CC 8.x / 9.x GPU** (Ampere / Ada Lovelace / Hopper) with the
     stock pmemd build, or set `MDFLOW_FORCE_CPU=1` for short test runs.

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

**Equilibration gate.** Before rest_pr, pre_pr, and production, the finished
equilibration is checked from its own files: the positional-restraint mask that
was used, the final temperature (within 15 K of `temp_final`), the solute CA RMSD
from the minimized structure (< 2 Å), the net charge, that every restraint was
written and traced, and that at least 50 frames were saved over the NPT stages. If one criterion
fails, the run stops; `c_eq/gate.json` lists every criterion. Change the bounds under `md.gate` (keys
in `defaults.py`), re-check with `mdflow gate -c system.yaml`, or set
`md.gate.enabled: false`.

**Resuming.** MD stages require completed native output and a restart;
production also checks the final step, trajectory atom/frame counts, finite
coordinates and native time sequence. Re-running the same command continues
at the first unfinished segment. Reuse requires matching rendered inputs and
restraints, plus recorded topology and predecessor-restart hashes that match
the current files. Missing provenance or a mismatch stops with a stage-specific
rerun instruction. Stages before `--from` must be finished and pass the same
hash check; their inputs are compared only when the stage itself is run.
Use `mdflow run -c system.yaml --from STAGE --to STAGE --force` to redo one stage; a bare
`--force` redoes every stage from prepare for every replica. Forced runs save
old outputs separately and leave an incomplete marker until successful
completion, so an interrupted run cannot silently reuse old later segments.

**Watching a run.** Each run directory (`repNN/`, and the work directory for `prepare`)
holds two files that a monitor can read without parsing pmemd output. `run.log`
has one JSON object appended per line: `ts`, `event`, `stage`, `segment`, and the fields of
the event (`pipeline_start`, `stage_start`, `segment_start`, `segment_done`,
`stage_done`, `stage_skipped`, `gate`, `failed`, `interrupted`, `pipeline_done`). `status.json` is
rewritten at every change: `state` (`running`, `failed`, or `done`), `stage`, `segment`,
`updated`, `host`, `pid`, and, for a failure, `error` (its type and message). A replica
that fails shows in its own directory's files only, so
`jq -r '[input_filename, .state, .stage, .segment] | @tsv' rep*/status.json` lists every
replica at once; a rejected gate is `stage: gate` with the criteria and their reasons in
`run.log`. A run killed from outside (walltime, node loss) cannot write `failed`: its
`status.json` says `running` with an old `updated` and no process `pid` on `host`.
mdflow makes no control decisions based on these files, and failing to write them only emits a warning.

For a working starting point, see [`examples/`](examples/) — both an
install-verification system (`1ubq_protein/`, ubiquitin / protein-only)
and a real protein–ligand workflow (`trypsin_benzamidine/`, GAFF2 +
ABCG2 ligand prep) ship with the package.

## file layout

```
mysys/
├── system.yaml              # config (input, force field, MD, MMPBSA, HPC)
├── complex.cif              # your structure
├── a_top/                   # tleap solvate + ions (shared by all replicas)
├── rep01/ … rep03/          # one directory per replica
│   ├── b_min/               # 2-stage minimization
│   ├── c_eq/                # NVT heat + descending positional-restraint NPT
│   ├── d_rest_pr/           # restraints at full strength, no positional restraints
│   ├── e_pre_pr/            # release ladder (restraint force constants scaled down)
│   ├── f_pr/                # production MD, segments md1..mdN joined into md.nc
│   └── g_mmpbsa/            # ante-MMPBSA + per-residue + pairwise decomp
└── submit_mdflow_r01.sh …   # one submit script per replica (mdflow submit)
```

Every MD stage directory has a `run_record.jsonl`: per segment, the engine and
its arguments, the seed pmemd used, and the SHA-256 hashes of the input, topology,
starting coordinates, and restraint files. Set `md.seed` for fixed per-segment
seeds (replica, stage, and segment each get their own); otherwise pmemd draws one.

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

A `forcefield.water` other than `opc` also needs `water_box`, `water_frcmod`, and
`ions_frcmod` (TIP3P: `TIP3PBOX`, `frcmod.tip3p`, `frcmod.ionsjc_tip3p`); mdflow stops at
load time otherwise, since the box and the ion parameters would still be OPC's.

### solute structure in `input.pdb`

`prepare` copies `input.pdb` to `a_top/complex.cif`, and the `equilibrate` stage
sizes its positional-restraint mask from that file as
`:1-{n_solute_residues} & !@H=`. The count comes from
`pdb.solute_residue_count()`, which skips water and the salt ions (`Na+`, `Cl-`,
`K+`; the residue names are in `defaults.py`), so crystal waters carried in the
input do **not** end up restrained, while other ions such as Mg²⁺ count as
solute. The mask needs the solute residues first in the topology: tleap moves
the water behind them but keeps the input order of everything else. A salt ion
(`NA`, `CL`, `K`) listed before a ligand in the input would therefore sit inside
the mask and push the ligand out of it, so `equilibrate` stops with an error
naming that residue; list such ions after the ligand, or drop them.

Check it once per system — the stage prints the mask it derived, `c_eq/md1.in`
records what was used, and the equilibration gate compares the two:

```console
$ grep restraintmask rep01/c_eq/md1.in
  ntr=1, restraintmask=':1-234 & !@H=', restraint_wt=10.0,
```

### system built elsewhere: `input.parm7` and `input.rst7`

mdflow also runs a system that another tool built. Give its AMBER topology and
coordinates as `input.parm7` and `input.rst7` in place of `input.pdb`:

```yaml
input:
  parm7: built/system.parm7
  rst7: built/system.rst7     # or one file per replica: [a.rst7, b.rst7, c.rst7]
mmpbsa:
  ligand_mask: ":311"         # AMBER mask of the ligand residues; the rest of the solute is the receptor
```

The system must be solvated and neutral and use an AMBER force field. Examples
are a system from your own tleap script and one with inter-residue bonds other
than disulfides, which `prepare` does not build ([known limits](#known-limits)).
`prepare` checks the files and copies them unchanged to `a_top/complex.parm7`
and `a_top/complex.rst7` (`a_top/complex.repNN.rst7` for a list with one file
per replica), and the later stages run as they do on a system that mdflow built. The check stops on a topology in CHARMM (chamber) or AMOEBA
format, on coordinates whose atom count differs from the topology's, on
coordinates without a periodic box, and on a net charge whose absolute value is
0.001 e or more. `forcefield` and `solvent` have no effect on a finished
topology, so setting either of them together with `input.parm7` is an error.

`input.start` names the stage that starts from the given coordinates. mdflow
runs `prepare` and then that stage; the stages between them do not run, and
`mdflow status` shows them as skipped.

| `input.start` | coordinates | stages that run after `prepare` |
|---|---|---|
| `minimize` (default) | the system as built | all |
| `equilibrate` | a minimized structure | equilibration onward. The gate measures the solute CA RMSD from these coordinates |
| `rest_pr`, `pre_pr`, `production` | the restart of an equilibrated run, with or without velocities | that stage onward, without the equilibration gate |
| `mmpbsa` | `input.trajectory` (NetCDF) in place of `input.rst7` | MM/PBSA on that trajectory |

With `minimize` or `equilibrate`, the solute residues must come first in the
topology, because the positional-restraint mask is
`:1-{n_solute_residues} & !@H=` as above. The count is every residue of the
topology that is neither water nor one of those salt ions, and `prepare` stops
if water or a salt ion precedes a solute residue.

With `rest_pr`, `pre_pr` or `production`, a restart that holds velocities is
continued from those velocities. A file without velocities gets new ones, drawn
for each replica at the temperature of that stage. With
`input.coordinates_only: true`, mdflow treats a restart that holds velocities
the same way: it reads only the coordinates and the box, as `ntx=1` with
`irest=0` does in AMBER.

A list in `input.rst7` or `input.trajectory` has one file per replica, in the
order of the replicas, and mdflow stops unless its length equals the value of
the top-level `replicas` key (3 by default). A single file is used for every
replica. With `rest_pr`, `pre_pr` or `production`, a single restart that holds
velocities would start every replica from the same coordinates and velocities,
so mdflow stops when `replicas` is 2 or more. In that case, give a list, set
`input.coordinates_only: true` or set `replicas: 1`. With a single trajectory,
set `replicas: 1`.

A parm7 carries no chain IDs. `mmpbsa.ligand_mask` therefore takes the place of
`receptor_chains` and `ligand_chains`, and restraint atoms are written without a
chain prefix (`":311@C1"`), with the residue numbers of the topology. With
`input.rst7`, `prepare` also writes `a_top/complex.pdb`, in which these numbers
can be looked up.

### restraints: two atoms give a distance, three give an angle

```yaml
restraints:
  distance:
    - atoms: [":11@OG", ":234@PG"]          # 2 atoms -> distance, Angstrom
      r1: 0.0
      r2: 0.5
      r3: 3.3
      r4: 8.0
      k: 10.0                               # kcal/mol/A^2
      comment: forming bond
    - atoms: [":453@O44", ":453@C66", ":453@CAH"]   # 3 atoms -> ANGLE about the middle one
      r1: 0.0                               # r1..r4 in DEGREES
      r2: 85.0
      r3: 135.0
      r4: 180.0
      k: 100.0                              # kcal/mol/rad^2  (AMBER uses k*dtheta^2, no 1/2)
      comment: Buergi-Dunitz window
```

Both forms go into the same `disang.rst` and are applied by `minimize`,
`equilibrate`, `rest_pr`, and `pre_pr` (and by `production` with
`md.production.restraints: true`).

**Do not encode an angle as a 1–3 distance.** The law-of-cosines conversion has to
assume fixed lengths for the two angle-defining legs, so the angle window drifts with the
distance being sampled: an 85–135° window converted at r = 3.6 Å (with a 1.239 Å
C=O) becomes 94–156° at r = 3.40 Å and 78–123° at r = 3.76 Å. It also leaves
an escape route — holding the angle at 75° and letting r grow to 3.83 Å
satisfies the 1–3 floor equally well — so tightening the surrogate drives the
*distance* out instead of fixing the angle.

### equilibration options worth knowing

| key (under `md.equilibrate`) | default | reason to change it |
|---|---|---|
| `keep_trajectories` | `true` | `false` deletes `c_eq/md*.nc` after the stage. Keep them to inspect the equilibration or to re-measure a restrained coordinate afterwards. |
| `ntwx` | 5000 | 10 ps/frame, about 100 frames over the default 1 ns equilibration. |
| `dumpfreq` | `ntwx` | Steps between restraint-trace records (`<segment>_dist.dat`). AMBER writes the `DUMPAVE` file **only** when a `DUMPFREQ` weight change is present, so this is what makes the restraint trace exist. |

## scope: AMBER force fields only

This package targets the **AMBER force-field family** (`ff19SB` for protein,
`GAFF2` / ABCG2 by default for ligand, `OPC` water) driven by `pmemd`, `sander`
or OpenMM and analyzed with `MMPBSA.py`. GROMACS and CHARMM are intentionally not
wrapped as alternative MD engines — MM/PBSA is canonically AMBER-native and
adding an engine that needs its own inputs would double the template /
restraint / topology surface for marginal gain. A system that another tool built
in an AMBER force field is given as [`input.parm7`](#system-built-elsewhere-inputparm7-and-inputrst7).

RESP and AM1-BCC remain available when requested. Use GAFF2/RESP, or the
documented GAFF/AM1-BCC combination with `forcefield.general: gaff`; keep
each model's charges, typing, and bonded parameters together. PySCF can supply
the HF/ESP calculation for RESP, followed by AmberTools `resp`; matching the
surface grid and validating its export are required before claiming backend
equivalence. See `skills/md-flow/forcefield_setup.md` for the preparation routes.

If you need a different stack:

- **CHARMM36m force field** (membrane / lipid / glycan systems) or
  **free-form OpenMM scripting**: use OpenMM directly.
  OpenMM reads AMBER `parm7` and CHARMM `psf` through the same API, so the
  `a_top` stage output of this package is reusable as input. (`md.engine: openmm`
  runs mdflow's own stages with OpenMM.)
- **GROMACS-driven MD with subsequent MM/PBSA**: use
  [`gmx_MMPBSA`](https://pypi.org/project/gmx-MMPBSA/), which is purpose-built
  for that pipeline.

The `a_top` stage of this package (CIF/PDB → solvated, neutralized AMBER
`parm7` + `rst7`) is the most reusable component if you only want our
topology prep but a different MD engine downstream:

```bash
mdflow run -c system.yaml --to prepare     # a_top/complex.parm7 + complex.rst7 only
mdflow run -c system.yaml --to equilibrate # also repNN/c_eq/md8.rst7 (last eq stage)
```

Both are plain AMBER files that any tool reading `parm7`/`rst7` takes as is.

## empirical validation

The current enzyme evaluation uses three systems, three independent replicas
per system, and 10 ns unrestrained production per replica. See
[benchmark.md](benchmark.md) for completed stages, models, tests and limits.
The trypsin input carries six disulfide annotations, which `prepare` turns into
S–S bonds (see known limits below). Validate the actual system, force-field
combination and protocol used for scientific conclusions.

### engine selection

`equilibrate`, `rest_pr`, `pre_pr`, and `production` share `equilibrate._engine()`:

| condition | invocation |
|---|---|
| `md.engine: sander` | `mpirun -np $MDFLOW_MPI_NP sander.MPI` if `MDFLOW_MPI_NP` is set and `sander.MPI` and `mpirun` are on PATH, else `sander` |
| `MDFLOW_FORCE_CPU` set, `MDFLOW_MPI_NP` set, `pmemd.MPI` and `mpirun` on PATH | `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` |
| `MDFLOW_FORCE_CPU` set, otherwise | `pmemd` (serial — usually not what you want) |
| otherwise | `pmemd.cuda_SPFP`, else `pmemd.cuda` |

`md.engine: openmm` runs every stage, minimization included, with
`python -m mdflow.openmm_engine`, which takes pmemd's command line, reads the same
`.in` / `disang.rst` files and writes pmemd-shaped `.out`, NetCDF trajectories and
`rst7` restarts, so resume, provenance, the gate and analysis are unchanged.
`md.openmm` picks the platform (`auto`: CUDA, then OpenCL, then CPU), precision,
GPU and the nonbonded implementation (`openmm` or NVIDIA `cupotential`). What maps
to what, the differences from pmemd, and cuPotential's requirements are in
[`skills/md-flow/engines.md`](skills/md-flow/engines.md).

A missing binary is an error (for pmemd, one that says where to get it).
`minimize` runs `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` on CPU (`sander.MPI`, or
`sander` without MPI, with `md.engine: sander`). A site profile with `ngpus: 0`
exports `MDFLOW_FORCE_CPU=1` in the submit script.

A CUDA build only runs on the architectures its kernels were compiled for. A
build made with CUDA 12.4 has no `sm_120`, so it aborts on a Blackwell-class
(CC 12.0) card with `no kernel image is available`; a CUDA 12.8 build carries
`sm_120` but needs a newer glibc and its own CUDA 12.8 math libraries on
`LD_LIBRARY_PATH`. Check `strings $(command -v pmemd.cuda_SPFP) | grep -o sm_[0-9]*`
against the target node's `nvidia-smi --query-gpu=compute_cap`, and verify with
`ldd` that nothing is unresolved before queueing a long run.

## known limits

What can still stop or mislead a run, and what to do about it.

- **The gate follows the output cadence.** The restraint-trace check needs every eq stage to
  run at least `ntwx` steps (the first trace row is written at step `ntwx`), and the 50-frame
  check fails for `ntwx` above about 7000 with the default ladder (5000 saves 80 frames). Short test runs set
  `md.gate.enabled: false`.
- **The gate is judged again on every resume,** from `c_eq/md*.nc` and cpptraj; a run whose eq
  trajectories were deleted stops there (disable the gate for that resume). The end
  temperature is one sample, so a system of a few thousand atoms may fail it by chance; the
  solute CA RMSD limit (2 Å) compares the final equilibration structure with the minimized one.
- **Changing only a restraint's `comment`** changes `disang.rst`, so finished stages refuse to resume.
- **Disulfides are bonded only when the input declares them** (PDB `SSBOND`, mmCIF
  `struct_conn` `disulf`): `prepare` renames those Cys to `CYX`, writes a tleap `bond` for
  each pair and stops unless the final topology has exactly that many S–S bonds, each at
  most 2.5 Å. An undeclared disulfide stays two free Cys. Other inter-residue bonds
  (PDB `LINK`, mmCIF `covale`, inter-residue `CONECT`) are rejected: use a separately
  prepared, bond-validated AMBER topology for those inputs and give it as
  `input.parm7`. A metal LINK must be resolved explicitly; an mmCIF
  metal-coordination annotation is not a covalent bond.
- **An interrupted `--force` rerun** (a stage, or `prepare`) must be redone with `--force`
  before resuming. Before changing outputs, mdflow writes `.recompute_incomplete.json` and
  archives previous stage artifacts and logs under that stage's `.previous/run-*/`.
  The marker blocks reuse, including prerequisites before `--from`, until all native outputs
  and any production concatenation pass validation. Each reused segment must have a latest
  `run_record.jsonl` entry matching the current topology and predecessor restart hashes;
  missing or changed proof stops with a stage-specific forced-rerun command.
  A `prepare` killed with SIGKILL leaves
  `a_top/.prepare.lock`; the next run waits 2 h, then reports the lock path.
- **Spaces or shell characters** (`$(`) in the work directory, the gmx path, or a custom file
  name break the submit script, the cpptraj input, and LEaP.
- **`solvent.ion_pos` / `ion_neg` other than Na⁺/Cl⁻** are not renamed or
  masked like those default ions.
- **`mdflow submit` with `site: local`** runs the whole pipeline inside the call and prints at
  the end; UGE's `-pe` goes through `extra_pbs_directives`; a profile's `mpi_np_minimize: 16`
  stays when `hpc.ncpus` is lowered.
- **Each equilibration stage restrains positions to the structure it starts from,** not to
  the minimized one.

## HPC submit

Bundled site profiles (`local`, `pbs`, `torque`, `slurm`, `uge`) live under
`src/mdflow/sites/` and contain only generic placeholders. Cluster-specific
values (queue name, AMBER path, conda env, node selector) MUST be filled in a
profile you keep outside this package, then referenced from `system.yaml`:

```yaml
hpc:
  site_file: ~/site_profiles/our_cluster.yaml
```

```bash
mdflow submit -c system.yaml --site pbs --jobname myrun --dry-run  # writes the script only
mdflow submit -c system.yaml --site pbs --jobname myrun            # writes + qsubs
```

`submit` writes one script per replica (`submit_<jobname>_rNN.sh`, each running
`mdflow run ... --replica N`) and submits them; the first replica job to start
builds `a_top/` while the others wait for it. It supports
`--site {local,pbs,torque,slurm,uge,<path>}`, `--jobname`, `--from <stage>`, `--to <stage>`, `--replica N`, and
`--dry-run`. A job that hits its walltime is resumed by resubmitting the same
script. After submission, poll the queue rather than tailing output files:

```bash
while qstat -u $USER | grep -q '<jobid>'; do sleep 60; done
```

## MCP

Install the optional `mcp` extra (`pip install -e '.[mcp]'`),
then register the stdio server with Claude Code:

```bash
claude mcp add mdflow -- mdflow-mcp
```

Claude Code can then call `prepare`, `run`, `render_submit_script`, `status`,
and per-stage tools. See [`skills/md-flow/mcp_usage.md`](skills/md-flow/mcp_usage.md)
for the full tool list and input schemas.

## skills

`skills/` holds `md-flow` and the supporting `mdflow-parameters` bundle. The
same Markdown resources work with Claude Code, Codex, and Antigravity. Keep both
bundles together so that parameter references resolve.

For Claude Code, copy the bundles or load this repository as a local plugin:

```bash
cp -r skills/* ~/.claude/skills/
claude --plugin-dir /absolute/path/to/md-flow
```

For Codex, copy both bundles into `~/.agents/skills/` or import the repository's
`.codex-plugin/plugin.json` through a supported plugin import. Antigravity uses
`.antigravity-plugin/plugin.json`; `agy plugin validate --strict .` checks it.

`skills/md-flow/` ships:

| file | scope |
| --- | --- |
| `SKILL.md` | scope, scientific choices, execution, and result interpretation |
| `prepare_system.md` | a_top: tleap + gmx, input requirements, systems built elsewhere |
| `forcefield_setup.md` | GAFF2 + ABCG2 default / optional RESP and AM1-BCC / HF–ESP backend requirements / community prep DBs |
| `run_md.md` | b_min through f_pr; rest_pr / pre_pr; replicas; resuming; GPU preflight; verification |
| `engines.md` | pmemd, sander, OpenMM and cuPotential: what each runs, input mapping, differences, requirements |
| `distance_restraints.md` | NMR `disang.rst` generator, angle restraints |
| `restraint_recipes.md` | what to restrain for each reaction type; NAC criteria are not restraint targets |
| `run_mmpbsa.md` | GB or PB / decomp / strip masks |
| `pitfalls.md` | symptom → cause → fix for builds, restraints, audits, cpptraj analysis |
| `mcp_usage.md` | MCP server install + tool list |
| `analysis.md` | RMSD/RMSF/PCA/NAC, optional measurements, RMSD clustering, NAC statistics, joint distributions, error estimates, native-frame sampling, provenance, and reports |
| `methods_and_defaults.md` | primary references for the models, default values and their rationale |
| `assets/report-template.md` | editable writing template for methods, results, interpretation, and limits |
| `assets/report-template.html` | standalone report template with the same layout, typography, tables, and light/dark colors as the generated report |

## trajectory analysis and reports

Use [the analysis reference](skills/md-flow/analysis.md) to write `analysis.yaml`
from the actual topology and trajectories. The frame windows and atom selections
are explicit; there are no universal NAC thresholds. Fit before RMSF and use
one common PCA basis for replica comparisons. Measure substrate pose after the
protein fit, and count natural NAC occurrence only in unrestrained production.

`analysis.yaml` can also request dihedral angles, distances between group
centers, the shortest of several distances, hydrogen-bond occupancies with water
bridges, water counts around a site, radius of gyration, surface area, contacts,
secondary structure, displacement correlations, and the temperature, density and
energy series of the MD outputs. Averages come with a standard error within each
replica that accounts for correlated frames, and with the mean and standard error
across replicas.

For mechanism studies, `analysis.yaml` can request RMSD clustering of the
frames with a representative frame for each cluster, and the joint distribution
of two observables with the NAC criteria drawn on it. For the NAC it can apply
alternative definitions next to the main one and report the fraction over the
pooled replicas with a block-bootstrap interval, the free energy −RT ln p and
the visits to the NAC. `mdflow sample` can take the cluster representatives,
frames spread over chosen observables or a fixed number of frames from each
replica, and can add the waters closest to a site in each frame.

```bash
mdflow analyze -a analysis.yaml -o analysis
mdflow sample -a analysis -o snapshots --method uniform --count 5 --seed 17
mdflow sample -a analysis -o nac_snapshots --method cluster --count 5 --seed 17 --nac-only
mdflow report -a analysis -o report.html --snapshots snapshots
```

Analysis and sampling use cpptraj and the package's numerical dependencies.
Reporting requires the optional `report` extra. Output paths must not already
exist, to protect existing results. The report shares data with editable Markdown, records failed
or excluded inputs, and preserves source information for each sampled frame.
MM/PBSA is executed separately by `mdflow mmpbsa`; analysis can incorporate its
existing outputs, including the energy terms and the per-residue decomposition,
with explicit method, partition, and entropy information.

## non-standard parameters

`skills/mdflow-parameters/` is the procedure for a ligand, cofactor, or modified
residue that tleap does not know:

| file | scope |
| --- | --- |
| `SKILL.md` | complete provenance and a compatible assembled model, the procedure, the tools it assumes |
| `references/single_provenance.md` | GAFF2 coverage check, published sets, detecting a fabricated set |
| `references/seed.md` | protonation state, conformers, stereochemistry |
| `references/geometry.md` | UMA + xTB ALPB geometry, the electronic-temperature failure |
| `references/charges.md` | HF/6-31G(d) Merz-Kollman ESP, two-stage multi-conformer RESP |
| `references/bonded_terms.md` | Hessian-projection bonded terms, filling gaps |
| `references/validation.md` | deployed-file check, comparing candidate sets, what to record |
| `references/pitfalls.md` | symptom → cause → fix |

## defaults

Numerical MD and MM/PBSA defaults live in `src/mdflow/defaults.py`. Override them
in `system.yaml`; never hand-edit a rendered `.in` file. Analysis windows, block
size, PCA component count, and snapshot method/count/seed require explicit inputs.
See [methods and default-value rationale](skills/md-flow/methods_and_defaults.md)
for primary references, exact settings, and the limits of the validation evidence.
Reports should cite the methods actually used and justify overrides with their
values, units, and sources or practical reasons.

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
