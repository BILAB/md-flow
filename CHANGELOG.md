# Changelog

All notable changes to this project will be documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project adheres
to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- **mdflow writes out what it decides, and stops where it had to guess.**
  - A distance restraint without `r4` gets `r3` + 3 Å if `r3` is above 5 Å. It got 8 Å, which removed the outer wall at
    `r3: 8` and pushed the atoms apart above that.
  - An angle restraint needs `r2`, `r3` and `k`. The former default, 85–135°, suited no in-line attack.
  - Windows out of order, or without a force outside them, are refused.
  - MM/PBSA without a chosen ligand stops in a dimer of equal chains, and if the second chain is a peptide or a nucleic
    acid and the complex holds a small molecule. It gave the energy between the subunits.
  - `prepare` stops if two SG atoms are closer than 2.5 Å and no disulfide is declared. It cut such bonds.
  - `mmpbsa.radii` follows `mmpbsa.igb`, and `mmpbsa.saltcon` follows `solvent.ion_concentration`, if they are not set.
    Radii of another GB model, and ff19SB with a water other than OPC, give a warning.
- **`prepare` no longer needs GROMACS.** mdflow replaces water by the salt itself. `hpc.gromacs_bin` has no effect, and
  `a_top/` holds no `.gro`, `.top` and `.tpr` files.
- **The salt is counted from the water, not from the volume of the box before the equilibration.** Two test
  systems with `ion_concentration: 0.15` had 0.18 and 0.19 M relative to their water, and now have 0.15 M. New systems
  hold about 20 % fewer salt pairs.
- `new_velocities` moves from `a_top/prepare_summary.json` to the `velocities` event in `repNN/run.log`, which the run
  that used them writes.
- `restraint_weights` written for the seven NPT stages of md-flow load again.
- A UGE profile may request its GPUs in `uge_resources`.

### Fixed: results that can differ

- **OpenMM pulled the chains of a complex apart** if the starting coordinates held them on two sides of the box. In a
  test of 14 ps, the distance of two peptides changed by −1.7 Å; it now stays within 0.1 Å. Systems that `prepare`
  built were not affected.
- **MM/PBSA results from before the repair of periodic molecules were reused** on a resume. They are refused now;
  results of mdflow 0.1.0 are kept.
- Averages over replicas keep MM/PBSA results with other atomic radii apart.
- The equilibration gate no longer takes a chain in another periodic image for drift.

### Fixed: runs that stopped or passed wrongly

- MM/PBSA counts as finished only with a binding energy in its result, not with a heading alone.
- The same trajectory under two names is found by its coordinates, also with another title or time origin.
- OpenMM accepts rhombic dodecahedra and octahedra with exact angles.
- The analysis reads MM/PBSA results of GBNSR6 (`igb: 66`).
- The job script checks for cpptraj before MM/PBSA, and the MPI check for a failed start.

## [0.1.0] — 2026-12-24

First release under the name `mdflow`. It continues md-flow, whose releases 0.2.0
and 0.3.0 were withdrawn, and the version number starts again at 0.1.0. The changes
below are relative to md-flow 0.3.0.

### Changed

- **The repository and the agent skill are renamed from `md-flow` to `mdflow`**,
  the name of the package and the CLI. GitHub redirects the old address. If you
  copied `skills/md-flow` or installed the `md-flow` plugin, remove it and
  install `mdflow`.
- `system.yaml` is checked more strictly. A value of the wrong type, a key written
  twice or an invalid number of replicas is an error, and an unused `input` setting
  gives a warning.
- A finished segment is reused only if it ran with the `md.engine` set now.
- **The first NPT stage of the equilibration is split into 10 ps and 190 ps.** The box
  changes fastest in the first 10 ps, and pmemd on a GPU can stop if an edge shrinks by
  more than 4.5 % in one run. The total length and the restraints are the same. To continue an
  equilibration that was started with md-flow, set the old lists in `system.yaml`:
  `npt_steps: [100000, 50000, 50000, 50000, 50000, 50000, 50000]` and
  `restraint_weights: [10.0, 10.0, 5.0, 2.0, 1.0, 0.5, 0.2, 0.1]`.
- The number of MPI ranks defaults to the CPUs of the job. A larger number is refused.
- The 1UBQ example runs with sander from AmberTools, without a GPU or pmemd.
- The README keeps the overview, the installation and a first run. The details are on
  pages under `docs/`, which the source distribution and the wheel include.

### Fixed: results that can differ from md-flow 0.3.0

- **Trajectories written across the periodic boundary.** Bonds are repaired before the
  analysis, the sampling and MM/PBSA. Broken molecules could enter MM/PBSA before.
- Hydrogen bonds and water bridges use the nearest periodic image.
- Visits, autocorrelation and bootstrap blocks of the reactive-geometry analysis no
  longer run across the gap between two time windows, and averages of temperature and
  energy use only the records inside the windows.
- **MM/PBSA kept Br⁻ and other salt than Na⁺, K⁺ and Cl⁻ in the receptor.** Results
  made that way are refused on a resume.
- MM/PBSA averages over replicas combine only results with the same solvent model,
  terms, selections and decomposition.
- **The first minimization moved nothing in a system with other solvent names.**
  With `input.parm7` whose water and ions are named HOH, NA and CL, the default
  mask selected no atom, every atom was fixed, and the stage passed. The default
  masks of this stage and of MM/PBSA now cover the water and the monovalent ions
  (Na⁺, K⁺, Li⁺, Rb⁺, Cs⁺, Cl⁻, Br⁻, F⁻, I⁻) found in the topology. A topology
  without known solvent stops with an error. Masks set in `system.yaml` are used
  as written, and a minimization that finished with the old mask is kept.
- **Box of the prepared system.** The box was shrunk after the ions were placed, so water
  overlapped across the periodic boundary and the salt concentration was higher than set.
  `prepare` now shrinks the box first, removes the overlapping water, and lets GROMACS add
  the ions in the final box. It checks the number of salt pairs.
- Distance and angle restraints with sander and pmemd act on the nearest image of the
  atoms, also when a restart holds them in different images. OpenMM's restraint traces
  use all three box vectors.
- OpenMM runs that draw new velocities start at 0 ps, as in AMBER.
- A sampled frame gets its own topology if the parameters of its atoms differ.
- **One trajectory was analyzed as three replicas** with `input.start: mmpbsa` if
  `replicas` was not set. It is now one replica, and the same file for several
  replicas is an error.

### Fixed: runs that stopped

- MM/PBSA uses the serial `MMPBSA.py` if `mpi4py` is missing, as in AmberTools from
  conda-forge.
- **The MCP server did not start with the MCP SDK 2.x**, which `conda-env.yml`
  installed. It runs with 1.x and 2.x and marks a failed call with `isError`.
- **MM/PBSA of a ligand in the chain of the protein** was not possible with
  `input.pdb`. `mmpbsa.ligand_mask` now works there too.
- **The GB decomposition of a complex with K⁺, Mn, Fe, Co, Ni or Cu** ended in an
  unexplained error of MMPBSA.py. The message now gives the reason, and
  `mmpbsa.decomp: []` computes the binding energy without a decomposition.
- A cofactor in the chain of the ligand can be assigned to the receptor by
  `mmpbsa.receptor_extra`, which also takes `CHAIN:NUMBER`.
- A bound water or salt ion can be kept for MM/PBSA by its residue number
  (`strip_mask: ":WAT,Na+,Cl-,K+&!:305"`). Spaces in the mask are allowed.
- mmCIF chain names of several characters, disulfides of residues above 9999 or with
  insertion codes, and disulfides between chains with crystal water between them are
  prepared. `a_top/residue_map.json` maps the residues of an mmCIF input to the topology.
- `solvent.ion_pos` and `ion_neg` other than Na⁺ and Cl⁻ get the names of their LEaP
  units, and ions that are not monovalent are refused before anything is built. A box
  too small for one ion pair is accepted.
- The equilibration gate, the join of production segments and MM/PBSA work in paths
  with spaces and characters outside ASCII.
- The gate fits a peptide or nucleic acid with fewer than three Cα atoms by its heavy
  atoms. `md.gate.rmsd_mask` sets the atoms.
- PCA of a single frame and a clustering without clusters are reported, and the rest of
  the analysis is written.
- Plots use an installed font that has the characters of the replica names, or numbers.
- `input.trajectory` may lack frame times, or have times that start over.
- Restarts with the same coordinates, velocities and box are refused as starting points
  of several replicas even if the files differ in title or time.
- The submit script asks for cpptraj only if a stage needs it, writes the queue, GPU and
  parallel environment of UGE, and finds a bundled site profile even if a directory has
  the same name. `--site` gives a warning if it replaces `hpc.site_file`.
- A lock left by a stopped `prepare` on the same machine is removed. For another machine,
  the message says how to remove it.

## md-flow 0.3.0 — 2026-12-11

### Added

- **Systems built elsewhere** (`input.parm7` with `input.rst7`, in place of
  `input.pdb`). `prepare` checks the topology and coordinates (AMBER format, atom
  counts, periodic box, neutrality and, for a run that starts at `minimize` or
  `equilibrate`, solute residues first) and copies them to `a_top/` unchanged. A topology in CHARMM (chamber) or AMOEBA format is an
  error. `input.rst7` takes one file, or one per replica.
- **`input.start`**: the stage that starts from the given coordinates
  (`minimize`, `equilibrate`, `rest_pr`, `pre_pr`, `production` or `mmpbsa`).
  Earlier stages are reported as skipped, and the equilibration gate runs only
  when mdflow runs the equilibration. `start: mmpbsa` reads `input.trajectory`
  and runs MM/PBSA alone.
- **Velocities at `start: rest_pr`, `pre_pr` or `production`.** A restart that
  holds velocities is continued from them. A file without velocities gets new
  ones for each replica, and `input.coordinates_only: true` does the same with a
  restart that holds velocities (AMBER's `ntx=1` with `irest=0`). Without that
  option, a single restart that holds velocities is an error with two or more
  replicas.
- **`mmpbsa.ligand_mask`**: the ligand of a system given as `input.parm7`, as an
  AMBER mask of residues.

### Fixed

- **GB MM/PBSA stopped with `mmpbsa.interval` of 2 or more.** When the interval
  did not divide `endframe − startframe`, AmberTools 25 counted one frame too
  many and an MPI rank of `MMPBSA.py.MPI` could be left without frames. mdflow
  now passes the last frame that is read as `endframe`. The frames analyzed are
  the same.
- **`mdflow run` over finished MD stages looked for the MD engine.** With pmemd
  or sander as `md.engine`, a run whose MD was finished stopped on a machine
  without that engine on PATH, for example the one used for MM/PBSA. The engine
  is now looked up only when a segment has to run.
- **The `mcp` extra installed an MCP SDK that the server does not start with.**
  A new install of the extra took version 2 of the `mcp` package, and
  `mdflow-mcp` stopped at start with `'Server' object has no attribute
  'list_tools'`. The extra now requires `mcp>=1.0,<2`.

## md-flow 0.2.0 — 2026-12-10

### Added

- **OpenMM engine** (`md.engine: openmm`). `python -m mdflow.openmm_engine` takes
  pmemd's command line, reads the rendered `.in` and DISANG files
  (`mdflow.amber_input`) and writes pmemd-shaped `.out`, NetCDF trajectories,
  restraint traces and restarts that keep time and velocities (NetCDF, or ASCII
  for `ntxo=1`, as pmemd writes them), so every
  stage, resume/provenance check, the gate and the analysis run unchanged.
  Covers minimisation (with `ibelly`), Langevin dynamics with the `TEMP0` ramp,
  Monte Carlo NPT, positional restraints and NMR distance/angle restraints in
  AMBER's functional form. Unsupported input keys are errors. `md.openmm` selects
  platform, precision, GPU and PME tolerance; the submit preflight checks that
  OpenMM imports.
- **NVIDIA cuPotential** for the OpenMM engine (`md.openmm.nonbonded:
  cupotential`): the topology's `NonbondedForce` is converted with
  `nv_openmm_plugin`; config validation enforces CUDA and the 5e-4 PME tolerance.
  Minimisation uses OpenMM's own nonbonded force (cuPotential's energy and forces
  disagree on clashing starting structures); MD segments use cuPotential.
- **Disulfides in `prepare`**: the Cys pairs of PDB `SSBOND` / mmCIF `disulf` records
  become `CYX` and are bonded with tleap `bond` lines; tleap reads a copy numbered 1, 2, …
  in file order so insertion codes and repeated numbers cannot misaddress a residue. The
  final check requires exactly the declared number of S–S bonds, each at most 2.5 Å.
  `LINK`, `covale` and inter-residue `CONECT` are still rejected. The trypsin example
  (`examples/trypsin_benzamidine`) now prepares.
- `skills/md-flow/engines.md`; optional extras `openmm` and `cupotential`;
  `tests/test_openmm_engine.py` and the sander/OpenMM single-point parity test
  `tests/integration/test_openmm_parity.py`; `docs/validation.md`.
- **More trajectory analysis** in `mdflow analyze`. `analysis.yaml` accepts
  the observables `dihedral` (circular statistics), `distance` between group
  centres (`center`) and `min_distance` over several atom pairs, and the
  optional sections `hbonds` (occupancy and water bridges),
  `water_sites` (waters in two shells), `radius_of_gyration`, `sasa`,
  `contacts`, `secondary_structure` and `correlation`. `energy_outputs` adds the
  temperature, density and energy series of the MD outputs. MM/PBSA parsing
  keeps the energy terms and reads a per-residue decomposition (`decomp_path`).
  The results add RMSF per residue, the variance each PCA component explains, a
  standard error within each replica from the statistical inefficiency, and the
  mean, SD and standard error across replicas. The HTML and Markdown reports
  show the new tables and figures.
- **Analysis for mechanism studies** in `mdflow analyze`. `clustering` groups
  the frames of all included replicas by the RMSD of selected atoms (cpptraj
  `cluster`: hierarchical, k-means or DBSCAN) and names a representative frame
  for each cluster. `nac_variants` applies further NAC definitions to the same
  frames. `nac_statistics` adds the pooled NAC fraction with a block-bootstrap
  interval, the free energy −RT ln p and the visits (runs of consecutive NAC
  frames). `distributions` bins two observables, and the reports draw the map
  with the NAC criteria on it.
- **More ways to sample** in `mdflow sample`. `--method rmsd --clustering ID`
  takes the cluster representatives, `--method spread --observable ID` takes
  frames spread over the named observables, and `--per-replica` takes the
  count from each replica. `--closest-waters N --closest-to MASK --water-mask
  MASK` adds the N waters closest to a site in each frame, so that every
  snapshot has the same number of atoms in the same order.
- `docs/validation.md`: pmemd against the OpenMM engine over three 10 ns
  replicas each, on two GPU models. Density, Cα RMSD and a salt-bridge distance
  agree; the printed temperature (0.45–0.46 K) and potential energy (0.29 %)
  differ at 2 fs. Single points on the same frames agree to 0.004 %, and runs at
  a 1 fs time step shrink both differences (to 0.18 K and 51 kcal/mol): they
  come from the two Langevin integrators.
- **Two skill sections.** A check list for the protein before `prepare` (histidine, alternate
  locations, chain breaks and caps, disulfides, waters, ions; `prepare_system.md`) and three
  tested cpptraj checks (imaging, counting frames that meet a distance and angle criterion,
  whether a restrained window was held; `pitfalls.md`). The README has a "known limits" section.
- **Equilibration gate.** Before rest_pr, pre_pr and production the equilibration
  is measured from its own files and the run stops if a criterion fails: the
  positional-restraint mask actually used, the final temperature (within 15 K of
  `temp_final`), solute CA
  RMSD from the minimised structure (< 2 Å), net charge, that every configured
  restraint was emitted and traced, and at least 50 trajectory frames. Bounds are
  set under `md.gate`; results go to `c_eq/gate.json`; `mdflow gate` re-checks.
- **`run.log` and `status.json`** in every run directory (`repNN/`, and the work directory
  for `prepare`): one JSON event per line for the pipeline, each stage and each MD
  segment, the gate verdict with the criteria that failed, and the failure with its stage,
  segment and error; and the current state, rewritten at every change. A monitor can tell
  which structure failed and where without reading pmemd output or waiting for the parent job.
- **Poisson–Boltzmann.** `mmpbsa.method: pb` (default `gb`) with settings under
  `mmpbsa.pb`; the output is checked for the section of the requested method.
- **TORQUE and SLURM** site profiles (`scheduler: torque | slurm`). An unknown
  scheduler is an error (it used to render a PBS script and run it with bash),
  and the preflight checks only the programs the submitted run uses.
- **`md.engine: sander`** runs AmberTools' `sander` on CPU. pmemd is distributed
  separately from AmberTools, so a missing pmemd is now an error that says where
  to get it rather than a fallback to a bare `pmemd`.
- **AmberTools and GROMACS from conda-forge.** `conda-env.yml` installs both.
  AmberTools on conda-forge is built without MPI, so MM/PBSA runs the serial
  `MMPBSA.py` when `MMPBSA.py.MPI` or `mpirun` is missing.
- **Seeds and run records.** `md.seed` gives every segment of every replica its
  own fixed pmemd seed; each stage directory gets a `run_record.jsonl` with the
  engine, the seed actually used and the sha256 of every input of each segment.
- **`prepare` is not reused after its inputs change**: forcefield and solvent
  settings and input/custom file hashes are stored in `prepare_summary.json`.
- **Three-atom angle restraints.** `restraints.emit_disang` accepts 2 atoms
  (distance, Angstrom) or 3 atoms (angle about the middle atom, degrees), both
  through AMBER's `iat`. `minimize` / `equilibrate` / `production` share the
  emitter, so no further plumbing is needed, and a release ladder that rescales
  `rk2`/`rk3` textually keeps working.

  This exists because encoding an angle as a 1-3 distance is not equivalent when
  the 1-3 leg is itself being sampled: the conversion must fix that length, so the
  effective angle window drifts with it, and the cheapest way to satisfy a 1-3
  floor is to lengthen the distance rather than open the angle. See the README.
- **`md.equilibrate.keep_trajectories`** (default `true`). `false` deletes
  `c_eq/md*.nc` after the stage, since only the final restart feeds the pipeline.
- **`loadOff` support in the tleap templates.** A `custom_prep` entry ending in
  `.lib` or `.off` is now loaded with `loadOff` rather than `loadAmberPrep`, which
  is what a modified *residue* (head/tail connect records, e.g. an acyl-cysteine)
  needs; a `.mol2` still goes through `loadmol2`.
- Minimisation report: whether each stage converged or stopped at `maxcyc`, with
  final RMS/GMAX (`b_min/min_summary.json`).
- **`skills/mdflow-parameters/`**, a second skill bundle for a ligand, cofactor or
  modified residue that tleap does not know: check GAFF2 coverage first, derive
  geometry, RESP charges and bonded terms from one conformer ensemble only when
  GAFF2 is measurably wrong, validate the deployed file, record the choices. Install
  both bundles with `cp -r skills/* ~/.claude/skills/`.
- `skills/mdflow/pitfalls.md` and additions to `prepare_system.md` (input
  requirements), `distance_restraints.md` (proton transfers restrained by
  distances only, restraining a specific water) and `run_md.md` (GPU preflight,
  verification).
- `skills/mdflow/restraint_recipes.md`: which coordinates to restrain for each
  reaction type (carbonyl addition, SN2-like and in-line phosphoryl transfer,
  proton and hydride transfer, concerted Claisen, aromatic attack, decarboxylation),
  why published NAC criteria are classification thresholds and not restraint
  targets, element and species differences, and AMBER notes for ring-centre and
  torsion restraints.

### Agent workflow

- Rename the entry skill to `md-flow`, scoped to enzyme–substrate complexes;
  preserve the supporting parameter bundle and add Claude, Codex and
  Antigravity plugin manifests without enabling an MCP server.
- Add trajectory analysis, native-frame sampling and reproducible HTML/Markdown
  report entrypoints, with explicit analysis windows, atom selections and
  chemistry-specific NAC definitions and a report-writing template.
- Pass `submit --to` through to generated jobs and restrict preflight checks to
  the requested stage range; reject reversed stage ranges.

### Changed (breaking)

- **Default procedure.** Stages are now prepare → minimize → equilibrate →
  rest_pr → pre_pr → production → mmpbsa. rest_pr holds the configured
  restraints at full strength without positional restraints (50 ns); pre_pr
  releases them in 7 rungs that scale every force constant (1.0 → 0.01, ~10 ns);
  both are skipped when no restraints are configured. Production defaults to
  200 ns in 20 segments and is **unrestrained** (`md.production.restraints: true`
  restores the old behaviour); rest_pr, pre_pr and production take
  `equilibrate.temp_final` unless `temp` is set.
- **Replicas.** `replicas` (default 3) share `a_top/` and run in `repNN/`, also
  when there is one. `run`, `status`, `submit` and each stage command take
  `--replica N`; `submit` writes one job script per replica.
- **Directories** are `a_top, b_min, c_eq, d_rest_pr, e_pre_pr, f_pr, g_mmpbsa`
  (production was `d_pr`, MM/PBSA `e_mmpbsa`); multi-segment production is
  numbered `md1..mdN`; restraint traces are written per segment
  (`md3_dist.dat`).
- **MM/PBSA frames** default to every frame of the production trajectory
  (`startframe: 1`, `endframe: null`).
- Defaults: minimisation `maxcyc` 500 for both stages (was 200; the aim is to
  remove clashes before the restrained heat-up), equilibration
  `keep_trajectories: true` (was false) and `ntwx: 5000` (was 50000, i.e. ~100
  instead of ~10 frames over the default 1 ns).

- **Releases** are GitHub Releases built from a `v*` tag that matches
  `mdflow.__version__` and has a CHANGELOG section, after the tests pass and the
  built wheel is installed and run. Nothing is published to PyPI, where the name
  `mdflow` belongs to another project.

### Fixed

- **A chain break next to a disulfide Cys lost its `TER`.** `prepare` renames the Cys of
  a disulfide to `CYX` before it places the `TER` records, and the sequence positions
  were looked up by the new name. A break beside such a residue was then not found when
  the author numbering continued across it, and tleap bonded the two ends. The lookup
  now also tries `CYS`.
- **`--site` did not override `hpc.site_file`.** `mdflow submit --site NAME`, and the
  MCP tool `render_submit_script` with `site`, rendered the script of the profile file
  named in `system.yaml`. An explicit site now wins.
- **An MM/PBSA rerun kept the files of a decomposition it no longer ran.** After
  `decomp: [2, 4]`, a forced rerun with `decomp: [2]` left the old
  `RESULTS_MMPBSA_PAIRWISE.dat` and `DECOMP_MMPBSA_PAIRWISE.dat` next to the new results.
  The files of every decomposition are now removed before the passes start.
- **A production whose join was interrupted reused the old `md.nc`.** When segments
  were run again without `--force` (a restart or trajectory was lost) and the run stopped
  before the new join finished, the next run found the old `f_pr/md.nc`, whose frame
  times still matched, and took the production as finished. `md.nc` is now removed
  before a segment is run again.
- **`forcefield.water` alone built a mixed model.** The box, the water frcmod and the ion
  frcmod stayed OPC's, so `water: tip3p` solvated in an OPC box with TIP3P templates and no
  error. A water model other than `opc` now needs `water_box`, `water_frcmod` and
  `ions_frcmod` set too; the configuration does not load otherwise.
- **Packaging.** `license = "MIT"` with `license-files` (the table form and the licence
  classifier are deprecated in setuptools, `setuptools>=77`); `authors` has the name only.
- **Restrained stages no longer wrap what they save (`iwrap=0`).** sander computes an NMR
  restraint distance from the raw coordinates, so restrained molecules saved in different
  periodic images pulled each other across the box (seen once, in a restrained equilibration
  of a protein, a ligand and two Mg ions). The eq stages, rest_pr, pre_pr and a production with
  `restraints: true` use `iwrap=0`; stages without NMR restraints keep `iwrap=1`. Image
  the trajectory with cpptraj `autoimage` before analysing it.
- **"Rerun with `--force`" redid everything.** `--force` applies to every stage from `--from`
  (default prepare) to `--to`, for every replica, and only `mdflow run` has it, so the advice
  in the refusals (changed inputs, another MM/PBSA method, another start) led to a rebuilt
  topology and rerun MD. They now name `mdflow run -c system.yaml --from STAGE --to STAGE --force`.
- **The equilibration gate stopped runs whose box had settled.** It required every NPT
  stage's printed density to lie in 0.95–1.10 g/cm³ with a spread below 0.03, so the
  initial compression of the box (0.90–0.94 g/cm³ in the first NPT stages of three real
  runs) rejected them although the last stage was at 1.04 g/cm³ and steady; extending the
  equilibration could not help. At the default `ntpr` a stage also printed one density
  sample, so the "average" was that sample. The density criterion is removed, together
  with `md.gate.density_min`, `density_max` and `density_spread`; the other criteria are
  untouched. A stopped run resumes with the same `mdflow run`; its equilibration is kept.
- **Heating without restraints.** The NVT heat-up wrote `nmropt=0` when no
  distance or angle restraint was configured, so AMBER never read the
  `&wt TYPE='TEMP0'` ramp and the thermostat went to its final temperature at once
  (on a test system the temperature was ~270 K after 40 steps instead of rising
  along 100 → 300 K). The input now always has `nmropt=1`; `DISANG`, `DUMPAVE` and
  the `DUMPFREQ` weight are written only with restraints.
- **MM/PBSA results are reused only for the inputs they were made with.** A rerun
  now compares the `mmpbsa` settings, the topology and the trajectory (size and
  mtime) with `g_mmpbsa/mmpbsa_inputs.json` and stops with a request for `--force`
  when they differ; before, only a GB/PB switch was caught. Results without that
  record are reused as before.
- `md.minimize.stage1.ibelly` is honoured (the template wrote `ibelly=1`).
- Two custom prep/frcmod files with the same file name (from different
  directories) are an error; they overwrote each other in `a_top/`.
- The MCP tool `render_submit_script` passes `replica` on (it returned a script
  that ran every replica).
- **A TER inside a chain.** For a PDB input in which one chain's hetero groups or
  waters follow another chain (`ATOM A, TER, ATOM B, TER, HETATM … A`), a second TER
  pass that counted residues per chain put a TER after the first residue of chain B;
  tleap capped it as a terminus and reported no error. That pass is removed: TER
  records follow the input's chain ends, numbering gaps and TER records.
- **A salt ion listed before a ligand shifted the positional-restraint mask.** tleap
  keeps the input order of everything but the water, so `:1-N` covered the ion and
  left the ligand free, and the gate passed. `equilibrate` now stops and names the
  residue; list such ions after the ligand, or drop them.
- `mmpbsa.decomp: []` is an error at load (it ended in an `IndexError` after the
  two ante-MMPBSA runs).
- The submit-script preflight also checks `ambpdb`, `cpptraj` and `mpirun`, and
  `gate.json` says when the RMSD is missing because cpptraj is not on `PATH`.
- `input.ligand_resnames` was written by `mdflow init` and documented, but nothing
  reads it. `init` no longer writes it; files that contain it still load.
- Documentation: Blackwell kernels come with pmemd 26 (the README said 25); the
  engine order and the constant barostat in `run_md.md`; the intermediate names in
  `prepare_system.md`; TORQUE and SLURM in the scheduler lists; the frames the
  gate counts.
- **Partial runs were taken as finished.** A stage now counts as finished only when
  its `.out` ends with pmemd's `Total wall time` block and its restart is non-empty
  (pmemd rewrites the restart every `ntwr` steps while running). `minimize`,
  `equilibrate` and `production` resume at the first unfinished stage or segment.
- **Finished stages were reused after the inputs changed.** Before building on a
  finished stage, its `.in` and `disang.rst` are compared with what the current
  `system.yaml` renders; a difference stops the run and asks for `--force`.
- **Production segments were joined in string order** (`md10` before `md2`) and
  without cpptraj only the last segment became `md.nc`. Segments are now joined in
  order through a temporary file, and a missing cpptraj is an error.
- **A failed `prepare` left a solvated, ion-free `complex.parm7`** that the next run
  accepted. Intermediates are `solvated.*` / `ionized.*`; tleap must report
  `Errors = 0`, and the final topology must be non-empty, neutral and contain salt
  ions before it is renamed `complex.*` (summary in `a_top/prepare_summary.json`).
- **`site: local` rendered a PBS script** because package defaults overwrote the
  site profile. Precedence is now defaults < site profile < explicit `hpc:` keys;
  the submitted command carries `-w <workdir>`.
- **MM/PBSA masks** are built from each chain's residue range in the stripped
  numbering; a ligand chain before the receptor no longer falls inside it.
- **Residue identity** keeps the hetero flag / residue name, so a ligand sharing a
  protein residue number is not merged with it.
- **A missing `custom_prep`/`custom_frcmod` is an error**; an entry already inside
  `a_top/` is used in place.
- **MM/PBSA results of another method were reused**: switching `mmpbsa.method`
  now stops and asks for `--force` instead of returning the old results.
- **`md.engine` and `mmpbsa.method` are checked when the configuration is loaded**,
  so a typo no longer runs pmemd or fails only after production.
- **A site with `ngpus: 0` exports `MDFLOW_FORCE_CPU=1`**, so every stage runs the
  `pmemd.MPI` that the preflight checked.
- **`mdflow init` wrote an 11 ns single-segment production** that overrode the
  200 ns default; the template now carries the default.
- **With AmberTools installed into the environment (conda-forge), `prepare` failed
  with `No module named 'parmed'`**: AMBERHOME is then the environment itself, and
  evicting AMBER's parmed removed the environment's own site-packages.
- **sander runs were never counted as finished**: the completion check knew only
  pmemd's `Total wall time`; sander's timing block ends with `Run   done at`.
- **Rerunning MM/PBSA failed** (`--force`, or after a failed pass) because
  `ante-MMPBSA.py` will not overwrite the stripped topologies of the previous run;
  they are now rebuilt, also with the radii of the current method.
- **An interrupted MM/PBSA rerun counted as finished**: the previous run's
  `RESULTS_MMPBSA.dat` stayed next to a mix of old and new per-pass files. A run
  now removes them before it starts.
- **Unknown configuration keys are rejected** with the closest valid name.
- **Chain prefixes in restraint selectors are checked** against the input
  structure instead of being ignored.

- **`equilibrate` restrained the solvent whenever the input carried crystal
  waters.** The positional-restraint mask is built from
  `restraint_mask_template` as `:1-{n_solute_residues} & !@H=`, but the count
  came from `pdb.total_residue_count()`, which counts every residue in
  `a_top/complex.cif` including water and ions. A 233-residue protein plus one
  ligand plus 91 crystal waters produced `:1-325`, holding the waters and, after
  tleap renumbering, 47 Na+, 43 Cl- and one bulk water in place through the whole
  equilibration. Added `pdb.solute_residue_count()`, which skips
  `DEFAULT_SOLVENT_RESNAMES`, and `equilibrate` now uses it and prints the mask it
  derived. A solute-only input is unaffected.
- **`DUMPAVE` was set without `DUMPFREQ`, so no restraint trace was ever
  written.** Every `eq_nvt` / `eq_npt` / `pr` input named a `dist.dat` that AMBER
  never created, because the dump is triggered by a `&wt type='DUMPFREQ'` weight
  change. The templates now emit one, controlled by a `dumpfreq` key that defaults
  to the stage's `ntwx`.
- **`MDFLOW_FORCE_CPU` silently selected the SERIAL `pmemd`.** `_engine()` now
  honours `MDFLOW_MPI_NP` on the CPU path and returns
  `mpirun -np N pmemd.MPI`, matching what `minimize` has always done.
  `production` imported its own duplicate copy of the engine logic; it now shares
  `equilibrate._engine()` so the two cannot drift.

## md-flow 0.1.0 — 2026-05-12 (initial)

First public-ready release.

### Added

- 5-stage MD + MM/PBSA pipeline (`a_top → b_min → c_eq → d_pr → e_mmpbsa`) driven
  by a single `system.yaml`.
- Click-based CLI: `mdflow {init, prepare, minimize, equilibrate, production,
  mmpbsa, run, status, submit}`.
- stdio MCP server (`mdflow-mcp`): exposes pipeline stages as Claude Code
  tools. All long-running stages run on a worker thread via
  `asyncio.to_thread`; subprocess output is redirected to `stderr` so the
  JSON-RPC frame on stdout is never corrupted.
- HPC abstraction: bundled `local` / `pbs` / `uge` generic site profiles plus
  optional `extra_env: {KEY: VAL}` for cluster-local `LD_LIBRARY_PATH` etc.
- Two worked examples shipped under `examples/`:
  - `1ubq_protein/` (PDB 1UBQ) — install-verification, protein-only.
  - `trypsin_benzamidine/` (PDB 3PTB) — full protein–ligand MM/PBSA with
    GAFF2 + AM1-BCC ligand prep (`prepare_input.py` + `prepare_ligand.sh`).
- Skill bundle at `skills/mdflow/` — drop-in for Claude Code
  (`cp -r skills/mdflow ~/.claude/skills/`).
- GitHub Actions:
  - `ci.yml` — pytest matrix (3.10/3.11/3.12) + sdist+wheel build +
    twine metadata check + ruff lint.
  - `release.yml` — tag-triggered PyPI publish via OIDC Trusted Publishing.

### Tested

End-to-end (`a_top → e_mmpbsa`) verified on Linux with AmberTools 25 + pmemd 24,
both CPU and GPU (Ampere CC 8.6 + Ada Lovelace CC 8.9), on a 2-chain AlphaFold3
protein and on the bundled `examples/trypsin_benzamidine/` (PDB 3PTB) recipe.

21 cluster-less unit tests cover: PDB / CIF parsing, TER reinsertion, MMPBSA
mask derivation, restraint emitter, site profile precedence, pipeline guards
(0-byte rst7 filter, `--from production` without c_eq, `--from minimize`
without prepare), `_normalize_ions_and_water` idempotency, `_evict_amber_parmed`
no-op when `$AMBERHOME` unset, CLI `init` + `--with-cofactor` integration.

### Known limitations

- AMBER 24 ships a `parmed` that requires `numpy.compat` (removed in numpy 2.x).
  The package evicts AMBER 24's parmed from `sys.path` automatically when a
  conda-env parmed is present. AmberTools 25 ships a working parmed and
  `mpi4py`, so the eviction is a no-op there.
- pmemd 24 builds against CUDA 12.4 lack Blackwell (CC 12.0) kernels;
  `pmemd.cuda_SPFP` fails on Blackwell GPUs until pmemd is rebuilt with
  CUDA ≥ 12.8 and `sm_120` enabled, or `pmemd 26+` is used.
- MM/PBSA is canonically AMBER-native; CHARMM force fields and GROMACS-driven
  MD are explicitly out of scope (use OpenMM via the `molecular-dynamics`
  skill or `gmx_MMPBSA` instead — see README).

[0.1.0]: https://github.com/BILAB/mdflow/releases/tag/v0.1.0
