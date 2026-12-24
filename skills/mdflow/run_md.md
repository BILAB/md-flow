# MD execution: minimize → equilibrate → rest_pr → pre_pr → production

## stage map (per replica, under `repNN/`)

| stage | dir | engine | default length | output |
| --- | --- | --- | --- | --- |
| minimize | `b_min` | `pmemd.MPI` (CPU) | 500 + 500 cycles | `min2.rst7`, `min_summary.json` |
| equilibrate | `c_eq` | `pmemd.cuda_SPFP` | ~1 ns | `md1..md9.{rst7,nc}` |
| rest_pr | `d_rest_pr` | `pmemd.cuda_SPFP` | 50 ns, 10 segments | `md1..md10.{rst7,nc}` |
| pre_pr | `e_pre_pr` | `pmemd.cuda_SPFP` | 7 rungs x 715000 steps | `md1..md7.{rst7,nc}` |
| production | `f_pr` | `pmemd.cuda_SPFP` | 200 ns, 20 segments | `md.nc` (joined), `md20.rst7` |

rest_pr and pre_pr run only when `restraints.distance` is non-empty (otherwise
`status` reports them as skipped). The engine is `pmemd.cuda_SPFP`, else
`pmemd.cuda`, whichever is first on `PATH`; with neither, mdflow stops and says
where to get pmemd. It does not detect a GPU whose kernels are missing from the
build (see the Blackwell note below). Set `MDFLOW_FORCE_CPU=1` (with
`MDFLOW_MPI_NP`) to run `pmemd.MPI` on CPU, or `md.engine: sander` for AmberTools'
sander. `md.engine: openmm` runs every stage in this table, minimisation included,
with OpenMM (optionally with NVIDIA cuPotential) from the same `.in` files; see
[engines.md](engines.md).

## minimize (b_min)

Two-stage protocol:

1. solvent-only via `ibelly=1, bellymask=':WAT,Na+,Cl-'` — relax water. The
   default mask is extended by the other water and salt names of the topology
   (HOH, NA, CL, K+)
2. unconstrained — relax everything

Override per stage:

```yaml
md:
  minimize:
    stage1: { nstlim: 200, maxcyc: 500, ncyc: 100 }
    stage2: { nstlim: 200, maxcyc: 500, ncyc: 100 }
```

## equilibrate (c_eq)

Default recipe: 1 NVT heat-up + 8 NPT stages with descending restraint
weights; the barostat settings are the same in every NPT stage. The first NPT
stage is short because most of the box change happens there: pmemd on a GPU stops
if the box shrinks by more than about 4 % in one run, and a new run starts afresh.

| stage | ensemble | length | k_restraint (kcal/mol/Å²) |
| --- | --- | --- | --- |
| md1 | NVT, T 100→300 K | 200 ps | 10.0 |
| md2 | NPT | 10 ps | 10.0 |
| md3 | NPT | 190 ps | 10.0 |
| md4 | NPT | 100 ps | 5.0 |
| md5 | NPT | 100 ps | 2.0 |
| md6 | NPT | 100 ps | 1.0 |
| md7 | NPT | 100 ps | 0.5 |
| md8 | NPT | 100 ps | 0.2 |
| md9 | NPT | 100 ps | 0.1 |

Override (lengths must equal `len(restraint_weights) - 1`):

```yaml
md:
  equilibrate:
    nvt_steps: 100000
    npt_steps: [5000, 95000, 50000, 50000, 50000, 50000, 50000, 50000]
    restraint_weights: [10.0, 10.0, 10.0, 5.0, 2.0, 1.0, 0.5, 0.2, 0.1]
```

`restraintmask` defaults to `:1-N & !@H=`, where N is the number of **non-solvent**
residues in `a_top/complex.cif` (`pdb.solute_residue_count`, which skips water and
monatomic ions). The stage prints the mask it derived:

```
[mdflow] equilibrate: 234 solute residues -> restraintmask ':1-234 & !@H='
```

Check that once per system against what you believe the solute is. It is right by
construction when `prepare` built the topology from a solute `input.pdb`; it is
**not** checked when a prebuilt `a_top/` is handed in, since nothing regenerates
`complex.cif` — a solvated CIF there silently restrains the box. With
`input.parm7`, N is counted from the residue names of the topology, and `prepare`
stops unless the solute residues come first (`prepare_system.md`).

Other keys worth setting for an equilibration you intend to look at:

```yaml
md:
  equilibrate:
    keep_trajectories: true    # default true; false DELETES c_eq/md*.nc after the stage
    ntwx: 5000                 # default 5000 = 10 ps/frame, ~100 frames per ns
    dumpfreq: 500              # steps between dist.dat records (default: ntwx)
```

## rest_pr (d_rest_pr) and pre_pr (e_pre_pr)

rest_pr holds every configured restraint at full strength, without positional
restraints, starting from the end of equilibration: relaxation inside the
restrained basin and sampling for later barrier calculations.

pre_pr releases the restraints in rungs. Rung *i* multiplies every `rk2`/`rk3`
by `md.pre_pr.scale[i]` (default 1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01), so
restraints of different strength keep their ratio; each rung writes its own
`distK.rst` and starts from the previous rung.

```yaml
md:
  rest_pr: {total_steps: 25000000, split_segments: 10}   # 50 ns
  pre_pr:  {steps_per_rung: 715000}                      # ~10 ns in total
```

## production (f_pr)

Default 200 ns at 2 fs (`total_steps: 100000000`) in 20 segments of 10 ns,
unrestrained (`md.production.restraints: true` keeps the restraints on). The
segments run in one job one after another; when the job hits its walltime,
resubmit the same command and it continues at the first unfinished segment.
After the last segment, `cpptraj` joins them into `md.nc` (cpptraj is required
when there is more than one segment).

rest_pr, pre_pr and production take `equilibrate.temp_final` as their
temperature unless their own `temp` is set.

## before a GPU job

Check that the pmemd build carries kernels for the node's GPU, on a compute node,
not the head node:

```bash
cuobjdump --list-elf $(command -v pmemd.cuda_SPFP) | grep -o 'sm_[0-9]*' | sort -u
nvidia-smi --query-gpu=compute_cap --format=csv
```

(`cuobjdump` from any CUDA tree; `strings` lists sm_ names the binary does not
carry.) An `sm_XY` cubin also runs on compute capability X.Z with Z ≥ Y, so a build
with `sm_86` serves CC 8.9. Confirm with `ldd` that nothing is unresolved after
adding the math libraries of the CUDA tree the pmemd was built with.

Guards worth keeping in a job script: the architecture check (exit before pmemd
aborts with `no kernel image`), unresolved libraries, a short GPU health probe from
the *minimised* restart judged by the instantaneous `TEMP` of the last step (a
frozen card runs at `TEMP` ≈ 0 and `EKtot` ≈ 0 without crashing), and an
end-of-stage temperature range check. In an `.out`, the end temperature is the
last instantaneous `TEMP(K)` before the `A V E R A G E S` block (what the gate
uses); the average temperature is the first `NSTEP`/`TEMP(K)` line inside that
block, and the `TEMP(K)` further down belongs to `RMS FLUCTUATIONS`.

## verify, do not assume

- **Read the distribution, not the final restart.** `mdN.rst7` is one frame. A unit
  whose angle sat in window for 85 of 100 frames read as a failure from its last
  frame alone.
- **Check a new topology against a reference state** before anything queues behind
  it: box dimensions, atom count, net charge, ion counts. A 259,412-atom box where
  the reference is 50,416 is visible in one line and means the input geometry is
  wrong, not the run.
- **Positional restraints flatter the result.** An angle that holds during `c_eq`
  may collapse the moment they come off; rest_pr, which has none, is the first
  honest test. Run a short probe at k = 0 as a control when judging whether a
  restraint is doing the work.
- **Passing checks only say that it ran.** Hashes, topology and temperature do not
  answer the scientific question. Put the physical quantity the question depends on
  (attack distance, approach angle, proton-transfer distance) into the first
  checkpoint with a value that sends you back to model building — in one campaign
  every check passed to 70 ns while 0 of 7,000 frames were inside the geometric
  window, which the first 10 ns already showed.

## known footguns

- **Blackwell GPU `cudaMemcpyToSymbol` failure**: if `pmemd.cuda_SPFP`
  exits 255 with `... no kernel image is available for execution on the
  device`, your pmemd was built against CUDA < 12.8 and lacks `sm_120`
  kernels. Pick a newer pmemd, rebuild it, or run on a CC 8.x/9.x GPU.
  See "picking AMBER versions" in `docs/engines.md` for details.
- **mpi4py in AMBER python**: AmberTools 25 ships `mpi4py`; older AMBER 24
  trees may need a one-time `<AMBERHOME>/miniconda/bin/python -m pip install
  mpi4py` to make `MMPBSA.py.MPI` work. Without it mdflow runs the serial
  `MMPBSA.py`.
- **seeds**: with `md.seed` unset every segment uses `ig=-1` and pmemd draws a
  seed from the clock; the seed it used is recorded in `run_record.jsonl`. Set
  `md.seed` for fixed seeds (each replica, stage and segment gets its own).
- **eq trajectories** are kept by default; `md.equilibrate.keep_trajectories:
  false` deletes `c_eq/mdK.nc` after the stage. Without the trajectory you cannot
  afterwards check whether a restrained coordinate stayed in its window.
- **`MDFLOW_FORCE_CPU` alone gives you SERIAL pmemd.** Set `MDFLOW_MPI_NP` as well
  and the stage runs `mpirun -np N pmemd.MPI`; `minimize` always does.
- **resuming.** A stage counts as finished only when its `.out` ends with pmemd's
  `Total wall time` block. Re-running picks up at the first unfinished `md*` of
  any MD stage directory, and refuses to build on finished stages whose `.in` or
  `disang.rst` differ from what the current `system.yaml` renders. Every reused segment's
  latest `run_record.jsonl` entry must also match the current topology and its predecessor
  restart hashes, including prerequisites before `--from`. It must also match the selected
  `md.engine`. Use a new output directory to change engines or restore the recorded engine
  to reuse the results. Missing or changed proof
  stops with a stage-specific forced-rerun command;
  `mdflow run -c system.yaml --from STAGE --to STAGE --force` redoes that stage from its start (a bare `--force`
  redoes every stage from prepare, for every replica). Before changing outputs, forced
  stages and prepare archive old artifacts and logs under `.previous/run-*/` and write
  `.recompute_incomplete.json`. An interrupted recomputation requires that stage's
  `--force` rerun; the marker clears only after native outputs and any production
  concatenation pass validation.
- **Periodic images in restrained segments.** Before sander or pmemd starts,
  mdflow makes molecules whole and moves restrained atoms into compatible periodic images.
  When atoms move, the imaged restart is recorded in `run_record.jsonl`.
  Dynamics with NMR restraints write unwrapped coordinates (`iwrap=0`).
  Image such a trajectory with
  `autoimage` before you analyse it (`distance_restraints.md`).
- **a restraint that is applied is not a window that is held.** Measure the
  geometry from the trajectory; see `distance_restraints.md`.
- **watching a run: `run.log` and `status.json` in each run directory.** `run.log` is one
  JSON object per line (`ts`, `event`, `stage`, `segment`; events `pipeline_start`,
  `stage_start`, `segment_start`, `segment_done`, `stage_done`, `stage_skipped`, `gate`,
  `failed`, `pipeline_done`); `status.json` is the current state (`running`, `failed`,
  `done`, with `stage`, `segment`, `updated`, `host`, `pid`, and `error` when it failed).
  Read the failure of a structure from its `repNN/status.json`, not from the parent job's
  state; `running` with an old `updated` and no process `pid` on `host` is a run that was
  killed from outside.
- **the equilibration gate.** "The stage finished" and "the model is sound" are
  different claims, so before rest_pr, pre_pr and production mdflow checks each
  replica's equilibration from its own files: the positional-restraint mask
  against the solute residue count of `a_top/complex.cif`, the end temperature
  against `temp_final`, the solute RMSD against `b_min/min2.rst7`, the net
  charge, every configured restraint in `disang.rst` and a column for it in each
  `<segment>_dist.dat`, and the frames kept. A failure stops the run;
  `c_eq/gate.json` has every value. Bounds are under `md.gate`; `mdflow gate`
  re-checks without running anything. The gate does not tell you whether a
  restrained coordinate reached its window — measure that from the trajectory.
  The RMSD fit uses Cα atoms, falling back to solute backbone heavy atoms and
  then all solute heavy atoms when fewer than three atoms are selected.
  `c_eq/gate.json` records the mask. Set `md.gate.rmsd_mask` to choose a
  mask with at least three atoms.
