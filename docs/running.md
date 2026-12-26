# Running the pipeline

English | [日本語](running.ja.md)

`mdflow run` builds the system once (`prepare`) and then runs the stages below
for each replica, each stage in its own directory.

## stages and output directories

<img src="figures/stages.svg" alt="The stages run in the order prepare (a_top), minimize (b_min), equilibrate (c_eq, 1 ns), rest_pr (d_rest_pr, 50 ns), pre_pr (e_pre_pr, about 10 ns), production (f_pr, 200 ns) and mmpbsa (g_mmpbsa). Positional restraints on the solute heavy atoms act during equilibrate only, and their force constant steps down from 10 to 0.1 kcal/mol/Å²: 10 in the NVT heating from 100 to 300 K, then 10, 10, 5, 2, 1, 0.5, 0.2 and 0.1 in eight NPT stages. The distance and angle restraints set in system.yaml are at full strength in minimize, equilibrate and rest_pr, are scaled by 1, 0.5, 0.2, 0.1, 0.05, 0.02 and 0.01 in pre_pr, and are off in production. The equilibration gate is checked after equilibrate. rest_pr and pre_pr run only when restraints are set.">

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

<img src="figures/layout.svg" alt="The work directory holds system.yaml and the structure file given by the user, a_top (built once and shared by all replicas, with complex.parm7, complex.rst7 and complex.pdb), one directory per replica (rep01 to rep03, each with run.log and status.json) and one submit script per replica. A replica directory holds the stage directories in the order b_min (minimization), c_eq (equilibration, with gate.json), d_rest_pr (restraints at full strength), e_pre_pr (release ladder), f_pr (production segments md1 to mdN joined into md.nc) and g_mmpbsa (RESULTS_MMPBSA.dat). Every MD stage directory holds run_record.jsonl.">

Every MD stage directory has a `run_record.jsonl`: per segment, the engine and
its arguments, the seed pmemd used, and the SHA-256 hashes of the input, topology,
starting coordinates, and restraint files. Set `md.seed` for fixed per-segment
seeds (replica, stage, and segment each get their own); otherwise pmemd draws one.

## equilibration gate

Before rest_pr, pre_pr, and production, the finished
equilibration is checked from its own files: the positional-restraint mask that
was used, the final temperature (within 15 K of `temp_final`), the solute RMSD
from the minimized structure (< 2 Å), the net charge, that every restraint was
written and traced, and that at least 50 frames were saved over the NPT stages. If one criterion
fails, the run stops; `c_eq/gate.json` lists every criterion. Change the bounds under `md.gate` (keys
in `defaults.py`), re-check with `mdflow gate -c system.yaml`, or set
`md.gate.enabled: false`.

The RMSD fit uses the solute Cα atoms. If there are fewer than three, it uses
the solute backbone heavy atoms, then all solute heavy atoms if needed.
`c_eq/gate.json` records the mask. To choose the atoms, set
`md.gate.rmsd_mask` to an Amber mask that selects at least three atoms.

## resuming

MD stages require completed native output and a restart;
production also checks the final step, trajectory atom/frame counts, finite
coordinates and native time sequence. Re-running the same command continues
at the first unfinished segment. Reuse requires matching rendered inputs and
restraints, plus recorded topology and predecessor-restart hashes that match
the current files. Missing provenance or a mismatch stops with a stage-specific
rerun instruction. Stages before `--from` must be finished and pass the same
hash check; their inputs are compared only when the stage itself is run.
Every reused segment must have run with the selected `md.engine`. Use a new
output directory to change engines. Restore the recorded engine to reuse the results.
Production trajectory concatenation accepts paths that contain spaces.
Use `mdflow run -c system.yaml --from STAGE --to STAGE --force` to redo one stage; a bare
`--force` redoes every stage from prepare for every replica. Forced runs save
old outputs separately and leave an incomplete marker until successful
completion, so an interrupted run cannot silently reuse old later segments.

## watching a run

Each run directory (`repNN/`, and the work directory for `prepare`)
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
