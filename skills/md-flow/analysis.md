# Trajectory analysis, actual-frame sampling and reports

`mdflow analyze` reads an analysis YAML independently of `system.yaml`. Explicit
windows prevent an equilibration or restrained trajectory from accidentally
becoming the production population. Paths are relative to the analysis YAML.
Use native AMBER NetCDF/restart input with matching topology and atom order.

```yaml
version: 1
case: enzyme-substrate
topology: a_top/complex.parm7
reference: {path: rep01/b_min/min2.rst7, frame: 1}
imaging: {anchor_mask: ':1-200'}
masks:
  fit: ':1-200@CA'
  protein_rmsd: ':1-200@CA'
  substrate_rmsd: ':201&!@H='
  rmsf: ':1-200@CA'
  pca: ':1-200@CA'
  snapshot: ':1-201'  # explicitly add all essential waters and cofactors
replicas:
  - id: rep01
    stage: production
    unrestrained: true
    status: included
    trajectories:
      - path: rep01/f_pr/md.nc
        start: 1
        end: 1000
        stride: 1
        time_origin_ps: 10
        frame_interval_ps: 10
observables: []
block_size_frames: 100
pca: {components: 3}
mmpbsa:
  status: absent
```

The residue numbers, masks, 1000-frame window and times above are illustrative,
not defaults. Replace every selection/window from the actual topology and
trajectory, and add each included replica. `start`/`end` are inclusive native
1-based frame numbers. `time_origin_ps` is the time of native frame 1; the loader
checks native times when present. Select a reference with identical topology;
fit protein and measure substrate using the same transform. Empty selections,
nonfinite data, inconsistent topology and overlapping windows are errors.

## Chemistry-specific geometry and NAC

Define named observables with `kind: distance` (2 single-atom masks) or
`kind: angle` (3 masks). Add `nac` only after the criteria and their source are
settled. Every criterion names an observable and exact `op` (`<`, `<=`, `>`,
`>=`) plus its value in Å or degrees. Conditions are ANDed on the same frame.
There is no universal NAC cutoff. A definition supplied by the paper must keep
its reaction atoms, chemical state, units and inequalities.

For approved alternative atom combinations, replace `criteria` with `any_of`,
a list of channels containing a unique simple `id` and its own `criteria` list.
Every criterion within one channel must hold in the same frame (AND); any
channel may qualify the frame (OR). An overlapping frame is counted once in
the integrated fraction. Do not mix a distance from one atom group with an
angle from another. Nested alternatives and simultaneous `criteria`/`any_of`
are rejected. Per-channel counts and blocks are retained in `result.json`,
framewise hits in `frames.json` and `frames.csv`, and counts in both reports.

```yaml
observables:
  - id: attack_distance
    kind: distance
    atoms: [':124@OD1', ':311@C1']
# These masks are an example only; verify substrate and catalytic atom mapping.
# nac:
#   source: exact citation and definition approved for this chemical state
#   occurrence: true
#   criteria: <explicit observable/op/value mappings from that definition>
```

For occurrence counting use only included, unrestrained `pr`/`production`
replicas. Restrained diagnostics cannot be presented as an unrestrained
population. Keep the valid-frame denominator, zero-hit cases and per-replica
fractions. Block averages describe time behavior; they do not establish
independence, a confidence interval, or convergence.

## Existing MM/PBSA outputs

Run `mdflow mmpbsa -c system.yaml` separately after checking its chemical
partition and settings in [run_mmpbsa.md](run_mmpbsa.md). Analysis does not rerun
energy calculations. Use `mmpbsa.status: parse` with the result `path`,
`method: gb|pb`, `receptor_mask`, `substrate_mask`, `entropy`, `source` and
`applicability`. Mark missing, failed and scientifically inapplicable results
accurately. Never infer entropy treatment or an absolute binding free energy
from a filename. Do not treat this estimate as a reaction barrier.

For multiple replicas, declare one result or explicit failure/absence for each
included replica. Shared scientific settings apply to each entry:

```yaml
mmpbsa:
  method: pb
  receptor_mask: ':1-233'
  substrate_mask: ':234'
  entropy: not_included
  source: 'Approved endpoint calculation and model reference'
  applicability: 'Noncovalent substrate partition; cofactor retained in receptor'
  replicas:
    - {id: rep01, status: parse, path: rep01/FINAL_RESULTS_MMPBSA.dat}
    - {id: rep02, status: parse, path: rep02/FINAL_RESULTS_MMPBSA.dat}
    - {id: rep03, status: failed, reason: 'Record the actual failed calculation'}
```

Do not pool trajectory frames to manufacture a replica error bar. A single
global result path is accepted only for a single included replica.

## Sampling and delivery

```bash
mdflow analyze -a analysis.yaml -o analysis
mdflow sample -a analysis -o snapshots --method uniform --count 5 --seed 17
mdflow sample -a analysis -o cluster_snapshots --method cluster --count 5 --seed 17
mdflow sample -a analysis -o nac_snapshots --method cluster --count 5 --seed 17 --nac-only
mdflow report -a analysis -o report.html --snapshots snapshots
```

Outputs must be new. A requested NAC sample with too few eligible native frames
fails rather than silently relaxing the criteria. PCA-space cluster sampling
uses one common basis; representatives are actual frames. Preserve every
source trajectory/frame/time/replica/stage, method, seed, hash and atom mapping.
Explicit snapshot masks retain the waters/cofactors needed downstream.

Use `selected.parm7` with `structure.rst7` for MD handoff. The manifest's `atoms`
and `atom_mapping.json` index this complete coordinate/topology order, including
virtual sites. CPPTRAJ's default PDB export omits extra points; treat the PDB as
a physical-atom visualization export and verify its atom identities against the
non-virtual topology atoms. Do not pair it directly with the full topology by row.
See the [CPPTRAJ PDB writer](https://github.com/Amber-MD/cpptraj/blob/master/src/Traj_PDBfile.cpp).

Reports share source data and produce HTML, Markdown and portable assets.
Install the optional `report` dependencies for plotting. Follow
[assets/report-template.md](assets/report-template.md), inspect each figure,
and keep observations separate from interpretation. Show excluded/failed
replicas and any requested analysis that did not succeed.

Primary method references: [cpptraj RMSD](https://amberhub.chpc.utah.edu/rmsd/),
[RMSF](https://amberhub.chpc.utah.edu/atomicfluct-rmsf/),
[PCA](https://amberhub.chpc.utah.edu/introduction-to-principal-component-analysis/).
