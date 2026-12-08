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

Define named observables under `observables`:

| `kind` | selection | value |
| --- | --- | --- |
| `distance` | `atoms`: 2 single-atom masks | Å |
| `distance` with `center: mass` or `center: geometry` | `atoms`: 2 masks, each an atom group that does not overlap the other | distance between the two centers, Å |
| `angle` | `atoms`: 3 single-atom masks | degrees |
| `dihedral` | `atoms`: 4 single-atom masks | degrees, −180 to 180; means and blocks are circular |
| `min_distance` | `pairs`: 2 or more `[mask, mask]` pairs of single atoms | shortest pair distance in each frame, Å; `closest_pair_frames` counts how often each pair is the shortest |

Add `nac` only after the criteria and their source are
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

## Optional measurements

Each section below is optional and is measured for every included replica.
Lists take entries with a unique `id`; unknown keys are errors.

```yaml
hbonds:
  - id: asp124
    donor_mask: ':1-310'
    acceptor_mask: ':124@OD1,OD2'
    distance: 3.0            # donor-acceptor heavy atoms, Å
    angle: 135               # donor-H-acceptor, degrees
    bridging_water_mask: ':WAT'   # optional: adds solute-water bonds and water bridges
water_sites:
  - {id: active_site, site_mask: ':124@OD1,OD2', water_mask: ':WAT', first_shell: 3.4, second_shell: 5.0}
radius_of_gyration:
  - {id: protein, mask: ':1-310&!@H='}
sasa:
  - {id: substrate, mask: ':311', solute_mask: ':1-311'}
contacts:
  - {id: pocket, mask_a: ':311&!@H=', mask_b: ':1-310&!@H=', cutoff: 4.5}
secondary_structure: {mask: ':1-310'}
correlation: {mask: ':1-310@CA'}
```

The masks and cutoffs above are examples. mdflow has no default cutoffs, so
take the hydrogen-bond and shell criteria from the definition you will cite.

- `hbonds` (cpptraj `hbond`): for each donor–hydrogen–acceptor triple, the
  fraction of analyzed frames in which it is formed, with its mean distance and
  angle. With `bridging_water_mask`, bonds between the solute masks and water
  and the residue pairs bridged by one water are listed separately.
- `water_sites` (cpptraj `watershell`): the number of waters within
  `first_shell` of the site atoms, and between `first_shell` and `second_shell`,
  in every frame.
- `radius_of_gyration` (cpptraj `radgyr`, mass-weighted) and `sasa` (cpptraj
  `surf`, the LCPO approximation). `sasa` is the contribution of `mask` to the
  surface of `solute_mask`; when `mask` is a small part of the solute, the value
  can be negative ([cpptraj `surf`](https://amberhub.chpc.utah.edu/surf/)). Atom
  types for which cpptraj used default LCPO parameters are listed in
  `result.json`.
- `contacts` (cpptraj `nativecontacts`): atom pairs of the two masks within
  `cutoff`. `native` counts the pairs that are also in contact in the reference
  structure; `total` adds the others.
- `secondary_structure` (cpptraj `secstruct`, DSSP): the fraction of residues
  in each class per frame, and per residue over the frames.
- `correlation` (cpptraj `matrix correl`): the cross-correlation of the atomic
  displacements after the fit, written per replica to `correlation.dat`. A
  selected atom that does not move after the fit is an error.

Series are in `frames.json` and `frames.csv` (`measures`), summaries in
`result.json`, and both reports show a figure or table for each.

## Energy and density series

To check temperature, density and energies over the analyzed window, list the
MD output files of each replica and set the block size in records:

```yaml
replicas:
  - id: rep01
    # stage, status and trajectories as above
    energy_outputs: [rep01/f_pr/md1.out, rep01/f_pr/md2.out]
energy_block_size_records: 100
```

The energy records (`NSTEP = …`, before the averages block) whose time lies in
the analyzed window are written to `replica_NNN/thermo.csv` and summarized:
temperature, total and potential energy, volume and density. Times must
increase across the listed files.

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

The energy terms of the summary (van der Waals, electrostatic, polar and
non-polar solvation, gas and solvation totals) are read together with
`DELTA TOTAL`. To add per-residue contributions, give the per-residue
decomposition file next to `path`:
`decomp_path: rep01/g_mmpbsa/DECOMP_MMPBSA_PER_RESIDUE.dat`
(`mmpbsa.decomp: [2]`, see [run_mmpbsa.md](run_mmpbsa.md)); pairwise
decompositions are not read. The reports list the residues with the largest
contributions.

## Averages and their errors

`result.json` gives two kinds of standard error. Report which one you use.

- `correlated_error` is the standard error of a time average within one
  replica, from the statistical inefficiency g of the series: SE = SD √(g/N).
  g comes from the autocorrelation function, summed until it first drops to
  zero. The estimate assumes a stationary series much longer than its
  correlation time; a drifting series gives a large g and few effective
  samples, and a constant or very short series is reported as not estimated.
- `across_replicas` compares replicas: each included replica contributes one
  time average per quantity (RMSD, observables, NAC fraction, optional
  measurements, energy series, MM/PBSA terms, hydrogen-bond fractions). The
  mean, sample SD and SE = SD/√n treat a replica as one sample. A hydrogen
  bond absent from a replica counts as zero there. With one replica no SE is
  given.

Block averages remain as a description of time behavior; like the two
standard errors, they do not establish convergence. RMSF is also given per
residue (`rmsf_by_residue`), and PCA reports the fraction of the variance each
retained component explains (`explained_fraction`).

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
[PCA](https://amberhub.chpc.utah.edu/introduction-to-principal-component-analysis/);
cpptraj, [Roe and Cheatham 2013](https://doi.org/10.1021/ct400341p); LCPO
surface areas, [Weiser et al. 1999](https://doi.org/10.1002/(SICI)1096-987X(19990130)20:2%3C217::AID-JCC4%3E3.0.CO;2-A);
DSSP, [Kabsch and Sander 1983](https://doi.org/10.1002/bip.360221211);
statistical inefficiency, [Chodera et al. 2007](https://doi.org/10.1021/ct0502864).
