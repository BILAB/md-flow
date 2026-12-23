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
fit protein and measure substrate using the same transform. For periodic inputs,
cpptraj repairs bonds across the box before imaging the reference and the frames.
Within each replica, supply only trajectories with box data or only trajectories
without box data.
Hydrogen bonds and water bridges use the nearest periodic image. Empty selections,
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

## NAC variants and pooled statistics

To show how the NAC fraction depends on its definition and to put an interval
on it, add `nac_variants`, `nac_statistics` or both next to `nac`:

```yaml
temperature_K: 300       # temperature of the analyzed runs
nac_variants:
  - id: distance_only
    source: distance criterion of the cited definition, without the angle
    criteria:
      - {observable: attack_distance, op: '<=', value: 3.5}
nac_statistics: {block_frames: 500, resamples: 20000, seed: 17, confidence: 0.95}
```

The numbers above are examples; mdflow has no defaults for them.

`nac_variants` applies further definitions to the same frames as `nac`. Each
entry takes a unique `id`, its own `source`, and `criteria` or `any_of` as in
`nac`. The NAC fraction depends on the cutoffs: for the chorismate to
prephenate reaction, varying the distance cutoff from 3.3 to 3.9 Å and the
allowed angle deviation from 10° to 30° changed the free energy of forming the
NAC by up to 4 kcal/mol
([Hur and Bruice 2003](https://doi.org/10.1073/pnas.1534873100)).
A variant is counted per replica like `nac`: its count, fraction and blocks
are in `result.json`, and its hits in `frames.json` and the
`nac_variant_<id>` column of `frames.csv`. `--nac-only` and `frames: nac`
keep using `nac`.

`nac_statistics` pools the frames of the included replicas and requires
`temperature_K` and `nac` with `occurrence: true`. For `nac` and each variant
it reports:

- The pooled fraction p with a block-bootstrap interval. Each continuous
  segment is cut into blocks of `block_frames` frames, and the
  blocks of all replicas are drawn with replacement, as many as there are,
  `resamples` times. The interval covers the central `confidence` share of the
  resampled fractions
  ([Grossfield et al. 2019](https://doi.org/10.33011/livecoms.1.1.5067)).
- −RT ln p in kcal/mol at `temperature_K`: the free energy of forming the NAC
  relative to all analyzed frames, with the interval converted in the same
  way (`null` where p is zero). When no frame is a NAC,
  `free_energy_limit_kcal_mol` gives −RT ln(1/N) for the N pooled frames, the
  largest value that N frames can resolve.
- The visits of each replica. A visit is a run of consecutive NAC frames and
  lasts its number of frames times the frame spacing. `result.json` gives the
  number of visits, the entries into and exits from the NAC, and the mean,
  median and longest dwell, censored visits included; `nac_visits.csv` lists
  every visit. A visit touching either end of a segment is censored because its
  full length is unknown. A gap or change in frame spacing starts a new segment.
  Segments with one frame have no dwell estimate.

Set `block_frames` well above the statistical inefficiency g of the NAC
series ([Averages and their errors](#averages-and-their-errors)), which
`result.json` lists for each replica next to the interval: with blocks shorter
than the correlation time, the interval underestimates the uncertainty.
Both reports show the pooled values in the table "NAC population" and the
visits in the table "NAC visits".

## Joint distributions

To see where the frames lie on two observables at once, such as an attack
distance and an attack angle, list entries under `distributions`:

```yaml
temperature_K: 300
distributions:
  - id: attack
    x: attack_distance
    y: attack_angle
    bins: [40, 36]
    x_range: [2.5, 6.5]     # optional
    y_range: [60, 180]      # optional
```

Each entry bins the frames of all included replicas on the two observables
named by `x` and `y`. `bins` gives the number of bins along x and y and has no
default. Without a range, an axis spans the values found (−180° to 180° for a
dihedral). Frames outside a given range are counted in `frames_outside` and
belong to no bin.

`distribution_NNN.csv` lists every bin with its edges, its number of frames,
its fraction P of the analyzed frames, and −RT ln(P/P_max) in kcal/mol at
`temperature_K`, where P_max is the fraction in the most populated bin. An
empty bin has no free energy. Both reports draw the two maps and mark the
`nac` criteria on these observables with solid lines and the criteria of the
variants with dashed lines.

Read the free energies only for unrestrained production: a restraint shifts
the distribution toward its target.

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
  angle. With `bridging_water_mask`, the residue pairs bridged by one water are
  listed as well. The bonds between the solute masks and water are not in
  `result.json`; cpptraj writes them to `replica_NNN/hbond_N_solvent.dat`, where
  N counts the `hbonds` entries from 0.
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

## RMSD clustering

To group the analyzed frames into structural states, list entries under
`clustering`. Each entry clusters the frames of all included replicas together
by the RMSD of the atoms in `mask`, and names one frame of the trajectory as
the representative of each cluster.

```yaml
clustering:
  - id: pose               # where the substrate sits in the fitted protein
    mask: ':311&!@H='
    method: hierarchical
    linkage: average
    clusters: 5
  - id: nac_pose           # the same atoms, NAC frames only
    mask: ':311&!@H='
    method: dbscan
    epsilon: 1.0
    min_points: 10
    frames: nac
```

The mask and the numbers above are examples. The coordinates are compared as
they are after the fit to the common reference (`masks.fit`), so the RMSD
measures how far the selected atoms moved relative to the atoms of `masks.fit`.
With `fit: true` the selected atoms (three or more) are superimposed on each
other before each comparison, and the RMSD measures only the change of their
shape.

The methods are those of [cpptraj `cluster`](https://amberhub.chpc.utah.edu/cluster/):

| `method` | keys | how the frames are grouped |
| --- | --- | --- |
| `hierarchical` | `linkage` (`average`, `complete` or `single`), and `clusters`, `epsilon` or both | The two closest clusters are merged until `clusters` remain or the closest two are more than `epsilon` Å apart |
| `kmeans` | `clusters` (2 or more) | Each frame joins the nearest of `clusters` centroids. The first centroids are frames chosen far apart, without random numbers |
| `dbscan` | `epsilon`, `min_points` | A frame with at least `min_points` other frames closer than `epsilon` Å starts or extends a cluster; frames in sparse regions belong to no cluster and get the number −1 |

mdflow has no default method, cluster count or cutoff. Two more keys are
optional. `frames: nac` clusters only the frames that pass the `nac` criteria.
`sieve: n` clusters every n-th frame and then assigns each remaining frame to
the cluster with the closest centroid (for `dbscan`, to a cluster whose
centroid is closer than `epsilon`, or to none); use it when the pairwise
distances of all frames do not fit in memory.

`result.json` lists the clusters of each entry under `clustering`, numbered
from 0 in order of decreasing size: the number of frames, its fraction of the
frames given to the clustering, the count per replica, the mean distance
between the frames of the cluster, the silhouette, and the representative frame
with its replica, native frame number and time. The representative is the frame
with the smallest summed distance to the other frames of its cluster (with
`sieve`, the frame closest to the centroid). The cluster number of every
clustered frame is in `frames.json` and in the `cluster_<id>` column of
`frames.csv`, the cpptraj output in `clustering_NNN/`, and both reports show a
table and a plot of the cluster number against time for each entry.
If DBSCAN assigns every frame to noise, the output records zero clusters,
labels each selected frame as noise, and gives the reason.

To choose the number of clusters or the cutoff, give several entries and
compare the Davies–Bouldin index (`dbi`, lower for better separated clusters)
and the pseudo-F statistic (`psf`, higher for better separated clusters) that
`result.json` reports for each ([Shao et al. 2007](https://doi.org/10.1021/ct700119m)).
A cluster that only one replica visits shows that the replicas sampled
different regions; its fraction is not a population.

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

The analysis writes the instantaneous MD output records (`NSTEP = …`) inside
the selected time windows to `replica_NNN/thermo.csv`. It summarizes temperature,
total and potential energy, volume, and density. Times must increase across
the listed files. The energy and coordinate output intervals can differ.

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

Replica averages group results by solvent model and settings, energy units and
terms, receptor and substrate selections, and decomposition. A single global
result path is accepted only for a single included replica.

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
  The autocorrelation uses frame pairs from the same continuous segment.
  The sum for g stops at the first lag with a nonpositive correlation.
  The estimate assumes a stationary series much longer than its
  correlation time; a drifting series gives a large g and few effective
  samples, and a constant or very short series is reported as not estimated.
- `across_replicas` compares replicas: each included replica contributes one
  time average per quantity (RMSD, observables, NAC fraction, optional
  measurements, energy series, MM/PBSA terms, hydrogen-bond fractions). The
  mean, sample SD and SE = SD/√n treat a replica as one sample. A hydrogen
  bond absent from a replica counts as zero there. With one replica no SE is
  given.

For the NAC fraction of the pooled frames, `nac_statistics` adds an interval
([NAC variants and pooled statistics](#nac-variants-and-pooled-statistics)).

Block averages remain as a description of time behavior; like the two
standard errors, they do not establish convergence. RMSF is also given per
residue (`rmsf_by_residue`), and PCA reports the fraction of the variance each
retained component explains (`explained_fraction`).
With one analyzed frame, `pca.json` gives the reason PCA is unavailable.
Use `--method uniform` to sample that frame.

## Sampling and delivery

```bash
mdflow analyze -a analysis.yaml -o analysis
mdflow sample -a analysis -o snapshots --method uniform --count 5 --seed 17
mdflow sample -a analysis -o cluster_snapshots --method cluster --count 5 --seed 17
mdflow sample -a analysis -o nac_snapshots --method cluster --count 5 --seed 17 --nac-only
mdflow sample -a analysis -o pose_snapshots --method rmsd --clustering pose --count 3 --seed 17
mdflow sample -a analysis -o spread_snapshots --method spread --observable attack_distance --observable attack_angle --count 5 --seed 17 --nac-only
mdflow sample -a analysis -o site_snapshots --method uniform --count 2 --seed 17 --per-replica --closest-waters 20 --closest-to ':311' --water-mask ':WAT'
mdflow report -a analysis -o report.html --snapshots snapshots
```

Outputs must be new. A requested NAC sample with too few eligible native frames
fails rather than silently relaxing the criteria. PCA-space cluster sampling
uses one common basis; representatives are actual frames. `--method rmsd`
takes the representative frames of the `--count` largest clusters of the
`clustering` entry named by `--clustering`; with `--nac-only`, every
representative must be a NAC frame, which `frames: nac` guarantees. Preserve every
source trajectory/frame/time/replica/stage, method, seed, hash and atom mapping.
Explicit snapshot masks retain the waters/cofactors needed downstream.

`--method spread` covers the range of the observables named by `--observable`.
Every value is replaced by its rank among the eligible frames. In the space of
these ranks, the first frame taken is the one nearest the point where every
observable is at its median, and each further frame is the one whose nearest
already-taken frame is farthest away. `--per-replica` takes
`--count` frames from each included replica instead of from all of them
together; it does not combine with `--method rmsd`.

`--closest-waters N` adds to each snapshot the N water molecules of
`--water-mask` closest to the atoms of `--closest-to` in that frame (cpptraj
`closest`, measured from the first atom of each water, the oxygen in AMBER
water models). The manifest lists the waters selected in each frame and their
distances. `atom_mapping.json` maps the atoms of each snapshot separately.
Waters already in the snapshot mask are kept and do not
count toward N. The command stops when one of the closest waters lies across
the periodic boundary after imaging; set `imaging.anchor_mask` to atoms at the
site in that case.

Pair each restart with the file in its `topology` field. Snapshots share
`selected.parm7` when their atom order and parameters match. A snapshot
with a different atom order or parameters has its own topology. The manifest's `atoms`
and `atom_mapping.json` index this complete coordinate/topology order, including
virtual sites. CPPTRAJ's default PDB export omits extra points; treat the PDB as
a physical-atom visualization export and verify its atom identities against the
non-virtual topology atoms. Do not pair it directly with the full topology by row.
See the [CPPTRAJ PDB writer](https://github.com/Amber-MD/cpptraj/blob/master/src/Traj_PDBfile.cpp).

Reports share source data and produce HTML, Markdown and portable assets.
If no installed font covers the replica names, the plots use labels such as
`rep1` and the report lists the corresponding names.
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
