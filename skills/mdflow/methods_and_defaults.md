# Methods and default values

Source file names below are repository paths, not bundle-relative links. For an installed package, locate a module with `python -c "import inspect, mdflow.defaults as m; print(inspect.getfile(m))"`; the corresponding modules ship in the package.

Model choices have literature support; run lengths and acceptance bounds are
mdflow protocol or engineering choices. Neither category establishes accuracy
or convergence for a new system. Numerical MD/MM/PBSA defaults come from
`src/mdflow/defaults.py`; analysis and sampling
also require explicit inputs, as described below.

## Models and primary references

| Choice | Evidence and source |
|---|---|
| Protein: `ff19SB` | Amino-acid-specific backbone parameters fitted to quantum-mechanical (QM) energy surfaces in solution. [Tian et al., 2020](https://doi.org/10.1021/acs.jctc.9b00591), PDF pp. 1 and 21 (journal pp. 528 and 548), recommend OPC among the water models tested. [Amber25](https://ambermd.org/doc12/Amber25.pdf#page=32), §3.1.1, p. 32, also recommends ff19SB/OPC. Implemented in `DEFAULT_FORCEFIELD`. |
| Water: `opc`, `OPCBOX`, `frcmod.opc` | OPC is a rigid four-site water model with three charge sites. [Izadi et al., 2014](https://doi.org/10.1021/jz501780a), PDF pp. 3–4, Tables 2–3 on p. 4 (journal p. 3866), define its parameters and bulk-water tests. Implemented in `DEFAULT_FORCEFIELD`, with `frcmod.ionslm_126_opc` for ions. |
| Non-standard organic molecule preparation: GAFF2/ABCG2 | [He et al., 2020](https://doi.org/10.1063/5.0019056), PDF pp. 4 and 6–7, introduce bond-charge correction (BCC) parameters fitted for GAFF2; [He et al., 2025](https://doi.org/10.1021/acs.jctc.5c00038), PDF pp. 2–4, expand their coverage. Amber25, chapter 16, p. 313, recommends GAFF2/ABCG2 among efficient charge/force-field combinations. `DEFAULT_FORCEFIELD.general` selects GAFF2; ABCG2 is the preparation recipe in [forcefield_setup.md](forcefield_setup.md), not an automatic charge-assignment setting in the MD driver. |

Requested alternatives remain available: HF/6-31G(d) RESP with GAFF2 or GAFF,
or AM1-BCC with GAFF (`-c bcc -at gaff`, `parmchk2 -s gaff`,
`forcefield.general: gaff`). Amber25, chapter 16, pp. 313–316, supports these
pairings. RESP is an electrostatic-potential (ESP) fit with charge restraints
([Bayly et al., 1993](https://doi.org/10.1021/j100142a004), PDF p. 1).
AM1-BCC adds fitted bond-charge corrections to AM1 population charges
([Jakalian et al., 2002](https://doi.org/10.1002/jcc.10128), PDF p. 2,
Eq. 1); raw AM1 Mulliken charges are a different choice. Keep the selected
charges, atom typing, and bonded terms together.

PySCF supports [Hartree–Fock](https://pyscf.org/user/scf.html) and
[electrostatic-potential evaluation](https://pyscf.org/_modules/pyscf/tools/cubegen.html#mep).
It is a feasible HF/ESP backend, but this skill supplies no verified PySCF-to-RESP
adapter. A cube grid is not a Merz–Kollman fitting surface. Grid/radii, units,
conformers, charge/equivalence constraints, and export to the RESP fitter need
validation before claiming equivalence to the documented Gaussian route.

## Benchmark scope

He 2025 Table 2 (PDF p. 2; journal p. 3033) reports the following hydration
free-energy errors for **642 neutral FreeSolv v0.52 solutes** with GAFF2 and
TIP3P water (water choice: Methods, PDF p. 3). MUE is mean unsigned error;
RMSE is root-mean-square error. All values are in kcal/mol.

| Charge model | MUE | RMSE |
|---|---:|---:|
| RESP | 1.06 | 1.48 |
| ABCG2 | 0.57 | 0.99 |
| AM1-BCC | 1.22 | 1.71 |

These are development-benchmark results. He 2020 §II.D (PDF p. 6) adjusts BCCs
against hydration errors in the evaluated set. He 2025 Results (PDF p. 4)
likewise tunes BCCs to representative hydration data before evaluating all
FreeSolv molecules. Thus the 642-solute aggregate includes fitting targets;
it is not an independent held-out test. The main text does not enumerate the
exact fitting subset. Its ATB3.0 comparison also overlaps FreeSolv: 583 of
685 solutes; the 102 outside FreeSolv have MUE 0.74 and RMSE 1.04 kcal/mol
(He 2025, PDF p. 6).

He 2025 explicitly places zwitterionic and larger charged-molecule
parameterization outside its scope (PDF p. 9). Neutral-solute hydration errors
do not validate NADP³⁻, enzyme-bound cofactors, or universal superiority over
RESP. The TIP3P benchmark also does not establish those errors for OPC.
Assess the actual chemical state and force-field/water combination separately.

## MD protocol defaults

These are starting protocols for staged preparation and reproducible execution,
not literature-derived optimal durations. Source: `DEFAULT_SOLVENT`,
`DEFAULT_REPLICAS`, `DEFAULT_MIN`, `DEFAULT_EQUIL`, `DEFAULT_REST_PR`,
`DEFAULT_PRE_PR`, and `DEFAULT_PROD` in `src/mdflow/defaults.py`.

| Setting | Default and interpretation |
|---|---|
| Solvent padding and salt | `buffer_A: 10.0` Å; `ion_concentration: 0.15` M; Na⁺/Cl⁻. Geometry and solution-condition choices; use the study's conditions when different. |
| Replicas | 3, each with independent minimization/equilibration from one topology. Three runs allow comparison between runs; they do not prove adequate sampling. |
| Minimization | Two stages, `maxcyc: 500`, `ncyc: 100` each; initial solvent-only `ibelly: 1`, `bellymask: ':WAT,Na+,Cl-'` (extended by the other water and salt names of the topology), followed by the full system. A clash-relief budget, not a minimum-energy convergence claim. |
| Integration and controls | `dt: 0.002` ps (2 fs), `cut: 10.0` Å, `gamma_ln: 2.0` ps⁻¹, `barostat: 2` (Monte Carlo). The MD templates use SHAKE for bonds involving hydrogen (`ntc=2`, `ntf=2`), Langevin temperature control (`ntt=3`), and isotropic NPT (`ntp=1`) after NVT heating. |
| Heating | `temp_init: 100.0` K → `temp_final: 300.0` K; `nvt_steps: 100000` = 200 ps. |
| NPT equilibration | `npt_steps: [5000, 95000, 50000, 50000, 50000, 50000, 50000, 50000]` = 10 + 190 ps + 6 × 100 ps; including heating, 1 ns total. |
| Positional restraints | Heating/NPT weights `[10, 10, 10, 5, 2, 1, 0.5, 0.2, 0.1]` kcal mol⁻¹ Å⁻²; mask `:1-{n_solute_residues} & !@H=`. The weights form a release protocol, not NAC criteria. |
| Equilibration output | `keep_trajectories: true`; `ntwx: 5000` steps = 10 ps/frame; `ntpr: 50000`, `ntwr: 50000` steps. Default NPT stages save 80 frames. |
| Restrained exploration | `enabled: true`; `total_steps: 25000000` = 50 ns, `split_segments: 10` = 5 ns/segment; full reaction restraints, no positional restraints. |
| Gradual reaction-restraint release | `enabled: true`; scales `[1, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01]`; `steps_per_rung: 715000` = 1.43 ns/rung; 7 rungs = **10.01 ns**. Each factor multiplies the original force constants. |
| Unrestrained production | `total_steps: 100000000` = 200 ns; `split_segments: 20` = 10 ns/segment; `restraints: false`. |
| Restrained/release output | `ntpr: 5000`, `ntwx: 5000` steps (10 ps); `ntwr: 500000` steps (1 ns). |
| Production output | `ntpr: 25000`, `ntwx: 25000` steps (50 ps); `ntwr: 500000` steps (1 ns). |
| Later-stage temperature and numerical tolerances | `temp: null` inherits `equilibrate.temp_final`; `tol: 1e-6`, `dsum_tol: 1e-6` are SHAKE/PME numerical tolerances in AMBER's conventions, not bounds on scientific error. |

The restraint/release stages are skipped without configured reaction restraints.
See `src/mdflow/equilibrate.py`,
`src/mdflow/restrained.py`,
`src/mdflow/production.py`, and the
`src/mdflow/templates/pr.in.j2` for application of these
settings. The **3 replicas × 10 ns per system** functional-validation protocol
uses explicit overrides and independent minimization/equilibration. It does not
replace the 3-replica/200 ns production, 50 ns restraint, or 10.01 ns release
defaults. Completed validation coverage belongs in repository `benchmark.md` (also installed under `share/mdflow/`).
AMBER defines the temperature/pressure controls in its sander input reference
(Amber25, pp. 402–405) and the PME direct-sum tolerance on p. 423.

## Equilibration acceptance diagnostics

Source: `DEFAULT_GATE` and `src/mdflow/gate.py`.
The check is enabled by default. These bounds detect selected setup or execution
problems; they are engineering diagnostics, not convergence or accuracy tests.

| Criterion | Exact default check |
|---|---|
| Temperature | `abs(T_end − temp_final) < 15.0` K; last instantaneous temperature of the final equilibration stage, not a mean. |
| CA drift | Fitted solute Cα (`CA`) RMSD **< 2.0 Å**, final equilibration restart versus `b_min/min2.rst7`. |
| Charge | `abs(sum(atom charges)) < 0.001` elementary charges for the solvated topology. This checks net neutrality, not the correctness of each partial charge. |
| Saved frames | **≥ 50** frames across NPT equilibration stages; a storage/inspection minimum, not 50 independent samples. |

The gate also checks the positional-restraint mask and emitted/traced restraint
counts. Trace existence does not show that a restraint window was occupied.
NAC occurrence requires its own cited chemical definition and unrestrained MD.
Record any changed bound, disabled check, and measured result with its reason.

## MM/PBSA defaults and interpretation

MM/PBSA is an end-state solvent-model estimate of complex minus receptor minus
ligand, not a reaction barrier. See
[Miller et al., 2012](https://doi.org/10.1021/ct300418h), PDF pp. 1–3 and 5
(journal pp. 3314–3316 and 3318), and Amber25 §39.1–39.2, pp. 899–901.
PB/GB decomposition depends on a nonlocal dielectric boundary, so residue terms
are not independent mutation effects or rigorously additive pair interactions.

Source: `DEFAULT_MMPBSA`, `src/mdflow/mmpbsa.py`, and
`src/mdflow/templates/mmpbsa.in.j2`.

| Setting | Runtime default |
|---|---|
| Method | **`gb`**, not `pb`; `igb: 8` (GB-Neck2), `radii: mbondi3`. Amber25 §4.1, p. 67, recommends this radii/model pair. |
| Frames | `startframe: 1`, `endframe: null` = actual last production frame, `interval: 1`. All saved production frames; no decorrelation is implied. |
| Salt and stripping | `saltcon: 0.15` M; `strip_mask: ':WAT,Na+,Cl-'` (extended likewise). Confirm the receptor/substrate/cofactor partition and any retained ions. |
| Decomposition/output | `decomp: [2, 4]` (per-residue and pairwise); `verbose: 1`, `keep_files: 0`; template `dec_verbose=0`. |
| PB when explicitly selected | `indi: 1.0`, `exdi: 80.0` (relative dielectric constants); `radiopt: 0`, `inp: 2`, `scale: 2.0` grid points/Å, `fillratio: 4.0`, `linit: 1000` iterations, `radii: mbondi`; `istrng` receives `saltcon` in M. |
| Entropy | The runtime template requests no entropy calculation. Analysis parses `DELTA TOTAL`, requires an explicit entropy declaration, and rejects `entropy: included`; report separate entropy estimates separately. |

GB is the computationally cheaper starting protocol, with PB available on
request; Miller 2012 §3.5 (PDF p. 5) recommends beginning decomposition with GB
because PB is expensive. This does not establish a universal accuracy ranking.
Output SD/SE labels are preserved by the parser; correlated frames do not become
independent observations because an SE is printed.

## Analysis, sampling, and reporting choices

Sources: `src/mdflow/analysis.py`,
`src/mdflow/clustering.py`,
`src/mdflow/nac_statistics.py`,
`src/mdflow/distributions.py`,
`src/mdflow/sampling.py`,
`src/mdflow/cli.py`, and
`src/mdflow/report.py`.

- Masks, reference frame, trajectory start/end/stride, time origin/interval,
  `block_size_frames`, and `pca.components` require explicit values. The
  100-frame blocks and 3 components in [analysis.md](analysis.md) are examples.
- Frames are imaged, protein-fitted to one reference, then used for protein and
  substrate RMSD without a separate substrate fit; RMSF is measured after fitting.
  PCA uses pooled included frames, one mean, unweighted Cartesian coordinates in
  Å, SVD, and covariance denominator `N−1`. Unequal trajectory lengths receive
  unequal frame weight. Block means are descriptive; the final partial block is
  marked, and no convergence decision is calculated.
- Standard errors are of two kinds. Within a replica, SE = SD √(g/N) with the
  statistical inefficiency g from the autocorrelation function summed to its
  first non-positive value ([Chodera et al. 2007](https://doi.org/10.1021/ct0502864));
  dihedrals use deviations from the circular mean. Across replicas, each
  included replica contributes one time average and SE = SD/√n with the sample
  SD. Neither is calculated by pooling frames of different replicas.
- Hydrogen bonds, water shells, radius of gyration, surface area, contacts,
  secondary structure and displacement correlations are measured by cpptraj
  ([Roe and Cheatham 2013](https://doi.org/10.1021/ct400341p)) with the masks and
  cutoffs given in the analysis YAML; there are no default cutoffs. Surface
  areas use LCPO ([Weiser et al. 1999](https://doi.org/10.1002/(SICI)1096-987X(19990130)20:2%3C217::AID-JCC4%3E3.0.CO;2-A))
  and secondary structure DSSP ([Kabsch and Sander 1983](https://doi.org/10.1002/bip.360221211)).
  The second water shell is the count between the two cutoffs.
- RMSD clustering runs cpptraj `cluster` on the frames of all included
  replicas with the method, cluster count and cutoffs given in the analysis
  YAML; there are no defaults. The distance is the RMSD of the selected atoms
  after the common fit, with no further fit unless `fit: true`. `kmeans`
  starts from frames chosen far apart and uses no random numbers. The
  representative of a cluster is the frame with the smallest summed distance
  to its other frames (with `sieve`, the frame closest to the centroid). The
  Davies–Bouldin index and the pseudo-F statistic are reported for comparing
  settings ([Shao et al. 2007](https://doi.org/10.1021/ct700119m)).
- `nac_variants`, `nac_statistics` and `distributions` are optional, and
  their numbers have no defaults. The NAC interval is a percentile bootstrap
  over time blocks
  ([Grossfield et al. 2019](https://doi.org/10.33011/livecoms.1.1.5067)):
  consecutive blocks of `block_frames` frames (a shorter last block is kept)
  from all included replicas are drawn with replacement, and each resample gives the hits over the frames
  drawn. Free energies are −RT ln p for a NAC fraction p and −RT ln(P/P_max)
  for a bin of a joint distribution, with
  R = 1.987204259 × 10⁻³ kcal mol⁻¹ K⁻¹ and the declared `temperature_K`. A
  NAC visit is a run of consecutive NAC frames, so an excursion shorter than
  the frame spacing is not resolved.
- Sampling requires `--method`, `--count`, and `--seed`; there are no default
  values for them. `uniform` selects evenly spaced eligible frame indices
  (the middle index for one frame). `cluster` uses seeded k-means in retained
  shared-PC space, farthest-first initialization after the seeded first center,
  and at most 300 iterations. It returns actual frames nearest centroids.
  The 300-iteration limit is an algorithmic safeguard. `spread` ranks each
  named observable among the eligible frames (ties share the mean rank; a
  dihedral is ranked by its deviation from the circular mean), takes the frame
  nearest the point where every observable is at its median, and then
  repeatedly the frame whose nearest taken frame is farthest away. `rmsd` takes the representative frames of the
  largest clusters of one `clustering` entry. `--nac-only`, `--per-replica`
  and `--closest-waters` default off;
  the snapshot mask comes from the explicit `masks.snapshot` selection.
- Reports use analyzed data and preserve method, partition, entropy, replica,
  and snapshot provenance. Supply the scientific interpretation, cite the
  primary methods actually used, and state each case-specific override with its
  value, units, source or practical reason, and effect on the comparison.
  Neither a generated report nor selected snapshots establish convergence.
