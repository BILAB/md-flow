# Validation record

What has been run to check mdflow, where, with which versions, and what it
showed. Each entry lists what was **not** checked. Add an entry for every new
engine, platform or release candidate; do not edit old entries except to correct
facts.

## 2026-11-28 — OpenMM engine (CPU), parity with sander

**Scope.** `md.engine: openmm` on OpenMM's CPU platform: single-point and
restraint-energy parity with sander, and the full stage chain on the 1UBQ example
with a distance restraint, including resume, the gate, production joining and
`mdflow analyze`.

**Environment.** macOS 26.5.2, Apple M1; conda-forge Python 3.12.16, OpenMM 8.4.0
(platforms Reference, CPU, OpenCL), AmberTools 26.0 (sander, tleap, cpptraj),
GROMACS 2026.3, ParmEd 4.3.1, NumPy 2.5.5, SciPy 1.18.1. mdflow 0.2.0.dev0 on
branch `feature/openmm-engine`.

### 1. Single-point parity (`tests/integration/test_openmm_parity.py`)

ACE-ALA3-NME in an 8 Å OPC box with Na⁺/Cl⁻ (2464 atoms), ff19SB, 9 Å cutoff,
no constraints. Positional restraints (5 kcal/mol/Å², 42 solute atoms, reference
shifted 0.3 Å) and three NMR restraints chosen to hit the upper linear tail, the
lower linear tail and an angle parabola.

| term (kcal/mol) | sander | OpenMM (Reference/CPU) |
| --- | --- | --- |
| RESTRAINT total | 134.8873 | 134.8873 |
| — NMR distance (2) | 46.660 | 46.660 (39.3665 + 7.2933) |
| — NMR angle | 69.328 | 69.3276 |
| — positional | 18.899 (by difference) | 18.9000 (= 42 × 5 × 0.3²) |
| force-field energy (EAMBER) | −5746.7725 | −5747.0539 (PME tol 5e-4); −5747.4976 (1e-5) |

Restraint energies agree to the printed precision. The force-field energy differs
by 0.28 kcal/mol (0.005 %), within the difference expected between sander's and
OpenMM's PME settings; the test requires 1e-3 kcal/mol for restraints and 0.05 %
for the force-field energy.

### 2. Stage chain on 1UBQ (OpenMM, CPU platform)

`examples/1ubq_protein/complex.cif`, 1 replica, OPC, 22,479 atoms; restraint
`11@NZ`–`34@CD` (r2 2.5, r3 4.5, r4 8.0 Å, k 2); deliberately short stages:
minimisation 50 + 50 cycles, NVT 400 steps + NPT 2 × 200, rest_pr 400 steps in 2
segments, pre_pr 2 rungs × 200 (scale 1.0, 0.1), production 1000 steps in 2
segments; `ntwx` 100, seed 1234, gate disabled for the run.

```bash
mdflow run -c system.yaml -w run --to production      # exit 0, 66 s wall
mdflow run -c system.yaml -w run --to production      # every stage "already finished"
mdflow gate -c system.yaml -w run
mdflow analyze -a analysis.yaml -o analysis           # status: complete
```

Checked from the outputs:

- `mdflow status`: minimize, equilibrate, rest_pr, pre_pr, production all true.
- min1 (`ibelly`): maximum solute displacement 0.0 Å, solvent up to 2.97 Å;
  `min_summary.json` read the FINAL RESULTS block (50 cycles, stopped at maxcyc).
- NVT `TEMP0` ramp 100 → 300 K applied (instantaneous T 96.6 → 185.4 K over
  0.8 ps with γ = 2 ps⁻¹).
- Restart times continue across stages and segments (c_eq 1.6 ps → rest_pr 2.4
  → pre_pr 3.2 → production 4.2, 5.2 ps); production segment checks (final NSTEP,
  restart time, native frame times) passed and the joined `f_pr/md.nc` has 10
  frames read by cpptraj.
- pre_pr rungs used `rk2` 2 and 0.2; restraint traces have one column per
  restraint; the gate parsed `.out`, traces and trajectories (temperature and frame
  count FAIL as expected for 0.8 ps stages; drift, charge, restraints PASS).
- `run_record.jsonl` records the OpenMM argv (platform, precision, nonbonded, PME
  tolerance) for each segment.
- `mdflow analyze` completed RMSD, RMSF, PCA and a distance observable on the
  OpenMM production trajectory.

### 3. The same chain with sander (reference)

The identical `system.yaml` with `md.engine: sander` (serial sander, same CPU)
also finished every stage (exit 0, 338 s wall vs 66 s for OpenMM CPU). Averages
printed by each engine:

| | OpenMM | sander |
| --- | --- | --- |
| min1 / min2 final energy (kcal/mol, 50 cycles each) | −79524 / −83836 | −85703 / −86131 |
| c_eq md3 ⟨T⟩ (K) | 269.7 | 273.5 |
| rest_pr md2 ⟨T⟩ (K) | 293.4 | 295.0 |
| production md2 ⟨T⟩ (K) / ⟨EPtot⟩ (kcal/mol) | 302.2 / −71461 | 301.1 / −71181 |

The runs are a few picoseconds long and start from different minimised
structures, so they show that both engines carry the chain through, not that
their ensembles agree. The minimisation energies differ because 50 L-BFGS
iterations (OpenMM) and 25 steepest-descent + 25 conjugate-gradient cycles
(sander) make different progress; this was not investigated further.

### Not checked in this entry

- OpenMM on a GPU (CUDA/OpenCL), long runs, ensemble averages (density,
  temperature, RMSD distributions) against pmemd over equilibrated runs.
- cuPotential (`md.openmm.nonbonded: cupotential`): only the configuration
  checks and the missing-plugin error are tested. NVIDIA requires driver R615+
  for GeForce cards such as the RTX 3090.
- MM/PBSA on an OpenMM trajectory (the 1UBQ example has no ligand).
- The analysis YAML requires a `substrate_rmsd` mask even for a protein-only
  system (a placeholder `:70-76&!@H=` was used).
