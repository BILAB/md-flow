# Validation record

English | [日本語](validation.ja.md)

What has been run to check mdflow, where, with which versions, and what it
showed. Each entry lists what was **not** checked. Add an entry for every new
engine, platform or release candidate; do not edit old entries except to correct
facts.

## 2026-12-27 — Preparation without GROMACS, and a restrained complex through every stage

**Scope.** Whether `prepare` builds the same system without GROMACS, and whether a
complex with a distance and an angle restraint runs through every stage, from the
minimisation to MM/PBSA.

**Environment.** Code at 640b84d. conda-forge Python 3.12, AmberTools 26.0, ParmEd
4.3.1, OpenMM 8.6.1 on the CUDA platform in mixed precision.

### 1. Preparation

1UBQ and trypsin with benzamidine (PDB 3PTB), OPC, 10 Å buffer, `ion_concentration: 0.15`.
A `gmx` that always fails was put first on the PATH, and it was not called.

| system | salt pairs, GROMACS | salt pairs, now | mol per litre of water, GROMACS | mol per litre of water, now |
| --- | --- | --- | --- | --- |
| 1UBQ | 17 | 14 | 0.184 | 0.152 |
| trypsin + benzamidine | 26 | 20 | 0.194 | 0.149 |

The charges and atom types of the solute are the same. Its coordinates differ by up
to 0.005 Å, because the GROMACS path rounded them, and the box by up to 0.0005 Å. Every
ion is at least 6 Å from the solute. The system with benzamidine was minimised,
equilibrated for 1 ns and run for 100 ps on an RTX 5070 Ti; the gate passed (299.8 K,
Cα drift 0.67 Å).

### 2. Restrained complex

The SET-domain methyltransferase BurB with L-methionine and S-adenosylmethionine
(predicted complex, 54,750 atoms), GAFF2 with ABCG2 charges, on an RTX 3090. The
restraints hold the methyl group in line for the transfer: S···CH₃ 2.8–3.6 Å and
S···C–S 150–180°, k = 20. `rest_pr` was cut to 100 ps, each rung of `pre_pr` to 20 ps
and the production to 200 ps.

| stage | S···CH₃ (Å) | S···C–S (°) | scale of the restraints |
| --- | --- | --- | --- |
| `equilibrate`, last three segments | 3.41 | 159 | 1 |
| `rest_pr` | 3.40 | 162 | 1 |
| `pre_pr`, last rung | 3.68 | 155 | 0.01 |
| `production` | 3.47 | 149 | none |

The gate passed (298.2 K, Cα drift 0.58 Å), every stage ended normally, and MM/PBSA
(igb 8, 20 frames) and both decompositions finished.

### Not checked in this entry

- The default lengths of the stages, and more than one replica.
- These stages with pmemd.

## 2026-12-07 — pmemd against the OpenMM engine (1UBQ, 3 × 10 ns each, two GPUs)

**Scope.** Whether 10 ns production runs with `md.engine: openmm` give the same
averages as runs with `md.engine: pmemd`, the comparison the earlier entries left
open, and whether the differences found depend on the time step.

**Environment.** Both conditions were run in two environments, with the code at
4443a8f.

- A: one NVIDIA GB200 GPU (compute capability 10.0) of an aarch64 node per
  condition, driver 610.57.04, on two nodes of the same model. pmemd.cuda_SPFP
  of Amber 26. conda-forge (linux-aarch64) Python 3.12.16, OpenMM 8.6.1
  (`cuda-version` 12.9), AmberTools 26.0, GROMACS 2026.3, ParmEd 4.3.1 and NumPy
  2.5.5; conda-forge has no CUDA build of OpenMM 8.4 for linux-aarch64.
- B: one NVIDIA GeForce RTX 3090 (SM 8.6), driver 595.84, both conditions on the
  same GPU. pmemd.cuda_SPFP of Amber 24. conda-forge Python 3.12.16, OpenMM
  8.4.0 (`cuda-version` 12.6), AmberTools 26.0, GROMACS 2026.3 and ParmEd 4.3.1.

In both, OpenMM ran on the CUDA platform in mixed precision and minimisation
with pmemd used pmemd.MPI on 8 processes. The single points of section 2 ran on
a CPU with sander of AmberTools 26.0 and OpenMM 8.4.0 (CPU platform). The 1 fs
runs of section 3 ran in environment A.

**System.** The 1UBQ system and settings of the 2026-11-30 long-run entry (22,479
atoms, OPC water, `replicas: 3`, production 10 ns per replica at 2 fs in 10
segments, energies and frames every 10 ps, `cut=10.0`, `gamma_ln=2.0`, Monte
Carlo barostat). The two conditions differ only in `md.engine`. Each run
built its own topology; the four files are identical apart from the date line.

### 1. Averages

The first 1 ns of each replica is discarded and the remaining 9 ns averaged, with
the criterion of the 2026-11-30 entry: the conditions agree when
|m_omm − m_pmemd| < 2 √(se_pmemd² + se_omm²), where m is the mean of the three
replica means and se their standard error; temperature and density must also
differ by less than 0.5 K and 0.002 g/cm³. Cα RMSD is to the first production
frame.

Environment A (GB200, Amber 26, OpenMM 8.6.1):

| observable | pmemd: replica means | OpenMM: replica means | Δ (omm − pmemd) | 2σ of Δ | agree |
| --- | --- | --- | --- | --- | --- |
| T (K) | 300.05, 300.09, 299.99 | 300.39, 300.54, 300.59 | 0.46 | 0.13 | **no** |
| EPtot (kcal/mol) | −71,771.5, −71,773.5, −71,783.8 | −71,980.5, −71,985.4, −71,980.8 | −205.97 | 8.26 | **no** |
| density (g/cm³) | 1.0263, 1.0263, 1.0265 | 1.0262, 1.0263, 1.0261 | −0.0002 | 0.0002 | yes |
| Cα RMSD (Å) | 1.39, 1.53, 1.40 | 1.99, 1.47, 1.58 | 0.24 | 0.33 | yes |
| K11 NZ–E34 CD (Å) | 4.95, 4.22, 7.11 | 6.90, 6.24, 3.52 | 0.13 | 2.70 | yes |

Environment B (RTX 3090, Amber 24, OpenMM 8.4.0):

| observable | pmemd: replica means | OpenMM: replica means | Δ (omm − pmemd) | 2σ of Δ | agree |
| --- | --- | --- | --- | --- | --- |
| T (K) | 299.85, 300.01, 300.07 | 300.48, 300.41, 300.38 | 0.45 | 0.15 | **no** |
| EPtot (kcal/mol) | −71,781.4, −71,782.8, −71,764.0 | −71,985.2, −71,991.5, −71,984.8 | −211.11 | 12.86 | **no** |
| density (g/cm³) | 1.0263, 1.0264, 1.0261 | 1.0262, 1.0262, 1.0261 | −0.0001 | 0.0002 | yes |
| Cα RMSD (Å) | 1.28, 1.66, 1.41 | 1.75, 0.96, 1.42 | −0.07 | 0.51 | yes |
| K11 NZ–E34 CD (Å) | 10.28, 3.51, 4.07 | 6.64, 4.47, 5.25 | −0.50 | 4.52 | yes |

The two environments give the same result. Density, Cα RMSD and the salt-bridge
distance agree. With OpenMM the printed temperature is 0.45–0.46 K higher and
the potential energy 206–211 kcal/mol (0.29 %) lower. The OpenMM runs also
reproduce the values of the 2026-11-30 entry (T 300.34–300.51 K, EPtot −71,982
to −71,991 kcal/mol).

The printed production speed of pmemd and OpenMM is 618–627 and 905–907 ns/day
in A, and 390–393 and 543–544 ns/day in B. The wall time from the end of
equilibration to the end of the 30 ns was 1 h 10 min and 50 min in A, and
1 h 53 min and 1 h 23 min in B. Both engines wrote a NetCDF restart file at the
end of every production segment.

### 2. Single points on the same frames

The restart frames at 5 and 10 ns of every replica of both conditions in
environment A (12 frames) were evaluated with sander (`cut=10.0`, `dsum_tol`
1e-6, as in the pmemd runs) and with the System the OpenMM engine builds, at the
PME tolerance of the runs (5e-4) and at 1e-6:

- EPtot, OpenMM − sander on the same frame: mean −3.2, SD 1.3, range −6.1 to
  −1.4 kcal/mol at 5e-4; mean −2.92, SD 0.08 at 1e-6. The two energy functions
  agree to 0.004 %.
- The EPtot of frames from the OpenMM runs is 209 kcal/mol lower than that of
  frames from the pmemd runs, whichever program evaluates them (six frames each).

The EPtot difference in section 1 therefore comes from the configurations the
runs visited. The engines integrate Langevin dynamics with different schemes at
the same 2 fs time step (pmemd's `ntt=3` integrator and OpenMM's
`LangevinMiddleIntegrator`), and each prints the temperature from its own
velocities.

### 3. Production at a 1 fs time step

To test whether the temperature and EPtot differences of section 1 come from
the integration schemes, both engines were also run with a 1 fs production time
step (`md.production.dt: 0.001`), 2 ns per replica in two segments. Everything
else is as above, and the stages before production keep their 2 fs time step.
Two independent sets of three replicas were run with each engine. The runs of
the first set print the energies every 10 ps, as the 10 ns runs do. Those of
the second print them every 1 ps, which gives 1,500 temperature values per
replica in place of 150. The first 0.5 ns of each replica is discarded and the
remaining 1.5 ns averaged, with the criterion of section 1.

Energies every 10 ps:

| observable | pmemd: replica means | OpenMM: replica means | Δ (omm − pmemd) | 2σ of Δ | agree |
| --- | --- | --- | --- | --- | --- |
| T (K) | 300.11, 299.75, 299.66 | 300.12, 300.41, 300.16 | 0.39 | 0.33 | **no** |
| EPtot (kcal/mol) | −71,927.5, −71,907.3, −71,926.4 | −71,955.4, −71,974.8, −71,982.0 | −50.32 | 20.60 | **no** |
| density (g/cm³) | 1.0266, 1.0260, 1.0261 | 1.0264, 1.0261, 1.0270 | 0.0002 | 0.0007 | yes |
| Cα RMSD (Å) | 1.17, 1.15, 1.19 | 1.87, 1.11, 1.21 | 0.23 | 0.48 | yes |
| K11 NZ–E34 CD (Å) | 6.71, 3.59, 4.66 | 8.01, 5.94, 4.07 | 1.02 | 2.92 | yes |

Energies every 1 ps:

| observable | pmemd: replica means | OpenMM: replica means | Δ (omm − pmemd) | 2σ of Δ | agree |
| --- | --- | --- | --- | --- | --- |
| T (K) | 300.02, 299.99, 300.05 | 300.17, 300.22, 300.20 | 0.18 | 0.05 | **no** |
| EPtot (kcal/mol) | −71,921.0, −71,928.2, −71,914.1 | −71,966.1, −71,980.9, −71,970.2 | −51.31 | 12.00 | **no** |
| density (g/cm³) | 1.0259, 1.0265, 1.0263 | 1.0265, 1.0262, 1.0259 | 0.0000 | 0.0005 | yes |
| Cα RMSD (Å) | 1.00, 1.14, 1.34 | 1.85, 1.30, 1.36 | 0.34 | 0.40 | yes |
| K11 NZ–E34 CD (Å) | 4.69, 7.46, 6.27 | 3.75, 4.31, 4.27 | −2.03 | 1.64 | **no** |

Both differences shrink at 1 fs. The EPtot difference falls from −206 kcal/mol
to −50 and −51 kcal/mol, a factor of four, as expected for an error proportional
to the square of the time step. The temperature difference falls from 0.46 K to
0.18 K in the set with 1,500 values per replica; the set with 150 values gives
0.39 K with a 2σ of 0.33 K and cannot resolve the change. Both quantities still
differ by more than 2σ at 1 fs. Density and Cα RMSD agree in both sets. The
salt-bridge distance agrees in the first set and differs in the second; its
replica means range from 3.6 to 8.0 Å over the twelve replicas, so 1.5 ns per
replica is short for it, and section 1 compares the structural observables over
10 ns.

The next table compares each engine with itself at the two time steps. The 2 fs
values are the 9 ns averages of section 1 in environment A, and the 1 fs values
are the averages over the six replicas of both sets.

| observable | engine | 2 fs | 1 fs | Δ (1 fs − 2 fs) | 2σ of Δ |
| --- | --- | --- | --- | --- | --- |
| T (K) | pmemd | 300.04 | 299.93 | −0.11 | 0.16 |
| T (K) | OpenMM | 300.51 | 300.22 | −0.29 | 0.14 |
| EPtot (kcal/mol) | pmemd | −71,776.28 | −71,920.74 | −144.46 | 10.31 |
| EPtot (kcal/mol) | OpenMM | −71,982.25 | −71,971.55 | 10.70 | 8.73 |

Most of the EPtot change is in pmemd, and the temperature change is in OpenMM.
The EPtot of pmemd is 144 kcal/mol (0.20 %) lower at 1 fs than at 2 fs, while
that of OpenMM rises by 11 kcal/mol. If the error is proportional to the square
of the time step, the value at zero time step is (4 E(1 fs) − E(2 fs)) / 3,
which gives −71,968.9 kcal/mol for pmemd and −71,968.0 kcal/mol for OpenMM,
0.9 kcal/mol apart (2σ 14.5). OpenMM prints a temperature above the 300 K
target, by 0.51 K at 2 fs and by 0.22 K at 1 fs, while pmemd prints the target
within its error at both time steps.

The differences of section 1 therefore come from the two integration schemes.
At 2 fs, pmemd's `ntt=3` integrator samples configurations of higher potential
energy, and OpenMM's `LangevinMiddleIntegrator` prints a higher temperature.

### Not checked in this entry

- Time steps below 1 fs, and the 1 fs runs in environment B.
- Ligand complexes, restrained production runs and MM/PBSA against pmemd.
- cuPotential against pmemd.

## 2026-12-03 — cuPotential on a Blackwell GPU (RTX 5080)

**Scope.** Whether the OpenMM engine and cuPotential run on a Blackwell GPU, which
the 2026-11-30 entry could not test (the job never started).

**Environment.** Code at 3f2c186 and the conda env of the 2026-11-28 entry. NVIDIA
GeForce RTX 5080 (SM 12.0), driver 595.84.

The checks of the 2026-11-28 RTX 3090 section:

- Energy/force check: identical figures (cuPotential ΔE −0.103 kcal/mol, force
  relative RMS 1.2e-3; CUDA mixed 2.2e-5).
- Minimisation diagnosis: the same mismatch on the unminimised structure (−1,882
  vs −527 kJ/mol predicted).
- Bare 10 ps NVT: 648 ns/day (OpenMM nonbonded) vs 1,258 ns/day (cuPotential), 1.94×.
- Full 1UBQ chain with cuPotential: exit 0 in 99 s; gate temperature 304.01 K,
  drift, charge and restraints PASS (frames FAIL as expected for the short NPT stages).

### Not checked in this entry

- Drivers R615 or later (NVIDIA's stated minimum for GeForce).
- Long runs on Blackwell GPUs.

## 2026-12-02 — Charged ligand: trypsin + benzamidinium, 3 × 10 ns and PB MM/PBSA

**Scope.** Whether OpenMM's nonbonded force and cuPotential give the same structure
and binding energy for a protein with a charged ligand, after the EPtot difference
of the 1UBQ entries below.

**System.** Bovine β-trypsin (223 residues, six disulfides) with benzamidinium (+1),
PDB 3PTB; Ca²⁺ and crystal waters removed. Benzamidinium is GAFF2 with ABCG2 charges
(not further validated; both conditions use the same parameters). ff19SB, OPC,
10 Å buffer, 0.15 M NaCl: 33,609 atoms. The topology was built once, with the six
S–S bonds declared to tleap, and used unchanged by both conditions; it is identical
in S–S pairs and in the numbers of atoms, bonds, angles and dihedrals to what
`prepare` builds with disulfide support (#3).

**Environment.** Code at 3f2c186 and the conda env of the 2026-11-28 entry. NVIDIA
GeForce RTX 3090, driver 610.57.04, one node per condition.

**Protocol.** The MD settings of the 1UBQ long-run entry (3 replicas × 10 ns, frames
every 10 ps, first 1 ns discarded, same criterion). MM/PBSA with `method: pb`
(mbondi radii, ionic strength 0.15 M), 90 frames per replica (1–10 ns, every 100 ps).

| observable | OpenMM: replica means | cuPotential: replica means | Δ (cup − omm) | 2σ of Δ | agree |
| --- | --- | --- | --- | --- | --- |
| T (K) | 300.56, 300.40, 300.45 | 300.46, 300.59, 300.41 | 0.01 | 0.14 | yes |
| EPtot (kcal/mol) | −104,697.6, −104,737.3, −104,726.2 | −104,728.0, −104,718.4, −104,713.8 | 0.27 | 25.12 | yes |
| density (g/cm³) | 1.0447, 1.0450, 1.0449 | 1.0449, 1.0450, 1.0450 | 0.0001 | 0.0002 | yes |
| Cα RMSD (Å) | 0.97, 0.92, 1.11 | 0.93, 1.06, 1.24 | 0.08 | 0.21 | yes |
| ligand heavy-atom RMSD (Å) | 0.81, 0.69, 0.69 | 0.97, 0.70, 0.96 | 0.14 | 0.20 | yes |
| Asp189 CG – amidine C (Å) | 3.92, 3.98, 3.99 | 4.26, 3.99, 3.98 | 0.12 | 0.19 | yes |
| ΔG PB (kcal/mol) | −22.73, −14.88, −17.61 | −12.31, −16.86, −17.41 | 2.88 | 5.62 | yes |

All observables agree. Benzamidinium stays in the S1 pocket with its salt bridge to
Asp189 (3.89 Å in the crystal). The replica spread of EPtot and ΔG is large, so this
system cannot resolve a difference of the size seen for 1UBQ (−12 kcal/mol in EPtot).
Speed: OpenMM 430–432 ns/day, cuPotential 517–522 ns/day.

One cuPotential segment (replica 1, the eighth 1 ns segment) died with a
segmentation fault while starting. Restarted from the same restart file, it ran
to the end; the crash did not recur.

### Not checked in this entry

- ΔG differences smaller than about 6 kcal/mol, or EPtot differences smaller than
  about 25 kcal/mol, for this system.
- What triggers the cuPotential segmentation fault.

## 2026-11-30 — EPtot difference of cuPotential: six replicas and diagnostics (1UBQ)

**Scope.** Follow-up to the long-run entry below: whether the lower EPtot with
cuPotential is real, and where it comes from.

**Environment.** Code at 3f2c186 and the conda env of the 2026-11-28 entry. NVIDIA
GeForce RTX 3090, driver 595.84; part of section 2 ran on another RTX 3090 with
driver 610.57.04.

### 1. Six replicas per condition

Replicas 4–6 were run exactly as replicas 1–3 of the long-run entry (their own
seeds) and pooled with them; same criterion, with n = 6.

| observable | OpenMM: replica means | cuPotential: replica means | Δ (cup − omm) | 2σ of Δ | agree |
| --- | --- | --- | --- | --- | --- |
| T (K) | 300.49, 300.51, 300.34, 300.53, 300.61, 300.48 | 300.51, 300.60, 300.49, 300.45, 300.46, 300.50 | 0.01 | 0.08 | yes |
| EPtot (kcal/mol) | −71,987.9, −71,982.5, −71,991.2, −71,986.3, −71,983.2, −71,979.3 | −71,995.6, −72,000.2, −71,995.8, −71,999.7, −71,992.1, −72,000.0 | −12.15 | 4.37 | **no** |
| density (g/cm³) | 1.0264, 1.0262, 1.0262, 1.0260, 1.0263, 1.0260 | 1.0265, 1.0263, 1.0262, 1.0266, 1.0264, 1.0266 | 0.0003 | 0.0002 | **no** |
| Cα RMSD (Å) | 1.53, 1.33, 1.35, 1.24, 1.23, 1.55 | 1.40, 1.23, 1.29, 1.21, 1.61, 1.49 | 0.00 | 0.17 | yes |
| K11 NZ–E34 CD (Å) | 3.73, 3.89, 4.31, 4.73, 4.54, 4.76 | 6.85, 5.24, 4.21, 6.68, 5.04, 3.82 | 0.98 | 1.08 | yes |

Every cuPotential replica has a lower EPtot than every OpenMM replica, so the
difference is real: about −12 kcal/mol (0.02 % of EPtot), with a density higher by
0.0003 g/cm³ (within the 0.002 g/cm³ bound). Temperature, Cα RMSD and the K11–E34
distance agree.

### 2. Where the difference is

- All 5,400 production frames of the first three replicas evaluated with both
  forces: the same-frame difference (cup − omm) averages 0.02 on OpenMM frames and
  −0.26 on cuPotential frames (SD 2.0 kcal/mol) and is uncorrelated with
  the energy, so reweighting predicts no shift. Evaluated with OpenMM, the
  difference between the trajectories is in the direct-space nonbonded energy
  (−9.2 ± 2.7 kcal/mol); reciprocal space +0.4 ± 0.2, bonded −0.8 ± 2.8.
- Barostat trial moves (ΔV/V = ±0.1 %) give the same ΔU with both forces (mean
  difference 0.06, SD 0.37 kcal/mol).
- cuPotential's force error is almost all in water–water pairs (RMS 0.044
  kcal/mol/Å; 0.007 for pairs involving the protein). It has no scaling bias
  (slope of ΔF on F: 0 ± 2 × 10⁻⁵) and does not pull waters towards their
  neighbours (net projection 0.0001 ± 0.0002 kcal/mol/Å). Moving single waters
  2.0–5.0 Å from a neighbour, the force differences stay within noise.
- Splitting the trajectory difference into protein–protein, protein–solvent and
  solvent–solvent energies leaves errors of 14–31 kcal/mol, too large to locate it.

### 3. A force error of the same size in OpenMM

OpenMM's own nonbonded force with the PME tolerance loosened to 1 × 10⁻³ (force
RMS error 0.034 kcal/mol/Å, close to cuPotential's), 3 × 10 ns: EPtot is **higher**
by 13.1 kcal/mol and the density lower by 0.0016 g/cm³ than with the default
tolerance. A force error of this size does not by itself lower EPtot; the
direction depends on the kind of error.

### Not checked in this entry

- The mechanism by which cuPotential lowers EPtot.
- Whether the shift changes properties beyond those in the table (for example
  water structure or ligand binding free energies).

## 2026-11-30 — Ligand complex, MM/PBSA and another driver (T4 lysozyme L99A + benzene; RTX 4080)

**Scope.** cuPotential with a small-molecule ligand, `mdflow mmpbsa` on OpenMM
trajectories, and cuPotential on a driver other than 595.84.

**Environment.** Code at 3f2c186 and the conda env of the 2026-11-28 entry. Section 1:
NVIDIA GeForce RTX 3090, driver 595.84, one node per condition. Section 2: NVIDIA
GeForce RTX 4080 (SM 8.9), driver 610.57.04. A job on an RTX 5080 node never started
(held by the scheduler after 21 failed start attempts) and was deleted, so Blackwell
GPUs remain untested.

### 1. T4 lysozyme L99A + benzene (PDB 181L)

Protein (162 residues) in chain A and benzene (BNZ) in chain B; waters, Cl⁻ and
HED dropped. Benzene: six ring hydrogens added along the outward bisectors, GAFF2
with ABCG2 charges (`antechamber -c abcg2 -nc 0`), `parmchk2` added one improper.
ff19SB, OPC, 0.15 M NaCl, 31,939 atoms, net charge 0. The stages of the 1UBQ long
runs without the distance restraint, then production 1 ns (2 segments, frames every
10 ps) and GB MM/PBSA (`igb` 8, 0.15 M salt, 50 frames at interval 2, per-residue
decomposition).

| | OpenMM nonbonded | cuPotential |
| --- | --- | --- |
| `mdflow run` (prepare → mmpbsa) | exit 0, 807 s | exit 0, 775 s |
| production md1 / md2 ⟨T⟩ (K) | 300.94 / 300.44 | 300.74 / 300.20 |
| production md1 / md2 ⟨EPtot⟩ (kcal/mol) | −102,582 / −102,590 | −102,578 / −102,565 |
| production md1 / md2 density (g/cm³) | 1.0370 / 1.0383 | 1.0376 / 1.0392 |
| ΔG(GB) ± SEM (kcal/mol) | −16.40 ± 0.20 | −16.25 ± 0.18 |
| ΔE(vdW) (kcal/mol) | −16.11 | −15.99 |
| production speed (ns/day, as printed) | 395–404 | 480–594 |

Every stage finished with the ligand, and the binding energies differ by 0.15
kcal/mol, within twice the combined standard error of the mean (0.54). One
replica each; the standard errors treat the 50 frames as independent.

### 2. RTX 4080, driver 610.57.04

The checks of the 2026-11-28 RTX 3090 section:

- Energy/force check: identical figures (cuPotential ΔE −0.103 kcal/mol, force
  relative RMS 1.2e-3; CUDA mixed 2.2e-5).
- Minimisation diagnosis: the same mismatch on the unminimised structure (−1,882
  vs −527 kJ/mol predicted).
- Bare 10 ps NVT: 552 ns/day (OpenMM nonbonded) vs 1,343 ns/day (cuPotential), 2.43×.
- Full 1UBQ chain with cuPotential: exit 0 in 128 s; gate temperature 301.91 K,
  drift, charge and restraints PASS (frames FAIL as expected for the short NPT stages).

### Not checked in this entry

- Blackwell GPUs (RTX 5080) and drivers R615 or later.
- Ligand complexes over longer runs or several replicas, PB MM/PBSA, and charged or
  flexible ligands.

## 2026-11-30 — Long runs: OpenMM nonbonded vs cuPotential (1UBQ, 3 × 10 ns each)

**Scope.** Whether 10 ns production runs with `md.openmm.nonbonded: cupotential`
give the same averages as OpenMM's own nonbonded force. pmemd was not run for this
entry, so the reference is the same engine and settings with only the nonbonded
force changed.

**Environment.** NVIDIA GeForce RTX 3090, driver 595.84, both conditions on the same
node; the single points of section 2 on another RTX 3090. Code at 3f2c186, the
conda env of the 2026-11-28 entry
(OpenMM 8.4.0, nv-openmm-plugin 0.3.5, CUDA mixed precision).

**System.** The 1UBQ system of the earlier entries (22,479 atoms, OPC water, the
`11@NZ`–`34@CD` restraint during the restrained stages), `replicas: 3`, the
earlier pre-production stages, then production 10 ns per replica (2 fs ×
5,000,000 steps in 10 segments; energies and frames every 10 ps). The two
conditions differ only in `md.openmm.nonbonded`; seeds are the same per replica
and stage.

### 1. Averages

The first 1 ns of each replica is discarded and the remaining 9 ns averaged. The
criterion was fixed before the runs: the conditions agree when
|m_cup − m_omm| < 2 √(se_omm² + se_cup²), where m is the mean of the three replica
means and se their standard error; temperature and density must also differ by
less than 0.5 K and 0.002 g/cm³. Cα RMSD is to the first production frame.

| observable | OpenMM: replica means | cuPotential: replica means | Δ (cup − omm) | 2σ of Δ | agree |
| --- | --- | --- | --- | --- | --- |
| T (K) | 300.49, 300.51, 300.34 | 300.51, 300.60, 300.49 | 0.09 | 0.13 | yes |
| EPtot (kcal/mol) | −71,987.9, −71,982.5, −71,991.2 | −71,995.6, −72,000.2, −71,995.8 | −9.97 | 5.87 | **no** |
| density (g/cm³) | 1.0264, 1.0262, 1.0262 | 1.0265, 1.0263, 1.0262 | 0.0001 | 0.0002 | yes |
| Cα RMSD (Å) | 1.53, 1.33, 1.35 | 1.40, 1.23, 1.29 | −0.10 | 0.16 | yes |
| K11 NZ–E34 CD (Å) | 3.73, 3.89, 4.31 | 6.85, 5.24, 4.21 | 1.45 | 1.57 | yes |

Production speed as printed: 504–506 ns/day (OpenMM nonbonded) and 711–717
ns/day (cuPotential), 1.41×. Wall time 1 h 33 min and 1 h 8 min for 30 ns.

### 2. Single points on the same frames

Every 100th production frame of every replica of both conditions (60 frames) was
evaluated with OpenMM's nonbonded force (mixed and double), with OpenMM's force
without the long-range dispersion correction, and with cuPotential:

- EPtot, cuPotential − OpenMM mixed: mean 0.19, SD 1.96, range −4.9 to 4.2
  kcal/mol. There is no systematic offset between the two energy functions.
- Both include the long-range dispersion correction (removing it from OpenMM
  shifts the energy by 380 kcal/mol).
- Nonbonded force RMS difference against OpenMM double: 0.0002 kcal/mol/Å for
  OpenMM mixed, 0.043 for cuPotential.
- Frames taken from the cuPotential trajectories have an EPtot about 25 kcal/mol
  lower than those from the OpenMM trajectories, whichever function evaluates
  them.

The EPtot difference in section 1 therefore comes from the configurations the
runs visited, not from how the energy is computed. Whether cuPotential's larger
force error shifts the ensemble, or the difference is within replica-to-replica
variation that three replicas cannot resolve, was not determined.

### Not checked in this entry

- Ensemble averages against pmemd.
- More replicas, longer runs, or a tighter PME tolerance (cuPotential 0.3.x
  accepts only 5e-4) to settle the EPtot difference.
- Larger conformational changes of ubiquitin; 10 ns covers local fluctuations
  and thermodynamic averages only.

## 2026-11-28 — OpenMM engine on CUDA and cuPotential (RTX A4000 and RTX 3090)

**Scope.** `md.engine: openmm` on the CUDA platform and with
`md.openmm.nonbonded: cupotential`: OpenMM's platform self-test, the unit and
parity tests, an energy/force comparison at one equilibrated frame, and the 1UBQ
stage chain with each nonbonded force.

**Environment.** Batch jobs with 1 GPU and 4 CPUs. Sections 1–4: NVIDIA RTX A4000
(SM 8.6), driver 595.84 (CUDA 13.2). Section 5: NVIDIA GeForce RTX 3090 (SM 8.6),
driver 595.84. conda env cloned
from the mdflow env plus conda-forge OpenMM 8.4.0 with `cuda-version` 12.6,
AmberTools 26.0, Python 3.12.16; `pip install nv-openmm-plugin` gave 0.3.5 (it
pulls CUDA 13.4 runtime wheels). Branch `feature/openmm-engine` at c161cd8 (the
plain OpenMM chain, the bare NVT loop and the failed minimisation of section 4)
and 3f2c186 (the cuPotential chain).

### 1. Platform and tests

- `python -m openmm.testInstallation`: Reference, CPU, CUDA, OpenCL all compute
  forces; median force difference Reference vs CUDA 6.8e-6.
- `tests/test_openmm_engine.py` and `tests/integration/test_openmm_parity.py`
  pass on the GPU node (the missing-plugin test is skipped because the plugin is
  installed).

### 2. Energy and forces at one frame (end of the CUDA production run)

22,479 atoms, PME tolerance 5e-4, compared with the Reference platform (double):

| | ΔE (kcal/mol) | force RMS diff (kcal/mol/Å) | relative RMS | max |
| --- | --- | --- | --- | --- |
| CUDA mixed | −0.017 | 8.4e-4 | 2.2e-5 | 0.021 |
| CUDA double | −0.023 | 8.6e-6 | 2.3e-7 | 7.6e-5 |
| cuPotential 0.3.5 (mixed) | −0.103 | 0.044 | 1.2e-3 | 0.157 |

Total potential energy −71,861.5 kcal/mol. cuPotential agrees with OpenMM's PME to
about 1e-3 in force, within the error expected at tolerance 5e-4.

### 3. 1UBQ chain on CUDA

Same system and restraint as the CPU entry, longer stages: minimisation 500 + 500,
NVT 20 ps + NPT 2 × 20 ps, rest_pr 20 ps (2 segments), pre_pr 2 × 10 ps,
production 100 ps in 2 segments, `ntwx` 1000.

| | plain OpenMM | cuPotential |
| --- | --- | --- |
| `mdflow run` wall time | 118 s (exit 0) | 104 s (exit 0) |
| min2 final energy / GMAX | −8.64e4 / 14.5 | −8.85e4 / 6.8 (OpenMM nonbonded, see below) |
| c_eq md3 ⟨T⟩ / density | 301.2 K / 1.003 | 299.9 K / 1.005 |
| production md2 ⟨T⟩ / ⟨EPtot⟩ / density | 299.8 K / −71,940 / 1.023 | 300.5 K / −71,944 / 1.027 |
| production speed (ns/day, as printed) | 367–371 | 411–453 |

Both: every stage finished, a second `mdflow run` reused all stages, the gate
passed temperature, drift, charge and restraints (frames FAIL as expected for two
20 ps NPT stages), and `mdflow analyze` completed on the 50-frame production
trajectory.

In a bare 10 ps NVT loop without mdflow's reporting, cuPotential ran at
621 ns/day against 426 ns/day for OpenMM's nonbonded force (1.46×); the chain's
figures include trajectory writing and energy reports.

### 4. Problem found and fixed: cuPotential minimisation

With cuPotential also used for minimisation (code at c161cd8), `min1` stopped after 2
L-BFGS iterations with GMAX 4,514 kcal/mol/Å, and the following NVT segment
died with `CUDA_ERROR_LAUNCH_FAILED`. On the unminimised starting structure
(E ≈ 3.8e6 kJ/mol) cuPotential's energy change along the force direction was
−1,882 kJ/mol against −527 predicted from its forces (OpenMM's force: −7,204 vs
−7,172), so the line search fails. Dynamics from an OpenMM-minimised structure were
stable. Since 3f2c186 the engine minimises (`imin=1`) with OpenMM's nonbonded
force and uses cuPotential for MD only; the `.out` header says so.

### 5. RTX 3090 (GeForce)

The same checks on an NVIDIA GeForce RTX 3090 (SM 8.6, driver 595.84), code at
3f2c186, although NVIDIA lists driver R615+ for GeForce cards:

- Energy/force check: identical figures to the A4000 (cuPotential ΔE −0.103
  kcal/mol, force relative RMS 1.2e-3; CUDA mixed 2.2e-5).
- Minimisation diagnosis: the same energy/force mismatch on the unminimised
  structure (−1,882 vs −527 kJ/mol predicted), so minimising with OpenMM's
  nonbonded force is needed here too.
- Bare 10 ps NVT: 583 ns/day (OpenMM nonbonded) vs 885 ns/day (cuPotential), 1.52×.
- Full chain with cuPotential: exit 0 in 92 s; gate temperature 303.6 K, drift,
  charge and restraints PASS; production ⟨T⟩ 301.3 / 300.4 K, ⟨EPtot⟩ −71,934 /
  −71,980 kcal/mol, density 1.025 for the two segments; 557–600 ns/day as printed.

### Not checked in this entry

- Other drivers: both cards ran with 595.84, below the R615 NVIDIA states for
  GeForce cards; whether that holds for other plugin releases is not known.
- Long runs, ensemble averages against pmemd, MM/PBSA on OpenMM trajectories.
- OPC's 4-site water ran without error with cuPotential and matched OpenMM's
  energy at one frame; no further check of virtual-site handling.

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
by 0.28 kcal/mol (0.005 %). The Coulomb constant accounts for 0.23 kcal/mol of
this: 332.0522 kcal Å mol⁻¹ e⁻² in sander and 332.0637 in OpenMM. The remaining
0.05 kcal/mol is less than the effect of the PME settings: tighter ones lower the
energy of sander by 0.26 kcal/mol and that of OpenMM by 0.45 kcal/mol. The test requires 1e-3 kcal/mol for
restraints and 0.05 % for the force-field energy.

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
