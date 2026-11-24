# Bonded terms: validate the baseline and fit justified changes

Keep validated inherited terms. When deriving custom bond/angle terms, use the
saved, atom-mapped conformer ensemble (`geometry.md`): Seminario for bonds
(Seminario, *Int. J. Quantum Chem.* **1996**, 60, 1271–1277), modified Seminario for
angles (Allen, Payne, Cole, *J. Chem. Theory Comput.* **2018**, 14, 274–281, doi
10.1021/acs.jctc.7b00785), averaged over the ensemble and over equivalent terms.

**Take the Hessian in the phase the geometry was optimised in.** A gas-phase Hessian
at a structure that is not a minimum along the coordinate of interest gives a
*negative* force constant — that is what produced −31.08 kcal/mol/Å² for a
phospholysine N–P bond that was then hidden behind SCEE=1000. The same projection at
the solvated minimum gave +82.3.

Average over the ensemble for the same reason the charges are averaged: one geometry bakes
its own strain into the constants. Averaging equivalent terms (the three terminal
P–O, the pairs of them) is what keeps chemically equivalent atoms equivalent.

Relaxed scans are a poor substitute for the Hessian near the minimum: within
±0.05 Å the energy differences were 0.1–0.6 kcal/mol, the same size as the residual
strain each constrained optimisation leaves, so adjacent points implied k = 12.4 and
k = 271.2 and a harmonic fit slid from 58.8 to 90.1 with the window alone. Finer
steps made it worse. Keep scans for the outer anharmonic region. `pdb2reaction scan`
defaults to `--max-step-size 0.2` Å, which leaves a hole across the minimum; use
0.05 when the profile is to be fitted.

## When you are filling gaps in someone else's set instead

`parmchk2` fills missing terms by analogy and prints a **penalty score**. Check it:

```bash
grep -o "penalty score=[ ]*[0-9.]*" LIG.frcmod | sed 's/.*=//' | sort -rn | head
```

Assess generic impropers using their mapped centres, neighbours and ensemble
planarity, as described in `single_provenance.md`; there is no universal score
cutoff that establishes their validity. A *proper* dihedral at penalty
136 or 223 is a guess, and it matters when that dihedral is the one controlling
whether the reactive groups can reach each other. Re-deriving charges does nothing
for it — it needs a relaxed torsion scan and a refit.

## Proper-torsion validation and fitting before MD

Validate torsions that govern substrate/cofactor conformations or reactive-group
placement, including important analogy-derived terms, before adopting the model.
Use state-matched existing validation where available; a zero analogy score is
not itself an energy-profile validation. Hessian-derived bond/angle constants
do not determine proper-torsion barriers.

1. Map each four-atom torsion to the deployed topology and list every parameter
   it shares with other torsions. Choose the reference electronic-structure level,
   charge/spin, phase, scan coverage and acceptance criteria for the intended use.
   Cover relevant minima and barriers, use multiple starting conformers, and
   consider coupled scans when one torsion cannot describe the motion.
2. Generate relaxed reference scans with explicit dihedral constraints. Verify
   convergence and the achieved angle at each point; retain failed points and
   distinct branches. Recheck the chemical graph, protonation and stereochemistry.
   Rotation followed by unconstrained minimization is not a relaxed torsion scan.
   [geomeTRIC constraints](https://geometric.readthedocs.io/en/latest/constraints.html)
   and [TorsionDrive](https://github.com/lpwgroup/torsiondrive) provide existing
   scan machinery. Use an installed, verified energy/force adapter rather than
   assuming a named backend is supported by every CLI.
3. Compare MM and reference relative energies on the same structures and in
   compatible environments. Keep final charges, Lennard-Jones terms, exclusions
   and standard 1–4 scaling in the MM baseline. If fitting is needed, fit the
   difference between the reference profile and the MM baseline evaluated with only
   the selected torsion contributions removed; do not add a fitted reference barrier
   on top of those existing contributions. Record fitted Fourier amplitudes,
   periodicities, phases, shared types and regularization.
4. Fit only the terms justified by the discrepancy, within one documented model
   derivation. Validate held-out conformers/angles and alternative scan branches,
   relative minima, barriers and forces when available. Rebuild the actual Amber
   topology and confirm it reproduces the fitted energies and intended parameter
   coverage. Check other molecules/residues sharing changed atom types. Reject
   the fit if it improves the training curve but fails these independent checks.

### UMA-assisted reference data

UMA can supply energies and forces for scan generation or fitting through its
[ASE calculator](https://github.com/facebookresearch/fairchem/blob/main/docs/core/common_tasks/ase_calculator.md).
Keep checkpoint, `omol` task, molecular charge/spin, solvent correction and
precision explicit at every evaluation. Use a supported high-precision inference
setting with TF32 disabled for fitting reference data, and verify repeatability;
this controls numerical precision, not the model's physical accuracy.

Set total charge and spin multiplicity explicitly in `atoms.info["charge"]` and
`atoms.info["spin"]`; PySCF's `spin=2S` is a different convention. Verify their
hand-off through every optimization worker. A generic ASE adapter that only sets
initial atomic charges/magnetic moments does not establish this hand-off.
See the [FAIR-Chem calculator](https://github.com/facebookresearch/fairchem/blob/main/src/fairchem/core/calculate/ase_calculator.py)
and [geomeTRIC ASE adapter](https://github.com/leeping/geomeTRIC/blob/master/geometric/ase_engine.py).

Validate UMA-based profiles against independent quantum-chemical calculations
on relevant minima, barriers and held-out structures before treating them as
reference data for MD parameters. PySCF is a free option for those calculations;
choose and justify the electronic-structure level separately from RESP's HF level.
An MM fit to UMA followed only by agreement with that same UMA curve is not
independent validation. If solvent corrections are included in the reference,
compare against a consistent MM environment so the fitted torsion does not absorb the
solvent model. UMA supplies neither the RESP electrostatic potential nor an
automatic Amber parameter export through this calculator.

For Amber-compatible fitting, first consider the existing
[AmberTools paramfit workflow](https://ambermd.org/tutorials/advanced/tutorial23/).
[ForceBalance's Amber interface](https://github.com/leeping/forcebalance/blob/master/src/amberio.py)
also supports energy/force matching and Amber parameter files; verify the chosen
target and installed-version capabilities. Before fitting, require the fitting
evaluator to reproduce the deployed Amber MM baseline, including multi-term
torsions and the topology's actual 1–4 scaling. In particular, inspect paramfit's
[global SCEE/SCNB handling](https://github.com/Amber-MD/AmberClassic/blob/main/src/paramfit/eval_amber_std.c)
before using it for a topology with term-specific scaling. ForceBalance's Amber
energy/force target is distinct from its OpenMM/SMIRNOFF torsion-profile targets.
An OpenFF/SMIRNOFF fit is not by itself
an Amber `.frcmod`. The `mdflow` CLI consumes validated files; it does not automate
these external scans or fits. Do not use a distance scan as a torsion-scan substitute.

When a classical model samples a bond well away from its own r0, decompose the MM
energy before blaming the bond term. In one case r0 = 1.840 Å sampled at ~1.65 Å and
the cause was the 1-4 Coulomb across that bond, about −160 kcal/mol and strongly
distance dependent. The right response is to fit the bonded term with the
**standard** 1-4 scaling in place, not to switch 1-4 off (SCEE=1000) so a wrong
minimum survives. Sanity-check the force constant against GAFF2's nearest analogue —
`n3-p5` 294.50/1.6846 for a neutral amine–phosphorus bond, `n4-p5` 128.63/2.0108 for
a protonated one — rather than against an unrelated bond type.
