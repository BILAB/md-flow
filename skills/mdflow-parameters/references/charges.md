# Charges: gas-phase HF Merz-Kollman ESP, then two-stage RESP

## PySCF HF/ESP backend

Use PySCF for the gas-phase HF calculation and ESP evaluation, then AmberTools
`resp` for the fit. PySCF supplies the wavefunction and potential; the fitting
surface, Amber-format export and RESP constraints remain explicit parts of the
protocol. `mdflow` consumes the resulting parameter files through
`forcefield.custom_prep` and `custom_frcmod`.

Closed-shell HF example, with `Q` set to the declared integer charge:

```python
from pyscf import gto, scf

mol = gto.M(atom="optimized.xyz", unit="Angstrom", basis="6-31g(d)",
            cart=True, charge=Q, spin=0)
mf = scf.RHF(mol)
mf.conv_tol = 1e-9
mf.max_cycle = 512
mf.chkfile = "hf.chk"
mf.kernel()
assert mf.converged
```

The convergence settings are operational settings for this recipe, not an
accuracy guarantee. `cart=True` selects six Cartesian d functions; record this
choice because PySCF also supports five spherical d functions. Preserve the
geometry, atom names/order, charge, spin, convergence log and checkpoint for
every conformer. Check the electron count and density-matrix electron trace.

Evaluate the potential on the declared fitting surface from each saved
checkpoint, without repeating HF. For points in bohr, the potential in atomic
units is the nuclear contribution minus the electron-density contribution:

```python
import numpy as np

mol, saved = scf.chkfile.load_scf("hf.chk")
dm = scf.hf.make_rdm1(saved["mo_coeff"], saved["mo_occ"])
# points_bohr must come from the chosen, recorded surface implementation.
distance = np.linalg.norm(points_bohr[:, None, :] - mol.atom_coords()[None, :, :], axis=2)
nuclear = (mol.atom_charges()[None, :] / distance).sum(axis=1)
integrals = mol.intor("int1e_grids", grids=points_bohr)
potential = nuclear - np.einsum("pij,ij->p", integrals, dm)
```

Process points in memory-bounded batches. Check selected points independently
using `mol.with_rinv_origin(point)` and `int1e_rinv`. A cube for visualization is
not a molecular fitting surface. An available surface implementation is
[GPU4PySCF's ESP surface code](https://github.com/pyscf/gpu4pyscf/blob/master/gpu4pyscf/pop/esp.py);
record its version, radii, layer scales, density convention and actual point
counts. Four scales of 1.4/1.6/1.8/2.0 and densities of 1/2/4 points per Å² are
one sensitivity study, not universal defaults or a reproduction of Gaussian's
IOp density 17. Compare fitted charges across the chosen grids before adoption.

Export atom and point coordinates in bohr and the potential in hartree/e. Check the
Amber fixed-width atom/point counts, finite values and coordinate/ESP round-trip consistency;
then verify compatibility with the installed `resp` parser. Never truncate an oversized grid.
Use the same conformer order and atom mapping in the ESP file and both RESP
control files. Confirm that all corresponding atoms share charges across conformers,
that stage 2 retains the intended frozen stage-1 values, and that chemical
equivalence constraints hold. Preserve native fitted charges and their printed
sum without a later normalization. These checks establish the hand-off; MD
adoption also requires the complete force-field validation in this skill.

Primary implementation references:
[PySCF SCF methods](https://pyscf.org/user/scf.html) and
[PySCF molecular electrostatic potential](https://pyscf.org/_modules/pyscf/tools/cubegen.html#mep).

## ESP accuracy before adopting RESP charges

Perform these checks before MD; a successful two-stage fit is not sufficient.
Keep the chosen HF/basis convention and RESP constraints explicit throughout the
study. Native RESP sums point contributions, so increasing point counts at fixed
`qwt` also changes the relative strength of the charge restraint and can change
effective conformer weights. Label such a comparison as sensitivity of the native
protocol, not pure grid-discretization convergence. If isolating discretization
error requires normalized point weights or a reweighted objective, select and
validate that as a separate protocol; do not silently rescale the native restraints.
Increasing the basis or changing the charge method is a
separate model choice, not a substitute for converging the selected protocol.

1. **Refine the fitting surface.** Increase point density systematically while
   keeping radii and layer definitions fixed. Reuse the saved HF wavefunction
   for unchanged geometries. For example, a fit that still changes at 2→4
   points/Å² needs further refinement, such as 8 and 16, rather than declaring
   density 4 converged. These numbers are an example sequence, not fixed defaults.
   Check actual counts and parser capacity before every export; use a compatible
   representation or validated implementation when a format limit is reached.
2. **Measure charge sensitivity.** Map atoms by identity and report RMS/max
   charge differences, affected atom names, chemically relevant group charges,
   native fit residuals and, where useful, molecular electrostatic moments.
   Assess rigid-orientation sensitivity and the stability of the conformer
   ensemble/weights. A rotated structure requires a consistently rotated density
   or a new HF calculation; rotating only the ESP points changes the problem.
3. **Check prediction away from the fit.** Evaluate the fitted point-charge
   potential on independently generated surface points and held-out conformers,
   with the reference ESP evaluated for those same structures. Preserve units,
   total charge, equivalence constraints and two-stage shared/frozen constraints. For charged
   molecules, compare moments only with the same origin and coordinate convention.
4. **Make an evidence-based adoption decision.** Set tolerances from the intended
   observable, a validated reference protocol or the project decision before
   examining candidates. Show the refinement and held-out errors with those
   criteria. A small training residual, stable total charge or successful MD
   alone does not establish convergence or physical accuracy. If criteria are
   unmet or absent, keep the model provisional and resolve adoption explicitly.

Archive every grid, potential, fit control, native output and comparison, including
unsuccessful refinements. The [GPU4PySCF surface implementation](https://github.com/pyscf/gpu4pyscf/blob/master/gpu4pyscf/pop/esp.py)
defines a sampling scheme; it does not supply a universal convergence tolerance.
Use the [native Amber RESP implementation](https://github.com/Amber-MD/AmberClassic/blob/main/src/antechamber/resp.F)
to verify the installed input conventions and restraints. These additional
accuracy checks are the required workflow here, not thresholds asserted by those
implementations. They apply when RESP is selected; the GAFF2/ABCG2 default remains
unchanged and requires its own state-matched validation.

## Gaussian alternative

Gaussian route for each conformer's optimised geometry:

```
#p hf/6-31g(d) scf=(tight,xqc,maxcycle=512) pop=mk iop(6/33=2,6/41=4,6/42=17) nosymm
```

Gas phase and HF are **deliberate**, not an oversight: HF/6-31G* overpolarization
is the condensed-phase proxy the rest of ff19SB/GAFF2 was fitted against. Do not add
diffuse functions "to be safer" — that breaks consistency with the force field you
are mixing into.

**`iop(6/41=N)` sets the number of ESP layers; `6/42` controls point density.**
The example uses four layers and density 17; these are grid settings, not a
guaranteed point count or a molecule-independent convergence criterion.
See Gaussian's [Overlay 6 reference, IOp(6/41–42)](https://wild.life.nctu.edu.tw/~jsyu/compchem/g03/g03_man/g_tech/overlay_6.htm).
Check the actual number of exported ESP points for every conformer and the
input format supported by the installed `resp` executable. An I5 integer field
can represent 89,770, but not 100,894. Four layers alone do not guarantee that
the export fits that field. Verify grid convergence and atom/point counts
through export and fitting before adopting charges; do not truncate the grid
or correct the fitted charges by hand.

## Multi-conformer fitting is the default for a flexible ligand

Single-conformer charges bake that conformer's polarization in. For a polyphosphate
the phosphate torsions change the terminal-oxygen environment enough to matter, so
fit several conformers at once.

Generate them by rotating the phosphate torsions at 60° steps, optimise **every
one at the same level as the reference minimum**, drop the ones that fall back onto
a duplicate, and keep a spread — five were used here (four rotamers plus the global
minimum).

The following example deliberately uses GAFF2 atom types throughout; it does not
preserve custom typing. Run the two-stage fit over all conformers at once.
`respgen -n <N>` writes
`nmol = N`; stage 1 `ihfree=1, qwt=0.0005`, stage 2 `iqopt=2, qwt=0.0010`:

```bash
for c in c000 c007 c014 c021 opt; do espgen -i esp_$c.log -o one_$c.esp; done
cat one_*.esp > all.esp
antechamber -i LIG_resp.mol2 -fi mol2 -o mol.ac -fo ac -at gaff2 -nc <Q> -dr no
respgen -i mol.ac -o resp1.in -f resp1 -n 5
respgen -i mol.ac -o resp2.in -f resp2 -n 5
resp -O -i resp1.in -o resp1.out -p punch -e all.esp -t qout1
resp -O -i resp2.in -o resp2.out -p punch -q qout1 -e all.esp -t qout2
antechamber -i mol.ac -fi ac -c rc -cf qout_single -o LIG_n5.mol2 -fo mol2 -at gaff2 -dr no
parmchk2 -i LIG_n5.mol2 -f mol2 -o LIG.frcmod -s gaff2
```

Before the final `antechamber` call, extract `qout_single` from the native
multi-molecule `qout2`: verify all N × atom-count values, the declared atom mapping,
cross-conformer sharing, equivalence and frozen-charge constraints, then export
one molecule's charge block in the installed reader's format. Do not pass an
unchecked multi-conformer vector to a single-molecule import.

For an existing custom-typed template, transfer only the validated charge block
by atom identity and verify every non-charge field remains unchanged; do not use
the retyping example above. `-dr no` disables diagnostic checks, not retyping.
See the [Antechamber implementation](https://github.com/Amber-MD/AmberClassic/blob/main/src/antechamber/antechamber.c).

Check `resp2.out`'s residual sum of squares, atom types, charge sum and equivalent
atoms. Generate matching parameters from the final typed molecule and validate
the rebuilt topology. Name the final mol2 after the residue the PDB uses (`LIG.mol2`, not
`LIG_n5.mol2`) before handing it to mdflow: `mdflow prepare` names the leap unit
after the file.

For a modified amino acid, fix the backbone charges to the parent force field's
values so the residue splices in cleanly. Constrain the geometry only where the
microstate demands it, and record which internal coordinates were frozen — charges
fitted at a frozen bond length are conditioned on that length, so they must be
paired with a bonded term that puts the minimum near it.

Reference: Bayly, Cieplak, Cornell, Kollman, *J. Phys. Chem.* **1993**, 97,
10269–10280, doi 10.1021/j100142a004.
