# Complete provenance and compatible parameters

A published set is usable only if it defines **every atom type your molecule
needs**. Check that by reading the frcmod's type list, not by running tleap and
seeing no error — tleap fills gaps from parm10 generics silently.

## Worked failure: a deprotonated polyphosphate set used for a protonated species

The Meagher–Redman–Carlson polyphosphate set (*J. Comput. Chem.* **2003**, 24,
1016–1025, doi 10.1002/jcc.10262; `ATP.prep`/`ADP.prep` at
<http://amber.manchester.ac.uk/cof/phos_inf.html>) covers CT / H1 / O2 / O3 / OS / P.
It is a **deprotonated** polyphosphate set and contains no `OH` at all. Building a
γ-protonated HATP³⁻ on it left `OH-P`, `OH-P-OS`, `P-OH-HO` and the `HO-OH-P-O`
torsion to parm10: the torsion came out at **0.25 kcal/mol**, and since an `HO`
hydrogen has no vdW radius its 1-4 Coulomb to a −0.859 oxygen has no floor. The
minimisation drove the proton into the oxygen the moment pmemd switched to conjugate
gradient (GMAX 1.0e4, then 3.3e8). Patching only the missing terms from a second
source was rejected in that case because compatibility of the assembled model
had not been established.

## Choosing and validating the baseline

**Check GAFF2 coverage first.** GAFF2 + ABCG2 is the default assembled model;
RESP is available when requested. Record each component's origin and validate
their combination:

```bash
antechamber -i LIG.mol2 -fi mol2 -o LIG_gaff2.mol2 -fo mol2 -at gaff2 -nc <Q> -dr no
parmchk2 -i LIG_gaff2.mol2 -f mol2 -o LIG.frcmod -s gaff2
grep -ci ATTN LIG.frcmod          # 0 = every term exists
grep -o "penalty score=[ ]*[0-9.]*" LIG.frcmod | sed 's/.*=//' | sort -rn | head
```

GAFF2 typed both ATP⁴⁻ and HATP³⁻ with **zero ATTN and all penalties 0.0**, and it
types the two states symmetrically (`o` for the deprotonated terminal oxygens, `oh`
+ `ho` for the protonated one) — exactly the gap that broke the route above.

Those zero scores describe that example, not a universal acceptance rule.
Review each nonzero analogy by its interaction type and mapped atoms. For a
generic planarity improper, record the central atom, its three neighbours and
the central atom's distance from their plane across the selected conformers.
Keep the native GAFF2 parameters and the review together. Do not treat an
improper's analogy score as a geometric error or use one score cutoff for all
interaction types. This review permits further validation; it does not by itself
validate a model for MD. Missing terms, unresolved warnings and unverified proper
torsions still require a decision before adoption.

**Derive instead only when GAFF2 is measurably wrong on the coordinate that
matters, and show the measurement.** A worked case: for a diphosphate whose
reaction forms a bond two atoms from the phosphorus, GAFF2's P-centred angles
missed a UMA-s-1.2/ALPB reference by **6.3° mean / 10.8° max**, and its `p5-os-p5`
bridge angle is 125.52° where the reference-fitted value is 150.00° — enough to
change how a triphosphate extends. That justified moving off GAFF2 for that
species; it does not justify moving off GAFF2 in general.

**Retain validated terms and derive only the changes supported by evidence.**
Record inherited and fitted terms separately, including the chemical state,
reference methods, conformers, atom mapping and nonbonded conventions. Use a
consistent saved ensemble for custom ensemble-derived terms. Validate the final
assembled model; common provenance is not a substitute for compatibility checks.

When adopting a published set, retain its documented combinations and chemical
state. Any extension is a new derived model requiring validation. Upstream files
may use the `*` ribose naming convention (`O5*`, `C1*`); remap atom names to `'` if
your input uses primes, preserving types and parameters. In a `.prep`, `*` is also a nucleic atom TYPE — a blanket conversion corrupts
`N*` and yields a zero-byte parm7 with no FATAL.

## Detecting a fabricated set

A parameter file can look complete and be arithmetic, not chemistry. Two checks
that caught a real case:

- **Uniform charge shift.** Compare against the parent molecule atom by atom. If
  every shared atom differs by the *same* value, the set was made by deleting atoms
  and smearing the charge deficit over the remainder. Confirm by arithmetic:
  (target charge − sum of remaining parent charges) / n_atoms should reproduce the
  shift exactly.
- **Broken symmetry.** Chemically equivalent atoms must carry equal charges. A
  terminal phosphate's three oxygens at −0.9046 / −0.9046 / −0.5474 is a truncation
  artifact: the odd one kept its bridging-ester charge after the neighbour was
  deleted. Its atom type may have been corrected while its charge was not.
