---
name: mdflow-parameters
description: Prepare and validate Amber-compatible parameters for a non-standard ligand, cofactor or modified residue. Check GAFF2 coverage, charge accuracy and relevant torsion profiles before MD; retain validated terms and refit only where reference comparisons require it. Covers RESP ESP refinement, UMA-assisted torsion fitting and independent validation. Use when preparing ligand parameters, when `tleap` reports missing types, or when a published set may not cover the intended chemical state. For running MD, see the md-flow skill.
---

# mdflow-parameters: parameters for anything tleap does not know

`mdflow prepare` stops with `FATAL: Atom .R<X>.A<Y> does not have a type` when the
input carries a residue that no loaded force field defines. This skill is the
procedure for producing the `.prep`/`.mol2` + `.frcmod` pair that fixes it, and for
deciding whether to derive one at all. The default GAFF2 + ABCG2 route and
complete community parameter sets are described in `../md-flow/forcefield_setup.md`; read that first for a
covered organic molecule. RESP and GAFF/AM1-BCC remain available when requested.
The full RESP derivation below is conditional; it is not mandatory for every
cofactor with complete GAFF2/ABCG2 coverage.

## Parameter accuracy before MD

For newly prepared non-standard molecules, validate the charge model and relevant
proper-torsion energy profiles before adopting parameters for MD. For RESP,
refine ESP sampling and test sensitivity to grid, orientation and conformer choices;
do not adopt a fit merely because its residual is small. Check reaction-relevant,
flexible and analogy-derived torsions against reference energy profiles, and
refit when the comparison requires it. An existing validation is reusable only
for the same chemical state, parameter files and intended scope.

Use [charges.md](references/charges.md) for ESP accuracy and
[bonded_terms.md](references/bonded_terms.md) for relaxed scans, UMA-assisted
fitting and independent quantum-chemical checks. Successful minimization or
equilibration tests numerical stability; it does not replace these checks.
If validation cannot be completed, report the missing evidence and obtain an
explicit, case-specific decision before running a provisional model. Such a
decision does not waive validation for subsequent systems.

The custom UMA/xTB/ALPB/RESP route is a model-building protocol, not a
validated replacement for GAFF2 across charged cofactors. Hessian projection
provides bond/angle terms; it does not determine torsions, Lennard-Jones terms,
or the validity of their combination with the fitted charges. Record which
terms were fitted and which were inherited, and validate independent
conformer energies, forces, and relevant torsions with the final assembled
model before using it for conclusions. A matched minimum geometry alone
does not establish that coverage.

## Complete provenance and a compatible assembled model

Record the origin, method and chemical state of the charges, atom types and each
parameter family. GAFF2 combined with ABCG2 or RESP is an assembled model;
different origins alone do not make it invalid, and a common origin does not
establish compatibility. Retain validated inherited terms and refit only those
justified by reference comparisons. Treat any revision as a new model and validate
the final combination, including nonbonded terms and 1–4 interactions.

For custom ensemble-derived terms, preserve the atom-mapped geometries and the
method used for each property. Geometry/Hessian and ESP methods may differ; using
the same saved conformers makes that derivation traceable, not automatically accurate.

| situation | take |
|---|---|
| GAFF2 covers every required interaction, with no unresolved missing terms or warnings, and with all analogies reviewed | **GAFF2 + ABCG2 by default; RESP when requested.** Generate and validate one complete model. |
| GAFF2 is complete but measurably wrong where it matters | retain the validated baseline, refit the affected terms and validate the assembled model |
| a published set covers the intended species and state | retain its documented combinations; validate applicability before changing them |
| no existing model covers it | derive the missing terms with documented references and validate the complete assembled model |

Details, the GAFF2 check and how to spot a fabricated set:
[`references/single_provenance.md`](references/single_provenance.md).

## Procedure

1. **Settle protonation state and conformers first** — both silently become
   permanent. [`references/seed.md`](references/seed.md)
2. **Geometry** in the phase the model will live in (implicit water), including the
   electronic-temperature failure of xTB for multiply charged anions.
   [`references/geometry.md`](references/geometry.md)
3. **Charges for the requested RESP route**: gas-phase HF/6-31G(d) Merz-Kollman ESP, two-stage RESP over the whole
   ensemble, adaptive ESP refinement and independent validation before adoption.
   [`references/charges.md`](references/charges.md)
4. **Bonded terms**: retain validated baseline terms; use ensemble Hessian
   projection when deriving bonds/angles, and relaxed scans to validate and,
   when needed, fit proper torsions.
   [`references/bonded_terms.md`](references/bonded_terms.md)
5. **Validate** the deployed file, then decide between candidate sets by
   reproducing the reference structure, not by comparing force constants; record
   what you chose. [`references/validation.md`](references/validation.md)

Symptom → cause → fix list for the steps above:
[`references/pitfalls.md`](references/pitfalls.md).

## Tools this procedure assumes

| step | tool | note |
|---|---|---|
| geometry, Hessian | [pdb2reaction](https://github.com/t-0hmura/pdb2reaction) with UMA-s-1.2 and xTB ALPB(water) | record the method for each property and the shared conformer identities; validate independently |
| HF and ESP | PySCF; Gaussian 16 as an alternative | gas-phase HF/6-31G(d); specify 6D/5D and an explicit fitting surface; see `references/charges.md` |
| RESP, typing, gaps | AmberTools `antechamber`, `espgen`, `respgen`, `resp`, `parmchk2`, `tleap` | from the `mdflow` conda env |
| stereochemistry | RDKit | CIP codes, ideal-SDF comparison |

## What the finished parameter directory holds

It holds the files referenced by `forcefield.custom_prep` and `custom_frcmod`, plus the record
described at the end of `references/validation.md`. Keep them next to
`system.yaml`; `mdflow prepare` copies them into `a_top/`. Do not put third-party
prep/frcmod files into a repository you distribute (their licences differ).
