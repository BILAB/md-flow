# Seed: settle protonation state and conformer first

For any compound, check the protonation state and the conformer before anything
else. Both are model decisions that silently become permanent: charges are fitted
to one microstate at one geometry, and every later step inherits them.

## Protonation state

Name the species and its net charge explicitly, with the pH it belongs to, and
record which site carries the proton. Do not read it off a downloaded file. Where
the pKa is near the modelled pH, the species is not one state but a mixture, and
*which* states are primary is a decision to record, not to assume: terminal
phosphate pKa values quoted in secondary sources span ATP 6.5–7.7 and ADP 6.4–6.8,
i.e. 9–61 % protonated at pH 7.5, so ATP⁴⁻/HATP³⁻ may be co-dominant rather than
major/minor, and both then need parameterizing. Settle it from a primary source; if
you cannot retrieve one, say so and carry both.

A protonation change is never *only* a charge change. It changes atom types (a
terminal `O3`/`o` becomes `OH`/`oh` plus a hydrogen), and therefore which bonded
terms the model needs — see `single_provenance.md`.

## Conformer

A flexible molecule has no single geometry, and the one you seed from decides the
charges and the force constants. Generate an ensemble by rotating the torsions that
matter, optimise every member at the same level, and carry the ensemble forward.
Record which torsions were scanned and at what step.

## Stereochemistry

Read the source SDF with RDKit, `AssignStereochemistryFrom3D`, record every CIP
code, and write an xyz preserving coordinates and atom order. Verify the formal
charge matches the protonation state you just declared. Re-check the CIP codes
after every later step — stereochemistry silently inverting between a template and a
production topology is a recurring failure.

To check a stereocentre against a reference, fetch the RCSB ideal SDF
(`https://files.rcsb.org/ligands/download/<ID>_ideal.sdf`), run `rdFMCS.FindMCS`
against your molecule, and compare CIP codes on the mapped atoms. This settles
"is this really the native configuration" without eyeballing.
