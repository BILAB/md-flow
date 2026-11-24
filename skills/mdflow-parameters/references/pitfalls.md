# Parameter pitfalls (symptom → cause → fix)

## Input structure and charge

- **antechamber turns an aromatic ring sp3, types a ketone O as `os`, adds extra
  bonds** → predicted (AlphaFold/Boltz-type) or docked coordinates were handed over
  and antechamber inferred bonds from distances → re-embed from a clean SMILES with
  RDKit first. Detect the damage by atom-type counts (aromatic `ca`/`na` = 0, an `os`
  that is not in the SMILES) and by a bond-length change > 0.5 Å across minimisation.
  Avoid atom names such as `CL1` (two-letter element + digit): tleap reads them as
  chlorine.
- **antechamber/sqm stops on an odd electron count** → the charge declared for a
  hydrogen-bearing cofactor does not match where its protons actually are → check
  every hydrogen's local distances and the retained bonds across residue
  boundaries, then make species, charge and attachment agree before choosing `-nc`.
  A proton that moved to a neighbouring residue during a QM step is not in the
  classical topology: compare before declaring them consistent. Do not add hydrogens
  to a structure that already carries protons until you know whether an existing one
  must move.
- **Residue renamed for a protonation state, but MM does not care** → deleting a
  hydrogen and renaming the residue (CYS→CYM) changes neither charges nor types →
  use that state's residue parameters and confirm charges and types in the parm7. A
  charge given to a QM region does not repair the topology.
- **AM1-BCC charges differ from run to run** → sqm cuts the SCF short for a ligand
  that converges badly (a tighter `scfconv` makes it worse) → when reproducibility
  matters, build the parameters once and reuse that file instead of re-running
  antechamber.

## Obtaining existing parameters

- **tleap says `does not have a type`** → look in the shared databases first: the
  AMBER Parameter Database (<http://amber.manchester.ac.uk/>), R.E.DD.B.
  (<http://q4md-forcefieldtools.org/REDDB/>), the organic force-field page on
  ambermd.org. Keep prep/frcmod next to `system.yaml`, not in a distributed
  repository (licences). If the prep's atom type is unknown to GAFF2, add it with
  `forcefield.extra_atom_types` and fill the remaining terms with
  `parmchk2 -f prepi -s gaff2`. Write the source down in a PROVENANCE file.

## Validation

- **"Validated" on one distance** → once Hessian-derived bonded terms are built in,
  check the assembled force field (energy, forces, structure) on conformers
  independent of the fit, with the final charges, types and solvent. Do not fix a
  distance by tuning r0, disabling SCEE or moving the proton, and check that custom
  atom types do not change ordinary residues.

## Tools

- **PBS Pro `-v` splits on commas**, so a value containing a comma (a scan list, a
  Python literal) fails with `qsub: cannot send environment with the job` → put such
  values in the script, not in `-v`.
- **`pdb2reaction -s/--scan-lists` is variadic.** A heredoc that collapses a line
  continuation leaves a literal-space argument that is parsed as an empty second
  scan list → keep the whole invocation on one line.
- **ParmEd import hangs on CPU-only nodes** unless `OPENMM_PLUGIN_DIR` points at an
  empty directory.
