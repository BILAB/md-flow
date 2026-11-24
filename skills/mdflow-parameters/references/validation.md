# Validate before adopting, and record what you chose

## Structural checks

- the native charge sum matches the declared integer and protonation state within
  the recorded serialization precision; do not redistribute charge to force a pass
- every CIP code matches the seed and the intended chemistry
- chemically equivalent atoms carry equal charges and the same atom type
- geometry is chemically sane: a triphosphate has not splayed open, a transferred
  proton is still on the oxygen you put it on, heavy-atom drift from the seed is small
- when a published reference exists for a related species, reproduce it to check
  implementation and limited transferability; agreement does not replace
  target-specific validation of chemical state, energies or torsion profiles.
  Mark unsupported extrapolations as provisional

## Parameter accuracy before MD adoption

Complete [ESP refinement and validation](charges.md#esp-accuracy-before-adopting-resp-charges)
when using RESP and [proper-torsion validation](bonded_terms.md#proper-torsion-validation-and-fitting-before-md)
for the relevant internal coordinates. Preserve reference energies, achieved
angles, fit/held-out splits, grid/conformer sensitivity, deployed parameters and
the comparison with criteria selected for the intended use. Reuse earlier evidence
only when chemical state, parameter hashes and applicability match.

Check the assembled model's relative conformer energies, torsion minima/barriers
and independent structures, including any important parameter analogies. Validate
a UMA-derived fit with independent quantum-chemical reference data. Then use
ordinary minimization and equilibration to diagnose integration, topology and
structural stability. Passing those MD checks does not waive missing ESP or
torsion evidence. A provisional exception requires an explicit decision naming
the molecule, omitted checks and permitted use; retain those limitations in the
report and do not generalize the exception to another system.

## Check the DEPLOYED file, once per species

Adopting a protocol and deploying it are two different events, and only the second
one reaches the simulation. Before anything queues, diff each deployed file's
charges against the fit you believe produced it, by atom name:

```bash
python3 -c "
def q(p):
    o={};f=0
    for l in open(p):
        if l.startswith('@<TRIPOS>ATOM'): f=1; continue
        if l.startswith('@<TRIPOS>BOND'): break
        if f:
            w=l.split()
            assert w[1] not in o, 'duplicate atom name '+w[1]
            o[w[1]]=float(w[-1])
    return o
a,b=q('$DEPLOYED'), q('$FIT')
assert a.keys()==b.keys(), sorted(set(a)^set(b))
print('max|dq| =', max(abs(a[k]-b[k]) for k in a))"
```

`max|dq| = 0.00000` against the fit you INTENDED is the pass. The same number
against a fit you superseded is the failure, and it is silent: a retyping or
renaming step that is uniform across species will happily be handed the wrong input
file for some of them. Seen once, where a five-conformer protocol adopted for four
nucleotides had reached only two — the other two reproduced their single-conformer
`6/41=10` fits exactly, with the wrong charges already queued for MD.

Refitting the two laggards moved charges by RMS 0.21 e, up to 0.72 e on a single
buried atom, and shifted the reactive phosphate group total by 0.09 e. Do not assume
the difference between one conformer and five is cosmetic.

Two habits that make this cheap:

- **Deploy with a script, not inline commands.** Charges transferred positionally
  onto a named, typed template must be guarded on the element sequence, and the
  previous file kept (`<name>.pre_n5`). An inline `antechamber` in a scratch
  directory leaves no record of which input it read.
- **State the species AND the fit in the same sentence** when recording the model:
  "ADP = GAFF2 types + ADP³⁻ n5 charges (5 conformers, 6/41=4)". A record that names
  only the protocol cannot be checked against the file.

## Deciding between two candidate sets: compare STRUCTURES, not constants

Comparing force constants directly does not settle which set to adopt. Seminario
takes the curvature of whatever surface it is given, so force constants derived from a
softer reference PES come out systematically smaller than those fitted at a
different level — in one case every angle constant was about a third of GAFF2's
while the equilibrium values agreed to a few degrees. That difference may be
physical or may be an artefact of the projection, and the numbers alone cannot say
which.

**Judge by whether the model reproduces the reference geometry.** Minimise the
molecule under each candidate parameter set and measure the deviation from the QM/ML
reference structure, on the internal coordinates that matter for the science:

```
for each candidate set (GAFF2, ensemble-derived, published):
  build a gas/implicit-solvent topology with that set
  minimise from the reference geometry
  report mean and max |deviation| in the bonds and angles of the reactive group
```

For a diphosphate whose reaction forms a bond two atoms from the phosphorus, GAFF2
missed the P-centred angles by **6.3° mean / 10.8° max** against the UMA-s-1.2/ALPB
reference, against **2.2 / 7.7** for the alternative — and the cost was recorded too
(bond lengths worsened from 0.014 to 0.022 Å mean). Report both directions; a set
that wins on angles and loses on lengths is a choice, not a verdict.

Use a **charged-species-appropriate environment** for the comparison minimisation.
A charged ligand in vacuum gives artefacts that vanish under GB/implicit solvent —
one ligand went to 9.6° out-of-plane in vacuum and 1.0–2.3° under GB.

Only a measured failure on a coordinate that matters justifies leaving a complete,
citable set.

## Validate the assembled force field, not one distance

A single matched distance is not a validation. Once Hessian-derived bonded terms are
built in, check the assembled force field's energies, forces and structure on
conformers independent of the fit, with the final charges, types and solvent. Do not
repair a distance by tuning r0, switching SCEE off or moving the proton. Check that a
new custom atom type did not leak into ordinary residues (one custom type silently
changed the bond term of nine ordinary lysines).

## Record what you chose

Charges, geometries and bonded terms are only reusable if the conditions travel with
them. Keep in the parameter directory: the source structure and its hash, the
optimization level and solvent model, the electronic temperature actually used per
species and why, the ESP basis and the reason for it, any frozen internal coordinate
during the ESP geometry, the parmchk2 penalties accepted, and the published
reference if one was adopted instead of derived.

Also record, because they are model decisions and not derivable from the files:

- **the protonation state**, its net charge, the pH it belongs to, the protonated
  site, and the pKa evidence — including "unsettled, both states carried"
- **the conformer ensemble**: which torsions were scanned, at what step, how many
  members survived, and which geometry is the reference minimum
- **the comparison that justified the chosen set**, with the deviations in both
  directions, not only the one that favours the choice
