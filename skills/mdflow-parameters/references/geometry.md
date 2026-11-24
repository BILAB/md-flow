# Geometry: UMA-s-1.2 + xTB ALPB(water)

```bash
pdb2reaction opt -i seed.xyz -q <CHARGE> -m 1 -b uma \
  --solvent water --solvent-model alpb --thresh baker -o uma_opt_water
```

`-b uma` defaults to model `uma-s-1p2`, task `omol`. `--thresh baker` gives a tight
minimum. Minutes per ligand on 8 CPU cores; no GPU needed.

## Preserve the ensemble used for custom derivation

Retain validated baseline bond/angle parameters when deriving multi-conformer
charges (`charges.md`). If custom ensemble-averaged force constants are also
needed, evaluate Hessians on the same saved, atom-mapped geometries:

```
for each conformer:
  pdb2reaction opt -i c.xyz  -q Q -b uma --solvent water --solvent-model alpb --thresh baker -o opt_c
  <PySCF HF/ESP on opt_c/final_geometry.xyz>          -> charges  (charges.md)
  pdb2reaction sp  -i opt_c/final_geometry.xyz -q Q -b uma \
        --solvent water --solvent-model alpb --hess    -> bonded terms (bonded_terms.md)
```

Record the geometry hash and method for every evaluation. ESP and Hessian
calculations may run separately on those unchanged geometries; neither requires
re-optimization. Shared conformers make custom derivation traceable but do not
establish compatibility or replace validation of the assembled model.

## Optimize in solvent, not vacuum

For a zwitterion or a multiply charged species the gas phase is not a mild
approximation, it changes the answer. Phospholysine (N-ζ bonded to CE/P/H/H,
formally +1 against a −2 phosphate) gave N–P 2.0973 Å in vacuum and **1.8880 Å with
ALPB water**; experimental phosphoramidate is about 1.77 Å and the literature
force-field value 1.840 Å. Gas-phase HF/6-31G(d) independently gave 2.156 Å, so
this is not a method artifact — in vacuum the species genuinely relaxes along
dissociation toward a planar metaphosphate-like PO₃. A model that fitted its bond
term to the gas-phase minimum ended up with r0 = 2.166 Å and had to disable 1-4
Coulomb (SCEE=1000) to keep it stable.

## The xTB electronic-temperature failure

The ALPB correction is `dE = E(solvent) − E(vacuum)` and pdb2reaction runs **both**
legs. The vacuum leg is where multiply charged anions fail: with no solvent to bind
the excess electrons the frontier manifold goes near-degenerate, the SCC iterator
sloshes charge between the degenerate orbitals and never settles. Symptom in
`run.log`:

```
XTBError: xTB failed (mode=grad, solvent_model=alpb, solvent=none) rc=1
  scf: Self consistent charge iterator did not converge
  HL-Gap   0.0052259 Eh   0.1422 eV      <- near zero, this is the diagnosis
```

**Raising `--iterations` does not help** — verified: 500 iterations converge to the
same solution with the same gap. The fix is Fermi smearing at a finite electronic
temperature, which gives near-degenerate orbitals fractional occupation so a small
reordering no longer flips the density discontinuously. xTB's default is **300 K**.
Measured on one seed: 300 K gap 0.0030 Eh, 500 K 0.0050, 1000 K 0.0098, 5000 K
0.0548.

Inject it without patching code — `_build_xtb_cmd` shlex-splits `calc.xtb_cmd`, so
extra tokens reach both legs:

```yaml
# etemp.yaml, passed as --config
calc:
  xtb_cmd: "xtb --etemp 500"
```

Three rules:

- **Per species, decided by test.** Not uniformly. The correction is a delta used
  for geometry, not an energy compared across molecules, so it does not need to
  match between species.
- **Charge magnitude does not predict it.** In one set a −4 and two −3 converged at
  the default while a different −3 did not. Test, do not assume.
- **Use the smallest value that works.** Fractional occupation makes the xTB energy
  a free energy with an electronic-entropy term; one seed moved 0.94 kcal/mol at
  500 K and 3.3 kcal/mol at 5000 K. Both legs carry it so it largely cancels, but
  needing it at all is a symptom of a near-degenerate vacuum species, not a better
  description. State the value used in Methods.
