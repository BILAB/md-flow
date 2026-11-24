# Force-field parameterization for non-standard residues

When `tleap` reports `FATAL: Atom .R<X>.A<Y> does not have a type` for a
ligand, you need a custom topology + parameter pair (`.prep` / `.mol2` +
`.frcmod`). Drop both files in the `system.yaml` directory and reference them
under `forcefield.custom_prep` / `custom_frcmod`.

This file covers the fast routes. When a published set may not cover your
protonation state, when GAFF2 looks wrong on the coordinate that matters, or when
the compatibility of assembled parameters needs checking, use the
`mdflow-parameters` skill (`../mdflow-parameters/SKILL.md`): it checks GAFF2
coverage first, retains validated terms and derives the changes justified by
reference comparisons.

Before MD, validate the chosen charge model and relevant torsion profiles; file
coverage and a successful min/eq alone do not establish parameter accuracy.
For RESP, complete the ESP grid/orientation/conformer checks in
[`../mdflow-parameters/references/charges.md`](../mdflow-parameters/references/charges.md).
For all newly prepared non-standard models, follow the reference-scan and
independent validation procedure in
[`../mdflow-parameters/references/bonded_terms.md`](../mdflow-parameters/references/bonded_terms.md).
Keep GAFF2/ABCG2 as the default; selecting RESP does not waive torsion validation.

## decision tree

```
ligand is a standard biomolecule?
├── yes — already covered by ff19SB / gaff2 → no extra files needed
└── no  — small molecule (single residue)?
    ├── yes — GAFF2 + ABCG2 charges via antechamber (default)
    │         OR GAFF2 + RESP when requested
    │         OR GAFF + AM1-BCC when requested
    └── no  — cofactor (ATP, NADH, FAD, NAD, NADP, GTP, …)
              → validate whole-molecule GAFF2/ABCG2 coverage, or inspect a
                complete, state-matched published model. Do not infer that
                a published name guarantees the right charge/protonation.
                For gaps or a requested RESP derivation, use mdflow-parameters.
```

## community prep / parameter sources

**Do not redistribute these files inside this package** — point your
`forcefield.custom_prep` / `custom_frcmod` at user-supplied copies.

- **AMBER Parameter Database (Bryce, Univ. Manchester)** —
  cofactor (ATP/ADP/AMP/GTP/NAD/NADH/NADPH/FAD/FMN/heme/…), carbohydrate,
  nucleic acid, organic, ion prep + frcmod sets:
  <http://amber.manchester.ac.uk/>
- **R.E.DD.B. (RESP/ESP charge database, q4md-forcefieldtools)** —
  reproducible RESP charges + mol2 libraries for non-standard residues:
  <http://q4md-forcefieldtools.org/REDDB/>
- **Official AMBER ff parameter pages**:
  <https://ambermd.org/AmberModels_organic.php>
- **Ag_smith Qiita series** (Japanese, hands-on RESP recipe):
  <https://qiita.com/Ag_smith/items/430e9efb32a855d4c511>

Before adopting a set, read its frcmod's atom-type list: the Bryce polyphosphate
set for ATP/ADP, for example, is a **deprotonated** set with no `OH` type, so a
protonated terminal phosphate built on it is completed from generic parm10 terms
(a 0.25 kcal/mol `HO-OH-P-O` torsion) without any tleap error.

When you grab files from the Bryce database, keep them under
`<system_dir>/` next to your `system.yaml` and reference them by basename:

```yaml
forcefield:
  custom_prep:    [ATP.prep]                # e.g. from amber.manchester.ac.uk/cof/
  custom_frcmod:  [frcmod.phos]
  extra_atom_types: ['"O3" "O" "sp3"']      # sometimes required by Bryce prep files
```

## A. GAFF2 + ABCG2 fast path (default; no Gaussian needed)

Use this default preparation route when GAFF2 and ABCG2 cover the selected
chemical state. Confirm that the installed AmberTools supports `-c abcg2`.
The mdflow CLI loads supplied parameters; it does not assign ligand charges
automatically. Preserve the native charge calculation, correction-table version,
and all intermediate files for validation.

```bash
# starting from a clean SDF / mol2 of the ligand at the right protonation state
antechamber -i ligand.mol2 -fi mol2 -o lig.prep -fo prepi \
    -c abcg2 -at gaff2 -nc 0 -m 1 -rn LIG -pf n
parmchk2 -i lig.prep -f prepi -o frcmod.lig -s gaff2
```

- `-c abcg2` — ABCG2 charges, using the correction model intended for GAFF2
- `-at gaff2` — GAFF2 atom typing
- `-nc 0 -m 1` — formal net charge 0, singlet (CHANGE for charged / radical)
- `-rn LIG` — 3-letter resname (must match what tleap loads)
- `parmchk2` emits any missing GAFF2 bonded terms into `frcmod.lig`

Drop both files next to your `system.yaml` and reference them:

```yaml
forcefield:
  custom_prep:    [lig.prep]
  custom_frcmod:  [frcmod.lig]
```

For a clean starting `.mol2`, get the SMILES right first then run
`obabel -h` or use a docking tool's output rather than letting antechamber
re-perceive bonds from raw xyz.

### Optional AM1-BCC route

Keep AM1-BCC available when requested. For the combination recommended by
Amber25, use `-c bcc -at gaff`, `parmchk2 -s gaff`, and
`forcefield.general: gaff` in `system.yaml`. Keep this model separate from the
GAFF2/ABCG2 output. Do not silently keep GAFF2 typing or bonded parameters while
claiming to have selected GAFF/AM1-BCC. AM1-BCC includes bond-charge corrections;
raw AM1 Mulliken charges are a different method.

[Amber25, chapter 16](https://ambermd.org/doc12/Amber25.pdf) recommends
GAFF2/ABCG2 or GAFF/AM1-BCC for efficient charge assignment, and accepts
HF/6-31G(d) RESP with either force field. These are method choices, not a universal
accuracy ranking. The [ABCG2 comparison](https://doi.org/10.1021/acs.jctc.5c00038)
shows improved hydration free energies and similar liquid-density accuracy
relative to RESP; it does not establish superiority for every bound cofactor.

## B. RESP charges when requested

RESP remains an available alternative. The following is a Gaussian recipe;
record the chosen geometry and ESP protocol instead of treating one recipe as
universally more accurate than ABCG2. A single-conformer recipe is an input-format
example; complete multi-conformer fitting and ESP accuracy checks where applicable
before adoption. PySCF provides the free HF/ESP alternative described below.

### B1. geometry optimization

```
%mem=60GB
%nprocshared=16
#p opt=(tight) scf=qc b3lyp/6-31+g(d,p)

Title

0 1
<xyz block>

```

Notes:
- blank line after the route line, blank line after coordinates, AND a final blank line — Gaussian is strict.
- omit `geom=connectivity` for pure ab initio runs.
- B3LYP/6-31+G(d,p) is the geometry level of this example, not a requirement of RESP.

### B2. RESP single-point at HF/6-31G(d)

Use the **optimized** coordinates from B1 — DO NOT re-optimize.

```
%mem=60GB
%nprocshared=16
#p hf/6-31g(d) pop=mk iop(6/33=2,6/42=6) scf=tight

Title

0 1
<xyz block from B1 optimized geometry>

```

`pop=mk iop(6/33=2,6/42=6)` enables the Merz-Kollman ESP grid and tells
Gaussian to print the points needed for RESP fitting.

### B3. antechamber → mol2 with RESP charges

```bash
antechamber -i ligand_resp.log -fi gout -o LIG.mol2 -fo mol2 \
    -c resp -at gaff2 -nc 0 -m 1 -rn LIG -pf n
parmchk2 -i LIG.mol2 -f mol2 -o frcmod.lig -s gaff2
```

Name the mol2 after the residue (`LIG.mol2`) and reference it as
`custom_prep: [LIG.mol2]`: `mdflow prepare` names the leap unit after the file, and
the unit has to match the residue name in the PDB.

### B4. sanity checks (often-skipped, often-needed)

- verify the native fitted charge sum and serialized precision; do not round,
  redistribute, or hand-correct charges to force a validation pass
- atom names in `LIG.mol2` match the names in your input PDB (rename in PyMOL or by hand)
- the check below runs without errors (a mol2 is read with `loadmol2`, not `loadAmberPrep`)

```bash
tleap -f /dev/stdin <<'EOF'
source leaprc.gaff2
loadAmberParams frcmod.lig
LIG = loadmol2 LIG.mol2
check LIG
quit
EOF
```

### PySCF as the HF/ESP backend

PySCF can compute gas-phase HF/6-31G(d) and the electrostatic potential needed
by RESP. Use the same molecular-surface grid, atomic radii, units, conformers,
total charge, and equivalence constraints as the chosen RESP protocol, then
fit with AmberTools `resp` in two stages. The
[PySCF electrostatic-potential implementation](https://pyscf.org/_modules/pyscf/tools/cubegen.html#mep)
provides the underlying potential calculation; a visualization cube grid alone
does not reproduce a Merz–Kollman fitting surface. Preserve the grid/ESP files
and validate their conversion and fitted charges against a reference before
claiming an equivalent end-to-end backend. Set `cart=True` explicitly when the
chosen protocol requires six Cartesian d functions; a basis label alone does
not fix that choice. The PySCF checkpoint, surface/export checks and
multi-conformer fitting procedure are described in
[`../mdflow-parameters/references/charges.md`](../mdflow-parameters/references/charges.md).

## C. Multi-residue cofactor (ATP, NADH, …)

Existing community prep files (Bryce, Carlson, Walker) handle most of these.
Place them next to `system.yaml` and load with `loadAmberPrep <file>` /
`loadAmberParams <file.frcmod>`, for example:

```yaml
forcefield:
  custom_prep:    [ATP.prep]
  custom_frcmod:  [frcmod.phos]
  extra_atom_types: ['"O3" "O" "sp3"']   # link gaff2 'O3' → AMBER 'O' sp3
```

The `extra_atom_types` line tells tleap that the prep file's atom type `O3`
maps to the AMBER element/hybridization tuple it expects — required for
phosphate residues borrowed from the Bryce library.

## tleap snippet template

```
source leaprc.protein.ff19SB
source leaprc.water.opc
source leaprc.gaff2

loadAmberParams frcmod.opc
loadAmberParams frcmod.ionslm_126_opc

addAtomTypes { { "O3" "O" "sp3" } }       # only if your prep file requires it
loadAmberPrep ATP.prep                    # multi-residue cofactor
loadAmberParams frcmod.phos
loadAmberPrep lig.prep                    # your custom small molecule
loadAmberParams frcmod.lig

mol = loadPDB complex.pdb
center mol
solvateBox mol OPCBOX 10
charge mol

saveAmberParm mol complex.parm7 complex.rst7
savePDB mol complex.pdb
quit
```

## footguns

- antechamber's bond-perception is bad for unusual rings — supply a clean
  starting `.mol2` (run gnina / OpenBabel `obabel -h`) rather than letting
  antechamber re-bond from xyz.
- Gaussian RESP needs all atoms specified (no `geom=connectivity`).
- For radicals or open-shell species, select an appropriate electronic-structure
  treatment and verify multiplicity, SCF convergence and wavefunction stability;
  see [PySCF stability analysis](https://pyscf.org/user/scf.html#stability-analysis).
  Solvent-polarized RESP is a separately specified model requiring compatibility
  validation, not an automatic fallback from gas-phase ESP; see the
  [R.E.D. methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2918240/).
- Check existing hydrogens and the declared protonation state before generating
  charges; preserve the intended chemical state.

## reference

- Bayly, C. I.; Cieplak, P.; Cornell, W. D.; Kollman, P. A.
  *J. Phys. Chem.* 1993, 97, 10269. (RESP foundational paper)
- Wang, J. et al. *J. Comput. Chem.* 2004, 25, 1157. (GAFF original)
- Ag_smith Qiita: <https://qiita.com/Ag_smith/items/430e9efb32a855d4c511>
- AMBER Manual, "Antechamber" + "parmchk2" sections,
  <https://ambermd.org/Manuals.php>
