# a_top: prepare AMBER topology from CIF/PDB

## scope

`mdflow prepare -c system.yaml` runs:

1. Convert mmCIF to PDB with temporary chain IDs and residue numbers for LEaP.
2. Save the solute layout for TER reinsertion.
3. `tleap` solvate → `solvated.parm7 / .rst7`
4. shrink the box to the atoms, and remove the water that then overlaps across the
   faces
5. replace water by Na⁺/Cl⁻ (or the monovalent ions set as `ion_pos` and `ion_neg`) →
   `ionized.pdb`
6. TER reinjection from source chain breaks and polymer-sequence metadata;
   author-number gaps alone do not define a peptide break
7. Rebuild the AMBER files in the same box. Verify the box in both the topology and
   the restart, neutrality, and the numbers of ions.

The salt is the counter-ions of the net charge plus the pairs that give `ion_concentration`
relative to the water: 0.15 M is one pair for 369 water molecules. The volume is not used,
because the box shrinks during the equilibration. Ions take the places of random water
molecules at least 6 Å from the solute and from each other (less in a box without that
room), always the same ones for the same system.

Outputs land under `<workdir>/a_top/`.
For mmCIF, `residue_map.json` records the original solute chain IDs, residue
numbers and insertion codes with their LEaP and topology indices.

## minimum config

```yaml
input:
  pdb: complex.cif                # or complex.pdb (relative to system.yaml dir)
forcefield:
  protein: ff19SB                 # leaprc.protein.<name>
  water: opc                      # leaprc.water.<name>
  general: gaff2                  # leaprc.<name>
solvent:
  buffer_A: 10.0                  # Å of OPC water padding around solute
  ion_concentration: 0.15         # M, relative to the water
```

## adding a non-standard ligand (cofactor / substrate)

Four routes, in order of decreasing convenience:

1. **Common cofactor (ATP / ADP / NADH / FAD / GTP / heme / …)** — grab the
   community prep + frcmod from the AMBER Parameter Database
   (<http://amber.manchester.ac.uk/>), drop into `<system_dir>/`. Check that the
   set defines every atom type of **your protonation state** — a set made for the
   deprotonated species has no type for the protonated one and tleap fills the
   gap from generics without a warning (see `../mdflow-parameters/`).
2. **Covered organic molecule** — the default is
   `antechamber -c abcg2 -at gaff2 ...`, followed by `parmchk2 -s gaff2`.
   Retain raw outputs and validate the complete model. See `forcefield_setup.md` §A.
3. **RESP or AM1-BCC when requested** — HF/6-31G(d) ESP → two-stage RESP
   fitting, or the documented GAFF/AM1-BCC route. PySCF can supply the HF/ESP
   calculation after its surface-grid/export workflow is validated. See §A–B.
4. **A species no set covers, or GAFF2 measurably wrong on the coordinate that
   matters** — derive geometry, charges and bonded terms from one conformer
   ensemble. See the `mdflow-parameters` skill.

Reference from `system.yaml`:

```yaml
forcefield:
  custom_prep:    [ATP.prep]                # path/basename relative to system.yaml
  custom_frcmod:  [frcmod.phos]
  extra_atom_types: ['"O3" "O" "sp3"']      # sometimes required by community prep files
```

## input requirements

- **`input.pdb` must be the solute.** `prepare` copies it to `a_top/complex.cif`
  and `equilibrate` sizes its positional-restraint mask from that file (see
  `run_md.md`).
- **TER records.** `prepare` preserves source breaks and uses chain/subchain
  boundaries and polymer-sequence metadata. An author-number gap without
  unambiguous sequence metadata is rejected rather than converted into a break.
  A docked pose with a blank chain ID and
  contiguous numbering across two protomers has neither, and tleap will fuse the
  chains. Insert TER after every OXT-bearing residue and every non-polymer residue
  before handing it in.
- **Custom files are dispatched on the extension:** `.mol2` → `loadmol2`,
  `.lib`/`.off` → `loadOff`, anything else → `loadAmberPrep`. A modified *residue*
  with head/tail connect records needs the `.lib`/`.off` form.
- **tleap names a mol2 unit after the FILENAME.** `LIG_n5.mol2` defines unit
  `LIG_n5`; if the PDB asks for residue `LIG`, every atom comes back "does not have
  a type" and tleap exits 31. Name the file after the residue.
- **Reaction-defining atoms of a custom residue go into the PDB explicitly.** When
  they are omitted (for example the P/O1P/O2P/O3P of a phosphorylated residue),
  LEaP completes them in the template's orientation and the geometry changes with no
  error — one forming-bond distance went from 6.34 Å to 8.51 Å. Write the atoms into
  the PDB before LEaP and assert the original distances and angles after the build.
- **N-terminal hydrogens** must carry the template's names (`H1`/`H2`/`H3`) or LEaP
  cannot type them (it stops on an NMET). Rename only those; change no coordinate,
  other atom or force field.

## check the protein before `prepare`

mdflow copies `input.pdb` as it is. It does not protonate, choose alternate locations, rebuild
missing residues or bond residues; AMBER settles the following without telling you (page
numbers are PDF pages of the Amber24 manual).

| item | if you do nothing | what to do | check |
| --- | --- | --- | --- |
| histidine | a plain `HIS` becomes `HIE` (p.226) | rename every atom of each His that matters to `HID`, `HIE` or `HIP` (PROPKA, H++, your own judgement) | the residue names in `a_top/complex.pdb` |
| alternate locations | location `A` is kept (p.226) | hand in the conformer you want | no altloc letters left in `input.pdb` |
| chain breaks and ends | a missing `TER` fuses the pieces; a `TER` without caps leaves charged termini (pp.226–229) | `TER` at every break, `ACE`/`NME` where the ends should not be charged; missing residues are not rebuilt | terminal residues in `complex.pdb`; the net charge in `prepare_summary.json` |
| disulfide | the pairs declared in the input (PDB `SSBOND`, mmCIF `disulf`) become `CYX` and are bonded; an undeclared pair stays two free Cys | keep the `SSBOND` / `disulf` records; add one for a disulfide the deposit lacks | `prepare` stops unless the S–S bond count equals the declared pairs, each ≤ 2.5 Å; `prepare_summary.json` lists `disulfides` (count them as below) |
| crystal waters | tleap moves them behind the solute; they are not position-restrained | keep those the chemistry needs; restrain one by index after `prepare` (`distance_restraints.md`) | its residue index in `complex.parm7` |
| ions | Mg, Zn count as solute, `NA`/`CL`/`K` as solvent; a salt ion listed before a ligand stops `equilibrate` | list salt ions after the ligand, or drop them | — |

```bash
python - <<'EOF'
import parmed as pmd
p = pmd.load_file("a_top/complex.parm7")
print(sum(1 for b in p.bonds if b.atom1.name == b.atom2.name == "SG"), "S-S bond(s)")
EOF
```

`pdb4amber` (cleaning, `--reduce` for hydrogens; `--dry` drops every water and `--prot` the
residues it cannot type, pp.225–229) and AmberTools 26's interactive `proprep` (detects
disulfides and metal coordination, writes tleap input) can prepare the structure; mdflow
calls neither, so read their output before it becomes `input.pdb`.

## system built elsewhere (`input.parm7`)

A solvated, neutral AMBER topology that another tool built is given with its
coordinates in place of `input.pdb`. Examples are the output of a tleap script
and a topology with inter-residue bonds other than disulfides, which `prepare`
does not build.

```yaml
input:
  parm7: built/system.parm7
  rst7: built/system.rst7       # one file, or one per replica: [a.rst7, b.rst7, c.rst7]
  start: minimize               # the stage that starts from these coordinates
```

`prepare` builds nothing for this input. It checks the files and copies them
unchanged to `a_top/complex.parm7` and `a_top/complex.rst7` (`complex.repNN.rst7`
for a list). With `input.rst7` it also writes `a_top/complex.pdb`, for looking up
residue numbers. `a_top/prepare_summary.json` records the SHA-256 of each input
file, and a later run with changed input files stops until `prepare` is redone
with `--force`. Either `forcefield` or `solvent` together with `input.parm7` is
an error.

The checks stop on:

- a topology in CHARMM (chamber) or AMOEBA format;
- coordinates whose atom count differs from the topology's, or without a
  periodic box;
- a net charge whose absolute value is 0.001 e or more;
- with `start: minimize` or `equilibrate`, water or a salt ion before a solute
  residue, because the positional-restraint mask is `:1-N`;
- with `start: rest_pr`, `pre_pr` or `production` and `replicas` of 2 or more, a
  single restart that holds velocities, unless `input.coordinates_only` is true.

| `input.start` | coordinates | stages that run after `prepare` |
|---|---|---|
| `minimize` (default) | the system as built | all |
| `equilibrate` | a minimized structure | equilibration onward. The gate measures solute RMSD from these coordinates instead of `b_min/min2.rst7` |
| `rest_pr`, `pre_pr`, `production` | the restart of an equilibrated run, with or without velocities | that stage onward. The gate is skipped, and `mdflow gate` stops because there is no equilibration to check |
| `mmpbsa` | `input.trajectory` (NetCDF; one file, or one per replica) in place of `input.rst7` | MM/PBSA on that trajectory |

`rest_pr` and `pre_pr` run only with restraints, so `start: rest_pr` or
`pre_pr` without `restraints.distance` is an error. A list in `input.rst7` or
`input.trajectory` has one file per replica, in the order of the replicas, and
loading the config stops unless its length equals `replicas`. A parm7 carries
no chain IDs, so write restraint atoms without a chain prefix (`":311@C1"`) and
choose the MM/PBSA ligand with `mmpbsa.ligand_mask` (`run_mmpbsa.md`).

With `start: rest_pr`, `pre_pr` or `production`, a restart that holds
velocities is continued from them (`irest=1, ntx=5`). A file without
velocities, and any file under `input.coordinates_only: true`, starts the first
segment with `irest=0, ntx=1` and velocities drawn for each replica at the
temperature of the stage. `repNN/run.log` records what the run did (event
`velocities`, source `drawn` or `input.rst7`). A single restart that holds velocities would start every
replica from the same state. To continue two or more replicas, give restarts
that differ in coordinates, velocities or box. A continuation retains the
restart time. With new velocities, the time starts at 0 ps.
`input.coordinates_only: true` with any other `start` is an error.

`prepare_summary.json` holds `image_distance_when_turned_A`: the narrowest width of the box at 1 g/cm³ less the
largest diameter of the solute. During a long run the solute turns, and two periodic images of it can come this close.
If the value is well below `cut` (10 Å), as for elongated proteins, raise `solvent.buffer_A`.

## known footguns

- `tleap` `solvateBox mol OPCBOX 10` works in most cases. If you hit
  "No bonds found" warnings or `FATAL: Atom does not have a type`, your
  PDB likely carries a hetero residue without a force-field entry — see
  `forcefield_setup.md`.
- `parmed` round-trip can fail if AMBER 24's bundled `parmed` is on
  PYTHONPATH ahead of your conda env (numpy 2.x removed `numpy.compat`).
  AmberTools 25's bundled `parmed` works directly; use AmberTools 25 if
  available. The package evicts AMBER 24's parmed automatically; if you
  still see `numpy.compat`, run `unset PYTHONPATH` after sourcing
  `amber.sh`.
- For multi-chain enzymes where chain B caps chain A's active site,
  set `mmpbsa.receptor_chains: [A, B]` (or whichever chains belong to
  receptor) explicitly.

## reference

- AMBER Reference Manual, "Building structures with tleap" chapter.
  <https://ambermd.org/Manuals.php>
- Ag_smith Qiita series, ligand parameterization recipe (Gaussian RESP →
  antechamber → parmchk2). <https://qiita.com/Ag_smith/items/430e9efb32a855d4c511>
