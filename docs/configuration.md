# Configuration

English | [日本語](configuration.ja.md)

`system.yaml` holds the settings of the MD and of MM/PBSA. `mdflow init NAME`
writes a starter file to `NAME/system.yaml`.

Write booleans as `true` or `false` without quotes. Integer fields such as
`replicas` require whole numbers. Number fields also accept integers.
Write each key once per mapping.

## minimal system.yaml

```yaml
input: { pdb: complex.cif }
forcefield: { protein: ff19SB, water: opc, general: gaff2 }
mmpbsa:
  receptor_chains: [A]
  ligand_chains: [B]
  method: gb             # or pb (Poisson-Boltzmann; settings under mmpbsa.pb)
hpc: { site: local }     # or pbs / torque / slurm / uge / path to your own profile YAML
```

If the ligand has the chain ID of the protein, as in most deposited structures,
give `ligand_mask` in place of the chains: `mmpbsa: { ligand_mask: ":LIG" }`
selects the ligand by its residue name, and everything else is the receptor.
For mmCIF input, use the full chain IDs in `receptor_chains` and `ligand_chains`.
Without any of these keys, the second chain is the ligand. mdflow stops if another molecule could be meant: in a dimer
of equal chains, or if the second chain is a peptide or a nucleic acid and the complex holds a small molecule.

Two settings follow others if you leave them out: `mmpbsa.radii` follows `mmpbsa.igb` (`mbondi3` for 8, `mbondi2` for 2
and 5, `mbondi` for 1, `bondi` for 7), and `mmpbsa.saltcon` follows `solvent.ion_concentration`.

## water models other than OPC

A `forcefield.water` other than `opc` also needs `water_box`, `water_frcmod`, and
`ions_frcmod` (TIP3P: `TIP3PBOX`, `frcmod.tip3p`, `frcmod.ionsjc_tip3p`); mdflow stops at
load time otherwise, since the box and the ion parameters would still be OPC's.
`prepare` shrinks the box of `solvateBox` to the atoms and removes the water that then
overlaps across the faces, so that the first NPT run starts near 0.9 g/cm³. The number of
salt pairs follows from the number of water molecules, not from the volume, which shrinks during
the equilibration: `ion_concentration: 0.15` is one pair for 369 water molecules. Counter-ions
of the net charge are added to these pairs.

## solute structure in `input.pdb`

`prepare` copies `input.pdb` to `a_top/complex.cif`, and the `equilibrate` stage
sizes its positional-restraint mask from that file as
`:1-{n_solute_residues} & !@H=`. The count comes from
`pdb.solute_residue_count()`, which skips water and the salt ions (`Na+`, `Cl-`,
`K+`; the residue names are in `defaults.py`), so crystal waters carried in the
input do **not** end up restrained, while other ions such as Mg²⁺ count as
solute. The mask needs the solute residues first in the topology: tleap moves
the water behind them but keeps the input order of everything else. A salt ion
(`NA`, `CL`, `K`) listed before a ligand in the input would therefore sit inside
the mask and push the ligand out of it, so `equilibrate` stops with an error
naming that residue; list such ions after the ligand, or drop them.
For mmCIF input, `a_top/residue_map.json` maps each original solute chain,
residue number and insertion code to its LEaP and final topology indices.

Check it once per system — the stage prints the mask it derived, `c_eq/md1.in`
records what was used, and the equilibration gate compares the two:

```console
$ grep restraintmask rep01/c_eq/md1.in
  ntr=1, restraintmask=':1-234 & !@H=', restraint_wt=10.0,
```

## restraints: two atoms give a distance, three give an angle

```yaml
restraints:
  distance:
    - atoms: [":11@OG", ":234@PG"]          # 2 atoms -> distance, Angstrom
      r1: 0.0
      r2: 0.5
      r3: 3.3
      r4: 8.0
      k: 10.0                               # kcal/mol/A^2
      comment: forming bond
    - atoms: [":453@O44", ":453@C66", ":453@CAH"]   # 3 atoms -> ANGLE about the middle one
      r1: 0.0                               # r1..r4 in DEGREES
      r2: 85.0
      r3: 135.0
      r4: 180.0
      k: 100.0                              # kcal/mol/rad^2  (AMBER uses k*dtheta^2, no 1/2)
      comment: Buergi-Dunitz window
```

A distance may leave out any number: the defaults are `r1: 0`, `r2: 0.5`, `r3: 3.2` and `k: 2`, and `r4` is 8 Å, or
`r3` + 3 Å if `r3` is above 5 Å. An angle needs `r2`, `r3` and `k`. mdflow stops if the numbers are not in order or leave
no force outside the window.

Both forms go into the same `disang.rst` and are applied by `minimize`,
`equilibrate`, `rest_pr`, and `pre_pr` (and by `production` with
`md.production.restraints: true`).

Select an atom as `:INDEX@ATOM`, where `INDEX` is the sequential residue index of the
topology, not the residue number of the input. With a chain prefix, as in `AA:42@SG`,
mdflow stops if that residue was in another chain of the input. For mmCIF input,
`a_top/residue_map.json` lists the original number of each residue with its index.

**Do not encode an angle as a 1–3 distance.** The law-of-cosines conversion has to
assume fixed lengths for the two angle-defining legs, so the angle window drifts with the
distance being sampled: an 85–135° window converted at r = 3.6 Å (with a 1.239 Å
C=O) becomes 94–156° at r = 3.40 Å and 78–123° at r = 3.76 Å. It also leaves
an escape route — holding the angle at 75° and letting r grow to 3.83 Å
satisfies the 1–3 floor equally well — so tightening the surrogate drives the
*distance* out instead of fixing the angle.

## equilibration options worth knowing

| key (under `md.equilibrate`) | default | reason to change it |
|---|---|---|
| `keep_trajectories` | `true` | `false` deletes `c_eq/md*.nc` after the stage. Keep them to inspect the equilibration or to re-measure a restrained coordinate afterwards. |
| `ntwx` | 5000 | 10 ps/frame, about 100 frames over the default 1 ns equilibration. |
| `dumpfreq` | `ntwx` | Steps between restraint-trace records (`<segment>_dist.dat`). AMBER writes the `DUMPAVE` file **only** when a `DUMPFREQ` weight change is present, so this is what makes the restraint trace exist. |

## defaults

Numerical MD and MM/PBSA defaults live in `src/mdflow/defaults.py`. Override them
in `system.yaml`; never hand-edit a rendered `.in` file. Analysis windows, block
size, PCA component count, and snapshot method/count/seed require explicit inputs.
See [methods and default-value rationale](../skills/mdflow/methods_and_defaults.md)
for primary references, exact settings, and the limits of the validation evidence.
Reports should cite the methods actually used and justify overrides with their
values, units, and sources or practical reasons.
