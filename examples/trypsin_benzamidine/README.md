# β-trypsin + benzamidine (PDB 3PTB) — unsupported-bond input example

English | [日本語](README.ja.md)

A standard small-molecule MMPBSA benchmark: bovine β-trypsin (223 residues)
bound to benzamidine (BEN, a +1 amidinium inhibitor).

The protein has six disulfide bonds. Preparation preserves their source
annotations and rejects this input because mdflow does not construct
inter-residue covalent bonds. This is a rejection example, not a validated
automatic-MD example. Never remove the bond annotations to make it run.

## Files

| File | Source | Notes |
| --- | --- | --- |
| `complex.cif` | RCSB PDB 3PTB | raw deposit, all entities in auth chain A |
| `prepare_input.py` | this repo | gemmi script: split protein + BEN into chain A / B, drop Ca²⁺ + waters |
| `prepare_ligand.sh` | this repo | antechamber + parmchk2: BEN.pdb → BEN.prep + frcmod.BEN (GAFF2 + ABCG2, charge +1) |
| `system.yaml` | this repo | mdflow config |

## Run

```bash
# 0. activate the mdflow conda env (parmed/gemmi/biopython etc.)
conda activate mdflow

# 1. split BEN out of chain A
python prepare_input.py

# 2. parameterize BEN (requires AmberTools — antechamber, parmchk2)
source /path/to/ambertools/amber.sh
bash prepare_ligand.sh

# 3. confirm that unsupported disulfides stop preparation
mdflow run -c system.yaml --to prepare  # expected nonzero exit with a bond diagnostic
```

The bundled 3 ns/60-frame settings are configuration examples. They do not
establish a correctly bonded trypsin topology or authorize proceeding past
the rejection. A separately prepared, bond-validated AMBER system needs its
own validation before MD or MM/PBSA.

## What the configuration describes

- **Custom ligand inputs**: tleap would load `BEN.prep` + `frcmod.BEN` after
  the standard ff19SB / OPC / GAFF2 force fields, then solvates the 2-chain
  complex in OPC water with 0.15 M NaCl
- **GAFF2 + ABCG2 default; RESP and AM1-BCC alternatives**: see `skills/md-flow/forcefield_setup.md` §A–B
- **MMPBSA partition**: `receptor_chains: [A]` + `ligand_chains: [B]`.
  The configuration alone supplies no validated binding-energy result.

## Source

Marquart, M.; Walter, J.; Deisenhofer, J.; Bode, W.; Huber, R. The geometry
of the reactive site and of the peptide groups in trypsin, trypsinogen and
its complexes with inhibitors. *Acta Crystallogr. B* **1983**, *39*, 480–490.
RCSB PDB: <https://www.rcsb.org/structure/3PTB>
