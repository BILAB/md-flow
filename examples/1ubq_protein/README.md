# 1UBQ install-verification example

English | [日本語](README.ja.md)

Ubiquitin (PDB 1UBQ, 76 residues, single chain) — used to confirm the
`a_top → minimize → equilibrate → production` path runs end-to-end on your
environment.

## Run

```bash
cd examples/1ubq_protein
mdflow run -c system.yaml --to production
```

The example uses CPU sander from the environment in `conda-env.yml`.
The installation check took about 25 seconds on a test machine with two CPU
threads available (serial sander).

## Reason for omitting the mmpbsa stage

1UBQ has no second chain / no ligand, so `mdflow mmpbsa` would raise
`Cannot derive ligand mask` from `pdb.derive_mmpbsa_masks`. For a real
protein–ligand MMPBSA worked example see [`../trypsin_benzamidine/`](../trypsin_benzamidine/).

## Source

Vijay-Kumar, S.; Bugg, C. E.; Cook, W. J. Structure of ubiquitin refined at
1.8 Å resolution. *J. Mol. Biol.* **1987**, *194*, 531–544.
RCSB PDB: <https://www.rcsb.org/structure/1UBQ>
