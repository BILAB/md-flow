# Integration tests (cluster-dependent)

Tests in this directory exercise the binary stack — `tleap`, `gmx`,
`pmemd.MPI` / `pmemd.cuda_SPFP`, `MMPBSA.py.MPI`, `antechamber`. They
cannot run on a clean GitHub Actions runner and are **excluded from CI**
via `pytest --ignore=tests/integration` in `.github/workflows/ci.yml`.

## Running locally

After the cluster's AMBER + GROMACS stack is on PATH:

```bash
source /path/to/ambertools/amber.sh
source /path/to/pmemd/amber.sh
export GMX=/path/to/gromacs/bin/gmx
conda activate mdflow
python -m pytest tests/integration -q
```

Tests that need a GPU set `MDFLOW_FORCE_CPU=1` if `pmemd.cuda_SPFP` is
not on PATH (e.g. Blackwell-only nodes with stock AMBER 24 builds —
see "picking AMBER versions" in the top-level README).

## Honest status

`test_openmm_parity.py` builds a small solvated peptide with tleap and compares
sander's single-point and restraint energies with the OpenMM engine's forces
(needs `tleap`, `sander` and OpenMM). No other integration tests live here yet.
End-to-end smoke validation has been done out-of-band on a 2-chain test
protein and on `examples/trypsin_benzamidine/`. Promote those into pytest
fixtures here when stabilizing a public release.
