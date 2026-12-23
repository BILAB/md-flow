# Engines and AMBER builds

English | [日本語](engines.ja.md)

pmemd is the default MD engine, and `md.engine` selects `sander` or `openmm`
instead. [pmemd and sander](#pmemd-and-sander) describes how to get pmemd.

Before a restrained sander or pmemd segment, mdflow makes molecules whole and
places the restrained atoms together in the periodic images used for forces.
When coordinates move, `run_record.jsonl` records the hash of the imaged restart. OpenMM
applies the same imaging rule to restraints and their traces during the run,
including in skewed boxes.

## pmemd and sander

The MD engine can be pmemd, sander or OpenMM. pmemd is free for non-commercial
use; sander and OpenMM are free and open source. To use pmemd, the default
engine, install it from <https://ambermd.org/GetAmber.php> and source its
`amber.sh`. If `md.engine` is not set and pmemd is missing, mdflow stops and
says so. `md.engine: sander` runs AmberTools' `sander` on CPU instead, but it is
slow and not recommended except for tests and small systems.

## OpenMM installation

**OpenMM** runs the same stages with `md.engine: openmm` (see
[engine selection](#engine-selection) and `skills/mdflow/engines.md`):

```bash
conda install -c conda-forge openmm       # or: pip install -e '.[openmm]'
python -m openmm.testInstallation         # on the GPU node: is the CUDA platform usable?
pip install nv-openmm-plugin              # optional: NVIDIA cuPotential (Linux, Python 3.12, OpenMM 8.4)
```

## AmberTools with MPI

MM/PBSA runs `MMPBSA.py.MPI` if it is on `PATH` together with `mpirun` and an
`mpi4py` built for that MPI, as in a cluster install. Otherwise, as with the
AmberTools of conda-forge, it runs the serial `MMPBSA.py` and says why:

```bash
source /path/to/ambertools/amber.sh   # optional: AmberTools with MMPBSA.py.MPI
source /path/to/pmemd/amber.sh        # pmemd, pmemd.cuda_SPFP, pmemd.MPI
export GMX=/path/to/gromacs/bin/gmx   # optional: another gmx
```

## picking AMBER versions

- **Use the newest AmberTools and pmemd available** in your environment.
  pmemd follows a 2-year release cadence (AmberTools 25 + pmemd 24,
  AmberTools 26 + pmemd 26, …). If `pmemd 26` (or newer) is on your cluster,
  use that — it is the cleanest path. AmberTools 24 ships a `parmed` that
  breaks under numpy 2.x; AmberTools 25 fixes this and ships `mpi4py`
  inside `<AMBERHOME>/miniconda/`.
- **Blackwell GPUs (compute capability 12.0)** need a pmemd built with `sm_120`
  kernels (CUDA ≥ 12.8; how to check is under "engine selection" below). Three options:
  1. **Use the newest available pmemd** (pmemd 26+ ships Blackwell kernels).
  2. **Rebuild pmemd from source** using your cluster's AMBER source tree (or
     <https://ambermd.org/GetAmber.php>) with
     `-DCMAKE_CUDA_ARCHITECTURES="80;86;89;90;120-real"` against CUDA ≥ 12.8
     and driver ≥ 565. Validate against a short CPU trajectory before
     trusting paper-grade numbers; pmemd is non-free under the AMBER
     consortium license, so do not redistribute the rebuilt binary.
  3. **Run on a CC 8.x / 9.x GPU** (Ampere / Ada Lovelace / Hopper) with the
     stock pmemd build, or set `MDFLOW_FORCE_CPU=1` for short test runs.

## engine selection

`equilibrate`, `rest_pr`, `pre_pr`, and `production` share `equilibrate._engine()`:

| condition | invocation |
|---|---|
| `md.engine: sander` | `mpirun -np $MDFLOW_MPI_NP sander.MPI` if `MDFLOW_MPI_NP` is set and `sander.MPI` and `mpirun` are on PATH, else `sander` |
| `MDFLOW_FORCE_CPU` set, `MDFLOW_MPI_NP` set, `pmemd.MPI` and `mpirun` on PATH | `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` |
| `MDFLOW_FORCE_CPU` set, otherwise | `pmemd` (serial — usually not what you want) |
| otherwise | `pmemd.cuda_SPFP`, else `pmemd.cuda` |

`md.engine: openmm` runs every stage, minimization included, with
`python -m mdflow.openmm_engine`, which takes pmemd's command line, reads the same
`.in` / `disang.rst` files and writes pmemd-shaped `.out`, NetCDF trajectories and
`rst7` restarts, so resume, provenance, the gate and analysis are unchanged.
`md.openmm` picks the platform (`auto`: CUDA, then OpenCL, then CPU), precision,
GPU and the nonbonded implementation (`openmm` or NVIDIA `cupotential`). What maps
to what, the differences from pmemd, and cuPotential's requirements are in
[`skills/mdflow/engines.md`](../skills/mdflow/engines.md).

A missing binary is an error (for pmemd, one that says where to get it).
`minimize` runs `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` on CPU (`sander.MPI`, or
`sander` without MPI, with `md.engine: sander`). A site profile with `ngpus: 0`
exports `MDFLOW_FORCE_CPU=1` in the submit script.

A CUDA build only runs on the architectures its kernels were compiled for. A
build made with CUDA 12.4 has no `sm_120`, so it aborts on a Blackwell-class
(CC 12.0) card with `no kernel image is available`; a CUDA 12.8 build carries
`sm_120` but needs a newer glibc and its own CUDA 12.8 math libraries on
`LD_LIBRARY_PATH`. Check `strings $(command -v pmemd.cuda_SPFP) | grep -o sm_[0-9]*`
against the target node's `nvidia-smi --query-gpu=compute_cap`, and verify with
`ldd` that nothing is unresolved before queueing a long run.
