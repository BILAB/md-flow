# MD engines: AMBER, OpenMM, cuPotential

Every stage renders one AMBER input (`<segment>.in`, plus `disang.rst` or
`distN.rst`) and runs it with the engine chosen by `md.engine`. The stage order,
defaults, restraint definitions, resume and provenance checks, NetCDF trajectories,
the equilibration gate, analysis and reports are the same for every engine. Only
the program that runs a segment changes.

| `md.engine` | runs a segment with | typical use |
| --- | --- | --- |
| `pmemd` (default) | `pmemd.cuda_SPFP` / `pmemd.cuda`; `pmemd.MPI` for minimisation and with `MDFLOW_FORCE_CPU` | production runs; the reference implementation |
| `sander` | AmberTools `sander` / `sander.MPI` | CPU tests, small systems |
| `openmm` | `python -m mdflow.openmm_engine` (OpenMM ≥ 8.1) | GPUs without a pmemd licence or build; CPU/OpenCL; cuPotential |

## OpenMM

```yaml
md:
  engine: openmm
  openmm:
    platform: auto          # auto (CUDA > OpenCL > CPU) | CUDA | OpenCL | CPU | Reference
    precision: mixed        # single | mixed | double (CUDA / OpenCL)
    nonbonded: openmm       # openmm | cupotential
    ewald_error_tolerance: 0.0005
    device_index: null      # GPU DeviceIndex
```

Install OpenMM into the mdflow environment (`conda install -c conda-forge openmm`,
or `pip install -e '.[openmm]'`). Check the CUDA platform on the GPU node before
queueing a long run:

```bash
python -m openmm.testInstallation
```

A conda-forge OpenMM built for a newer CUDA than the node's driver supports fails
when the CUDA platform is created (for example `CUDA_ERROR_UNSUPPORTED_PTX_VERSION`);
pin `cuda-version` to what `nvidia-smi` reports, or use `platform: OpenCL`.

`mdflow.openmm_engine` takes pmemd's command line (`-O -i -o -p -c -ref -r -x -inf`),
reads the `.in` and maps it as follows. A key or `&wt` type outside this table is an
error, not silently ignored.

| AMBER input | OpenMM |
| --- | --- |
| `imin=1`, `maxcyc`, `drms` | `LocalEnergyMinimizer` (L-BFGS), at most `maxcyc` iterations |
| `ibelly=1`, `bellymask` | atoms outside the mask get mass 0 and stay fixed during minimisation |
| `ntt=3`, `gamma_ln`, `temp0`, `ig` | `LangevinMiddleIntegrator`; `ig=-1` draws a seed and prints it as pmemd does |
| `tempi` with `irest=0` | Maxwell–Boltzmann velocities at `tempi` |
| `&wt type='TEMP0'` | linear temperature ramp between `istep1` and `istep2` (updated every ≤100 steps) |
| `ntb=2`, `ntp=1`, `pres0`, `mcbarint` | `MonteCarloBarostat`, isotropic (`barostat=1` also maps to MC) |
| `ntc=2` / `ntc=1` | bonds to H constrained and rigid water / no constraints; `tol` → constraint tolerance |
| `cut` | PME real-space cutoff; long-range dispersion correction on |
| `ntr=1`, `restraintmask`, `restraint_wt`, `-ref` | `CustomExternalForce` `k·|x−x0|²` (AMBER form, no ½), minimum-image |
| `nmropt=1`, `DISANG` `&rst` | `CustomBondForce` (2 atoms) / `CustomAngleForce` (3 atoms) with AMBER's flat-bottom, linear-tail shape |
| `ntpr`, `ntwx`, `ntwr`, `iwrap`, `DUMPAVE` | pmemd-style `.out`, NetCDF trajectory, restart with time and velocities, restraint trace |
| `ntxo` | restart format as in pmemd: NetCDF (`ntxo=2`, the default) or ASCII (`ntxo=1`, set by the minimisation templates) |

Differences to know:

- **PME accuracy is set differently.** pmemd's `dsum_tol` is the direct-sum
  tolerance; OpenMM's `ewald_error_tolerance` is a relative force error and also
  picks the mesh. `&ewald dsum_tol` is read and not used. The default 5e-4 is
  OpenMM's own default and the only value cuPotential accepts.
- **Barostat.** OpenMM's Monte Carlo barostat scales molecule centres; positional
  restraint references are not scaled with the box.
- **`PRESS` is printed as 0.0** in the `.out`; density and volume are real.
- **Restraint traces** are minimum-image distances (orthorhombic boxes) and
  angles in degrees; the first column is the step number.
- **The minimiser** is L-BFGS rather than pmemd's steepest descent then
  conjugate gradient (`ntmin=1`, `ncyc`), so `min_summary.json` reports the same
  fields from a different algorithm.
- **ASCII restarts** (`ntxo=1`) cannot hold a coordinate below −1000 Å or from
  10000 Å up. The engine stops with an error instead of writing such a file;
  MD segments write NetCDF restarts, which have no such limit.
- **Changing only `md.openmm`** does not change the `.in` files, so finished
  segments are reused. The settings each segment ran with are in its
  `run_record.jsonl` (`argv`) and at the top of its `.out`.

## cuPotential

[cuPotential](https://docs.nvidia.com/cuda/cupotential) is an NVIDIA CUDA-X
library whose OpenMM plugin (`nv-openmm-plugin`, Python module
`nv_openmm_plugin`) replaces OpenMM's nonbonded force with its own GPU
implementation. With `md.openmm.nonbonded: cupotential` mdflow converts the
`NonbondedForce` built from the topology (`nv.NonbondedForce(source)`, automatic
PME mesh) and leaves bonded forces, constraints, restraint forces, the
integrator and the barostat as in plain OpenMM.

Requirements stated by NVIDIA for 0.3.x (check the current documentation):

- Linux x86-64, Python 3.12, OpenMM 8.4 with its CUDA platform; `pip install nv-openmm-plugin`.
- GPU SM 75–120. **Driver R615 or newer for GeForce cards** (e.g. RTX 3090);
  data-centre and professional cards may use older drivers through CUDA forward
  compatibility. On yayoi both an RTX A4000 and a GeForce RTX 3090 worked with
  driver 595.84 and plugin 0.3.5; check your own card before relying on it.
- PME (or LJPME) with `ewald_error_tolerance` 5e-4 (mdflow refuses other values),
  `precision` single or mixed, and every box edge at least three cutoffs long,
  also after NPT contraction.
- Early access: the API may change between releases. Read the licence in
  NVIDIA's repository before redistributing anything built with it.

Minimisation (`imin=1`) always uses OpenMM's own nonbonded force: on strongly
clashing starting structures cuPotential's energy and forces disagree and L-BFGS
stops early. cuPotential is used for every MD segment.

Checked so far (`docs/validation.md`, 2026-11-28): RTX A4000 and GeForce RTX
3090, driver 595.84, nv-openmm-plugin 0.3.5, on 1UBQ in OPC water: forces within
1.2e-3 (relative RMS) of OpenMM's PME, the full stage chain with averages matching
plain OpenMM, 1.46× (A4000) and 1.52× (3090) plain OpenMM's speed in a bare MD
loop. Not yet established: ligand complexes, long runs. Compare against plain OpenMM on your own
system and hardware before relying on it.

## Choosing and checking an engine

- Keep one engine for all replicas of a study, and report it with its version
  (the `.out` header and `run_record.jsonl` record both).
- Before trusting a new engine or platform on a system, compare a short run
  against pmemd or sander: single-point energies and restraint energies at the
  same coordinates (`tests/integration/test_openmm_parity.py` does this for a
  small peptide), then density, temperature, RMSD and restraint distances over a
  short equilibrated NPT run.
- The submit script's preflight checks that `openmm` (and `nv_openmm_plugin`
  with cuPotential) can be imported before the job starts.
