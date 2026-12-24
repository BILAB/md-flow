# g_mmpbsa: free energy + decomposition

## what it runs

```bash
ante-MMPBSA.py -p ../../a_top/complex.parm7 -s ':WAT,Na+,Cl-' -c complex.parm7 --radii mbondi3   # in repNN/g_mmpbsa/: solvated parm7 in, stripped ./complex.parm7 out
ante-MMPBSA.py -p complex.parm7 -n :LIG_MIN-LIG_MAX \
    -l ligand.parm7 -r receptor.parm7 --radii mbondi3
mpirun -np N MMPBSA.py.MPI -O -i mmpbsa_per_residue.in -o RESULTS_MMPBSA_PER_RESIDUE.dat -do DECOMP_MMPBSA_PER_RESIDUE.dat ...
mpirun -np N MMPBSA.py.MPI -O -i mmpbsa_pairwise.in    -o RESULTS_MMPBSA_PAIRWISE.dat    -do DECOMP_MMPBSA_PAIRWISE.dat ...
```

`N` is `MDFLOW_MPI_NP`, capped at the frame count. If `MMPBSA.py.MPI`,
`mpirun` or a matching `mpi4py` is missing (e.g., conda-forge AmberTools),
serial `MMPBSA.py` runs instead. Each pass writes its own results and
decomposition files; `RESULTS_MMPBSA.dat` is a copy of the final pass's results.
For periodic trajectories, cpptraj first repairs bonds across box boundaries,
images the selected frames and strips `strip_mask`. MMPBSA.py reads that
temporary file, which is deleted at the end.

## verify the execution environment

Finding an executable on `PATH` does not guarantee that it starts. Before a
long campaign, test `ante-MMPBSA.py -h` and the target `MMPBSA.py -h` or
`MMPBSA.py.MPI -h` inside the intended compute allocation. For MPI runs, also
test a minimal launch such as `mpirun -np 2 /bin/true`, inspect `stderr`, point
MPI IPC to a per-job directory on node-local scratch, and resolve any PMIx
errors before starting calculations.

Keep `mdflow`'s Python environment separate from AmberTools: if a frozen
`mdflow` environment sets `PYTHONPATH`, invoke each Amber Python command with
AmberTools' own interpreter and module path (for example, through existing
wrappers) rather than exposing Amber's bundled modules to `mdflow`. When
fixing runtime issues, preserve existing MD trajectories, failed outputs, and
scientific settings.

## key knobs

```yaml
mmpbsa:
  method: gb                        # gb | pb
  receptor_chains: [A]              # null = first chain
  ligand_chains: [B]                # null = second chain
  receptor_extra: [ATP, MG]         # cofactors that belong to receptor: residue name, or CHAIN:NUMBER ("C:402")
  startframe: 1                     # first md.nc frame to use
  endframe: null                    # null = last frame of the production trajectory
  interval: 1                       # stride
  igb: 8                            # GB model (1, 2, 5, 7, 8)
  saltcon: 0.15                     # M
  radii: mbondi3                    # required for igb=8
  decomp: [2, 4]                    # 2 = per-residue, 4 = pairwise, [] = none
  # strip_mask: ":WAT,Na+,Cl-"      # unset: also the other water and salt names of the topology
  verbose: 1
  keep_files: 0
```

`receptor_chains` and `ligand_chains` use full mmCIF chain IDs and track source residue identities through
preparation and `strip_mask` to resolve final AMBER residue indices, so
interleaved cofactors need not form a contiguous block. Assign any retained
cofactors explicitly via their chain or `receptor_extra`, and inspect the
emitted masks. `receptor_extra` wins over the chain, so a cofactor in the chain
of the ligand can be moved to the receptor. To keep a bound water or salt ion,
spare it by its residue number in the topology
(`strip_mask: ":WAT,Na+,Cl-,K+&!:305"`); it joins the receptor. The log lists
the ions and water that stay in the complex. Partial-residue stripping, overlapping receptor/ligand
selections, and retained residues without an unambiguous source-chain mapping
are rejected.

A ligand in the chain of the protein cannot be named by its chain, and a system
given as `input.parm7` has no chain IDs. In both cases set `mmpbsa.ligand_mask`
to an AMBER mask of the ligand residues in the solvated topology, for example
`":311"` or `":LIG"`; every other residue that `strip_mask` keeps is the
receptor. It cannot be combined with the chain settings.
`receptor_chains`, `ligand_chains` and `receptor_extra` are errors with
`input.parm7`. A mask that selects part of a residue, a stripped residue or no
residue is rejected, and so is a system in which water or salt ions remain after
stripping, unless `strip_mask` spares them by number. Water under a name that
mdflow does not know (`T3P`, for example) is recognized by its atoms only if no
water has a known name; otherwise it stays in the complex and the log lists it.
To run MM/PBSA alone on the trajectory of another run, set
`input.start: mmpbsa` and `input.trajectory` (`prepare_system.md`).

## igb / radii pairings

| `igb` | model | recommended `radii` |
| --- | --- | --- |
| 1 | classic GB | mbondi |
| 2 | OBC1 | mbondi2 |
| 5 | OBC2 | mbondi2 |
| 7 | GBn | bondi |
| 8 | GB-Neck2 (default) | mbondi3 |

Mismatching `igb` and `radii` produces silently wrong solvation energies —
always set them as a pair.

## Poisson-Boltzmann

`method: pb` writes a `&pb` namelist instead of `&gb`, deriving `istrng` from
`saltcon` and using these defaults (override under `mmpbsa.pb`):

```yaml
mmpbsa:
  method: pb
  pb: {indi: 1.0, exdi: 80.0, radiopt: 0, inp: 2, scale: 2.0, fillratio: 4.0, linit: 1000, radii: mbondi}
```

The results file must contain the section for the requested `method`, or the
stage fails. If you switch `method` over existing results, `mdflow` stops
rather than returning the previous method's numbers; rerun with
`mdflow run -c system.yaml --from mmpbsa --to mmpbsa --force`.

`MMPBSA.py` runs decomposition on CPU via `sander`, making pairwise PB very
expensive. On the trypsin–benzamidine benchmark (224 residues, Ryzen 9 7950X3D,
one MPI rank per frame), each frame took ~90 min for PB pairwise vs. 40 s for
PB per-residue and 14 s for GB pairwise. For PB, stride the trajectory or run
only per-residue decomposition:

```yaml
mmpbsa:
  method: pb
  interval: 10          # every 10th production frame
  decomp: [2]           # per-residue only
```

With `method: gb`, the decomposition stops with `bad atom type` if the complex
keeps K⁺, Mn, Fe, Co, Ni or Cu, for which sander has no surface parameters. Use
`decomp: []` (binding energy without a decomposition; only `RESULTS_MMPBSA.dat`
is written) or `method: pb`.

## decomposition output

`DECOMP_MMPBSA_PER_RESIDUE.dat` columns:

```
Residue, Location, Internal, vdW, Elec, Polar Solv, Non-polar Solv, TOTAL
        (with Avg / Std Dev / Std Err of Mean per energy term)
```

`DECOMP_MMPBSA_PAIRWISE.dat` adds a residue-pair column. With `idecomp=4`,
expect ~N²/2 rows for an N-residue receptor; this is the heaviest stage, so
budget several gigabytes of scratch space accordingly.

## reference

- Miller III, B. R. *et al.* MMPBSA.py: An Efficient Program for End-State Free
  Energy Calculations. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER 2024 Reference Manual, MMPBSA.py chapter.
  <https://ambermd.org/Manuals.php>
