# mdflow pitfalls beyond the stage guides (symptom → cause → fix)

Read before building a topology outside `mdflow prepare`, changing restraints or
temperature, auditing or resuming a stage, or analysing with cpptraj.

## Build

- **Building outside the driver** → the driver's steps were left out (for example
  fixing restraint water indices before minimisation) → look for the conda env and
  the driver's stage list first, then check charge, ion counts, box and atom count
  on **one** unit before widening. An exit code says none of that.
- **NPT shrinks by 14 % and stops with `Periodic box dimensions have changed too
  much`** → a hand-written tleap build starts at about 0.8 g/cm³, because
  `solvateBox` leaves empty space between the periodic images → `prepare` shrinks
  the box to the atoms and removes the water that then overlaps at the faces
  (about 0.91 g/cm³), and the first NPT stage is only 10 ps long. With
  `cut: 10`, pmemd divides each box edge into cells of at least 11 Å when a run
  starts, and stops when a cell becomes too narrow. In 76 runs with AMBER 24, the
  10 that stopped had cells of 10.53–10.69 Å in the last saved frame, after the
  box had shrunk by 4.3–8.5 %; the 66 that finished kept at least 10.54 Å. How
  much a box may shrink therefore depends on its edges.
  Running the same command again usually stops at the same place. For a build made elsewhere that
  starts below about 0.9 g/cm³, split the first NPT stage further with
  `md.equilibrate.npt_steps`: each new run divides the box again.
- **pmemd.MPI does not start** → the `mpirun` first on PATH (a conda Hydra build)
  is not the MPI that pmemd.MPI was linked against → put the matching MPI first on
  PATH and check `which mpirun`.
- **Custom residue geometry changes with zero errors**, **LEaP cannot type the
  N-terminal hydrogens** → see "input requirements" in `prepare_system.md`.

## Restraints and temperature

- **NSTEP advances but `TEMP` = 0 and `EKtot` ≈ 0 on pmemd.cuda (no NaN)** → a frozen
  GPU, or a pathological restraint set → heat without restraints to tell them apart;
  use broad flat-bottom windows for distance restraints (`r1: 0`, `r2: 0.5`, `r3` ≈
  4.2, or ≈ 3.3 for a reaction coordinate, `r4: 8`, `k: 10`) and narrow ones only for
  metal coordination.
- **A hand-written stage script runs at the wrong temperature** → it hard-codes
  `temp0` instead of reading `system.yaml` → read temperature and lengths from the
  config; after a temperature change, check the instantaneous `TEMP` of the first
  production segment.

## Checks and audits

- **Strong overlaps although atoms and bonds match the source** → element, bond and
  hash checks cannot validate coordinates → match every hydrogen's real bonded
  partner against the geometrically nearest heavy atom across residue boundaries,
  and measure non-bonded heavy-atom contacts in the original, built and minimised
  structures. LEaP-completed atoms and original crystal waters included. Treat
  "minimisation resolved the clashes" and "equilibration succeeded" as two
  statements.
- **A healthy unit is judged NaN** → NetCDF (`.nc`/`.ncrst`, `ioutfm=1`) was grepped
  for `nan`/`****` and matched binary bytes → read coordinates with parmed and test
  `np.isnan` and `|x| > 1e6`.
- **Accepting or resuming a finished stage** → compare what actually ran (topology,
  restraints — r1–r4, k, atom numbers and order — engine, starting restart) with an
  immutable record of the run inputs, not with the current `system.yaml`. Comparing
  the number of trace columns only finds a change in the number of terms: 4 of 11
  units had different values with the same number. (mdflow refuses to reuse
  finished stages whose `.in` or `disang.rst` differ from what the config renders.)
- **Changed a setting but the methods text is stale** → after changing a buffer, ion
  concentration, atom or water count, engine, `nstlim`, `ntwx` or box, grep the
  methods document for the old value in the same step; the change is not finished
  until they agree.

## Analysis with cpptraj

Three checks that mdflow asks you to make from the trajectory (commands as run with AmberTools
cpptraj; Amber24 manual pp.748, 761, 745, 767, 853). Stages with NMR restraints write
`iwrap=0`, so image first.

```
# 1. image a protein + ligand + ions complex
parm a_top/complex.parm7
trajin repNN/f_pr/md.nc
autoimage anchor :1-<n_solute> fixed :1-<n_solute> mobile :WAT,Na+,Cl-
trajout imaged.nc
run

# 2. count the frames that meet a distance AND an angle criterion (use the unrestrained
#    stage for a population; the restrained stages are a sampling source)
parm a_top/complex.parm7
trajin imaged.nc
distance D <attacking atom> <electrophile atom>
angle A <attacking atom> <electrophile atom> <third atom>
run
datafilter D min <dmin> max <dmax> A min <amin> max <amax> name Pass countout counts.dat
run          # counts.dat: Pass[npassed], Pass[nfiltered]; fraction = npassed / (npassed + nfiltered)

# 3. was a restrained window held? the same atoms, the window's own bounds, and the joint distribution
distance D <atom1> <atom2>
angle A <atom1> <atom2> <atom3>
run
datafilter D min <r2> max <r3> A min <r2a> max <r3a> name InWindow countout window.dat
hist D,<lo>,<hi>,*,<bins> A,<lo>,<hi>,*,<bins> out hist.dat
run
```

Report the denominator with every fraction. mdflow gives no criterion; use the one the
project defined (`restraint_recipes.md` for the geometry).

- **Analysis about 200× slower than expected** → `autoimage` on the full solvated
  system every frame → `strip :WAT,Na+,Cl-` first, then `autoimage`, `rms`,
  `distance`. For a thinned trajectory use `autoimage`, not `unwrap`. For PyMOL write
  about 200 frames as dcd and one frame as pdb.
- **A second `strip` removes a different residue** → cpptraj renumbers residues
  after each strip → combine masks that name residues by number into one `strip`
  (for example `strip (:SOL,Na+,Cl-,NA,CL)|(:WAT,HOH&!:606)|@EPW`). OPC's `EPW` is
  not written to a PDB and PyMOL rejects the atom-count mismatch, so strip `@EPW` too.
  Check the processed output against a known distance (a restraint value from
  `disang.rst`).
- **A restarted segment starts at 69 Å** → the first line of each segment's
  `*_dist.dat` is the value before the minimum image convention → drop each
  segment's first row, or bound only the distance columns (2-atom entries) by a
  physical maximum; bounding an angle column removes every row. Print how many rows
  and which indices were dropped and re-measure suspicious frames with cpptraj.
- **Choosing representative structures** → PCA → screen by the reaction distance →
  farthest-point selection in PC space, then write that one frame from the original
  NetCDF to an rst7. An RMSD of your own must image the ligand as a whole against its
  anchor. Record the identity of each coordinating atom for a metal.
- **cpptraj `trajout` emits after the whole action list** → a snapshot wanted before
  a `strip` must use `outtraj`.
