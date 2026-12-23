# Systems built elsewhere

English | [日本語](imported_systems.ja.md)

mdflow also runs a system that another tool built. Give its AMBER topology and
coordinates as `input.parm7` and `input.rst7` in place of `input.pdb`:

```yaml
input:
  parm7: built/system.parm7
  rst7: built/system.rst7     # or one file per replica: [a.rst7, b.rst7, c.rst7]
mmpbsa:
  ligand_mask: ":311"         # AMBER mask of the ligand residues; the rest of the solute is the receptor
```

The system must be solvated and neutral and use an AMBER force field. Examples
are a system from your own tleap script and one with inter-residue bonds other
than disulfides, which `prepare` does not build ([known limits](scope_and_limits.md#known-limits)).
`prepare` checks the files and copies them unchanged to `a_top/complex.parm7`
and `a_top/complex.rst7` (`a_top/complex.repNN.rst7` for a list with one file
per replica), and the later stages run as they do on a system that mdflow built. The check stops on a topology in CHARMM (chamber) or AMOEBA
format, on coordinates whose atom count differs from the topology's, on
coordinates without a periodic box, and on a net charge whose absolute value is
0.001 e or more. `forcefield` and `solvent` have no effect on a finished
topology, so setting either of them together with `input.parm7` is an error.

`input.start` names the stage that starts from the given coordinates. mdflow
runs `prepare` and then that stage; the stages between them do not run, and
`mdflow status` shows them as skipped.

| `input.start` | coordinates | stages that run after `prepare` |
|---|---|---|
| `minimize` (default) | the system as built | all |
| `equilibrate` | a minimized structure | equilibration onward. The gate measures the solute CA RMSD from these coordinates |
| `rest_pr`, `pre_pr`, `production` | the restart of an equilibrated run, with or without velocities | that stage onward, without the equilibration gate |
| `mmpbsa` | `input.trajectory` (NetCDF) in place of `input.rst7` | MM/PBSA on that trajectory |

<img src="figures/start.svg" alt="One row per value of input.start, with input.parm7 given in every row. prepare always runs: it checks the files and copies them to a_top. With start: minimize (the default) input.rst7 holds the system as built and every stage runs. With start: equilibrate it holds a minimized structure, and minimize is skipped. With start: rest_pr, pre_pr or production it is a restart of an equilibrated system, with or without velocities; the run starts at that stage, the earlier stages are skipped and the equilibration gate is not run. With start: mmpbsa, input.trajectory (NetCDF) takes the place of input.rst7 and only mmpbsa runs. The gate runs only in the first two rows.">

With `minimize` or `equilibrate`, the solute residues must come first in the
topology, because the positional-restraint mask is
`:1-{n_solute_residues} & !@H=`
([solute structure in `input.pdb`](configuration.md#solute-structure-in-inputpdb)).
`n_solute_residues` counts every residue of the topology that is neither water
nor a monovalent salt ion (`Na+`, `Cl-`, `K+` and others), and `prepare` stops if water or a salt ion
precedes a solute residue.

With `rest_pr`, `pre_pr` or `production`, a restart that holds velocities is
continued from those velocities. A file without velocities gets new ones, drawn
for each replica at the temperature of that stage. With
`input.coordinates_only: true`, mdflow treats a restart that holds velocities
the same way: it reads only the coordinates and the box, as `ntx=1` with
`irest=0` does in AMBER. A new start begins at 0 ps. A continuation retains
the time stored in its restart.

A list in `input.rst7` or `input.trajectory` has one file per replica, in the
order of the replicas, and mdflow stops unless its length equals the value of
the top-level `replicas` key (3 by default). A single `input.rst7` is used for every
replica. With `rest_pr`, `pre_pr` or `production`, a single restart that holds
velocities would start every replica from the same state. To continue two or
more replicas, provide restarts that differ in coordinates, velocities or box.
Use `input.coordinates_only: true` to draw new velocities instead. A single trajectory is one
replica: `replicas` is then 1 unless set, and mdflow stops if the same
trajectory is given for several replicas. MM/PBSA selects frames by number, so
the times in the trajectory are not used.

A parm7 carries no chain IDs. `mmpbsa.ligand_mask` therefore takes the place of
`receptor_chains` and `ligand_chains`, and restraint atoms are written without a
chain prefix (`":311@C1"`), with the residue numbers of the topology. With
`input.rst7`, `prepare` also writes `a_top/complex.pdb`, in which these numbers
can be looked up.
