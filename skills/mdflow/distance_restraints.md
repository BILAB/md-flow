# Distance and angle restraints (NMR-style `disang.rst`)

## use case

Prevent active-site residues from drifting in the equilibration / early
production stages, or force a specific hydrogen-bond / salt-bridge to remain
intact. Useful for enzyme MD where catalytic geometry must be preserved.

## config

```yaml
restraints:
  distance:
    - atoms: ["A:59@NH1", "A:229@OE2"]   # arg59 NH1 — glu229 OE2
      r1: 0.0
      r2: 0.5
      r3: 3.2
      r4: 8.0
      k: 2.0                               # rk2 = rk3 (kcal/mol/Å²)
      comment: "salt bridge ARG59 - GLU229"
    - atoms: ["A:120@NZ", "A:63@OD2"]
      r2: 0.5
      r3: 3.2
      r4: 8.0
      k: 2.0
```

The selector grammar is `[chain:]INDEX@ATOM`. `INDEX` is the sequential residue
index of the topology (1..N in input order, solvent and ions after), not the residue
number of the input. The optional chain prefix must be the chain that residue had in
the input, or the restraint is rejected. For mmCIF input, look the index up in
`a_top/residue_map.json`.

When `restraints.distance` is non-empty, the restraints act in minimize,
equilibrate, rest_pr and pre_pr (and in production if
`md.production.restraints: true`): the inputs flip `nmropt=0 → nmropt=1` and name
the restraint file. The MD stages also write a trace per segment,
`DUMPAVE=<segment>_dist.dat`, with a `&wt type='DUMPFREQ'` line — **AMBER writes
the `DUMPAVE` file only when that weight change is present**, so without it the
run completes normally and no trace of the restrained coordinate exists. The
interval is `md.<stage>.dumpfreq`, defaulting to the stage's `ntwx` so the trace
lines up with the trajectory frames. Minimisation writes no trace.

## angles: give three atoms, not a 1-3 distance

The same list takes a **three-atom entry**, which becomes an angle restraint about
the middle atom. `r1`..`r4` are then in DEGREES, and `k` is in kcal/mol/rad²
because AMBER applies `U = k·(Δθ_rad)²` with **no factor of ½** (Amber manual,
"Restraints, Weight changes ..."):

```yaml
restraints:
  distance:
    - atoms: [":453@CAH", ":453@C66"]                # forming bond, Å
      r1: 0.0
      r2: 0.5
      r3: 3.6
      r4: 8.0
      k: 10.0
    - atoms: [":453@O44", ":453@C66", ":453@CAH"]    # angle about C66, degrees
      r1: 0.0
      r2: 85.0
      r3: 135.0
      r4: 180.0
      k: 100.0
      comment: "Burgi-Dunitz window"
```

Force-constant scale, as excursion past the flat-bottom boundary:

| k (kcal/mol/rad²) | 5° | 10° | 15° |
|---:|---:|---:|---:|
| 50 | 0.38 | 1.52 | 3.43 |
| 100 | 0.76 | 3.05 | 6.85 |

kT at 300 K is 0.60 kcal/mol, so anything near `k = 10` on an angle is thermal
noise.

**Never substitute a 1-3 distance for an angle whose legs are being sampled.**
The law of cosines,

    d(1-3)² = a² + r² − 2·a·r·cos θ

requires fixing `r` to convert an angle window into a distance window. If `r` is a
forming bond, the window you actually impose drifts with it: 85–135° converted at
r = 3.6 Å (a = 1.239 Å) is 3.704–4.561 Å, and that same band means **94–156° at
r = 3.40 Å** and **78–123° at r = 3.76 Å**. Worse, the system has a cheap way out —
holding θ at 75° and letting `r` grow to 3.83 Å satisfies the 1-3 floor just as
well, at ~0.5 kcal/mol from a soft flat-bottom distance restraint. Tightening the
surrogate therefore buys a worse distance rather than a better angle. This was
observed in production: one unit's attack distance went 3.99 → 4.25 Å while its
1-3 distance stayed inside the window and the angle fell to 79°.

Use the 1-3 form only when the other two distances are themselves rigid, and
record the `r` it was converted at.

**This workflow uses distance restraints only for proton-transfer sampling.**
Restrain D–H and H···acceptor with two flat-bottom distances and leave the
D–H···A angle free. This is a sampling convention, not a universal NAC definition
or a conclusion established by one kinase study. Justify the atom selection and
distance windows for the reaction being studied; two distances do not fix the
angle. Recabarren 2019 restrained Ser H···Asp O to 1.6 Å and Ser O···Pγ to
3.4 Å for 5 ns, both at 20 kcal mol⁻¹ Å⁻², then removed those two restraints
for 2 ns while retaining a weak backbone restraint (Methods, PDF pp. 4–5,
doi 10.1371/journal.pone.0215793). That protocol did not impose the D–H plus
H···acceptor pair above. Measure the D–H···A angle afterwards in the
unrestrained MD. SN2-like transfers (methyl, in-line phosphoryl)
are different: they keep the forming distance plus an in-line angle restraint.
See `restraint_recipes.md`.

## restraining a specific water

A water's residue index cannot be known before the topology exists: `prepare`
orders the system solute, ions, then water, so a water numbered 454 in the input
can be 606 in the topology. Write the restraint after `prepare` and resolve the
index from `a_top/complex.parm7` (for example the water that minimises the summed
distance to the other atoms named in the same restraint group).

## emitted file

```
# salt bridge ARG59 - GLU229
&rst
   iat=873,3499,
   r1=0.0, r2=0.5, r3=3.2, r4=8.0,
   rk2=2.0, rk3=2.0,
/
```

`r1..r4` define a flat-bottom potential:

```
energy
  ▲
  │\               /
  │ \             /
  │  \___________/
  └───┴───┴───┴───►  distance
     r1  r2 r3  r4
```

- below `r1`: linear, with the slope of the left parabola at `r1`
- `r1` to `r2`: parabolic, `rk2·(r − r2)²`
- `r2` to `r3`: zero (allowed range)
- `r3` to `r4`: parabolic, `rk3·(r − r3)²`
- beyond `r4`: linear, with the slope of the right parabola at `r4`

(Amber25 Reference Manual §30.1, `IALTD=0`.) So `r1=0, r2=0.5, r3=3.2, r4=8`
means "keep it at or below 3.2 Å": no penalty from 0.5 to 3.2 Å, harmonic from
3.2 to 8 Å, and a constant pull beyond 8 Å, which keeps the force bounded for a
pair that starts far apart.

## footguns

- AMBER's `iat=` is 1-based and refers to the parm7 atom numbering, NOT
  the original PDB serial number. The package resolves selectors against
  the saved parm7 via `parmed`.
- `&rst` blocks are case-sensitive in tleap residue names; if `parmed`
  reports your atom name as `HE1` but you wrote `@he1`, the selector won't
  match. Use the exact case from the parm7.
- Removing the restraints from `system.yaml` changes the rendered `.in` files
  (`nmropt`) and `disang.rst`, so a stage that already finished refuses to be
  reused; redo it with `mdflow run -c system.yaml --from STAGE --to STAGE --force`. Stages that have not started simply follow
  the config.
- A restraint being *applied* is not the same as the window being *held*. The
  restraint energy can sit at zero while the coordinate you care about is out of
  range, if what you restrained is not what you meant. Measure the actual
  geometry from the trajectory (`cpptraj`: `distance` / `angle`) rather than
  trusting the `&rst` block — and keep the trajectory
  (`md.equilibrate.keep_trajectories: true`) so that is possible at all.
