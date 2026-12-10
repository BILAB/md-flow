---
name: md-flow
description: Prepare and run AMBER molecular dynamics for an enzyme–substrate complex, analyze RMSD, RMSF, PCA, chemistry-specific NACs, and MM/PBSA, sample actual snapshots, and generate reproducible reports. Structure prediction and docking belong to enzy-rx-pair. Not for reaction barriers, membrane construction, or enhanced-sampling free energies.
---

# Enzyme–substrate MD, analysis, and reports

Use the installed `mdflow` CLI. The skill name is `md-flow`; the package,
CLI, and optional MCP server retain the `mdflow` name. Start from an existing
enzyme–substrate complex or a validated structure from `enzy-rx-pair`.
Do not substitute an inhibitor or product for the requested substrate.

## Decisions before execution

- Identify the biological assembly, substrate chemical graph and atom names,
  cofactors, metals, essential waters, and chemical states from the structure and
  paper. Preserve original files and record preparation changes.
- Read [prepare_system.md](prepare_system.md) for protonation, alternate
  conformers, missing residues, termini, disulfides, and topology atom mapping.
  Stop on unsupported bonds or absent parameters rather than silently deleting
  the affected molecule. Metal bonding cannot be inferred from proximity alone.
  A system built with another tool is given as `input.parm7` and `input.rst7`.
- Read [forcefield_setup.md](forcefield_setup.md) for the default GAFF2/ABCG2
  setup for organic substrates and optional RESP or AM1-BCC routes. Use
  [mdflow-parameters](../mdflow-parameters/SKILL.md) when
  additional parameterization is needed. Keep charges and bonded terms traceable
  to one complete model. Before MD adoption, require RESP ESP-convergence checks
  when that charge route is used and reference-profile validation of relevant
  proper torsions for newly prepared non-standard molecules. Min/eq stability
  does not replace parameter-accuracy validation; document any explicitly agreed
  provisional exception for that case only.
- Separate equilibration, restrained exploration, and unrestrained production.
  Choose reaction atoms and NAC criteria from the same chemistry, with citations
  and exact inequalities. NAC limits are classification criteria, not restraint
  targets. Do not invent thresholds for a paper that gives none.
- Confirm duration, replica count, and analysis window. Defaults live in
  `mdflow.defaults`; short validation runs use explicit overrides rather
  than changing production defaults.
- Read [methods_and_defaults.md](methods_and_defaults.md) for primary references,
  exact defaults, and the distinction between model evidence and engineering checks.

## Execution

Read [run_md.md](run_md.md) for stages, outputs, and resuming, and
[restraint_recipes.md](restraint_recipes.md) for reaction restraints.
The MD engine is set by `md.engine`: separately installed `pmemd` (default and
reference), CPU `sander`, or `openmm`, which runs the same AMBER inputs with
OpenMM and can use NVIDIA cuPotential for the nonbonded force. Read
[engines.md](engines.md) before choosing OpenMM or cuPotential, and record the
engine and its version. AmberTools and GROMACS prepare the topology; GROMACS is
not used as the MD engine. The repository README explains installation.

```bash
mdflow init enzyme_case
mdflow run -c enzyme_case/system.yaml --to production
mdflow submit -c enzyme_case/system.yaml --to production --dry-run
mdflow gate -c enzyme_case/system.yaml
mdflow status -c enzyme_case/system.yaml
```

`submit --dry-run` writes job scripts. Inspect them before submission and keep
scheduler profiles outside the distribution. Each replica runs an independent
minimization and equilibration from the shared topology. A restart file alone
does not prove completion; use engine completion records and stage state.
Re-running with identical inputs resumes at the first unfinished segment;
`--force` overwrites the requested range, so preserve relevant results and
obtain authorization before replacing user data.

The default restrained workflow is prepare → minimize → equilibrate → `rest_pr`
(50 ns) → gradual release → unrestrained production (200 ns), with 3 replicas.
Without reaction restraints, `rest_pr` and release are skipped. SN2 restraints
include approach geometry; proton-transfer restraints use distances.
The equilibration gate does not establish NAC occupancy or convergence.

## Analysis, sampling, and reports

Read [analysis.md](analysis.md) for the analysis YAML schema, common-reference imaging and
fitting, PCA, optional measurements (hydrogen bonds, water, shape, secondary structure,
energy series), RMSD clustering, pooled NAC statistics, joint distributions,
within-replica and across-replica errors, and native-frame sampling.
Read [run_mmpbsa.md](run_mmpbsa.md) before choosing receptor/substrate/cofactor
partitions and GB versus PB.

```bash
mdflow analyze -a analysis.yaml -o analysis
mdflow sample -a analysis -o snapshots --method uniform --count 5 --seed 17
mdflow report -a analysis -o report.html --snapshots snapshots
```

- Use the protein fit to measure substrate pose RMSD; do not independently fit
  away the substrate motion being measured. Compute RMSF after fitting.
- Compare replicas in one PCA basis with identical atoms, centering, and units.
  A PCA-mode animation is not a sampled frame.
- Count NAC frames in unrestrained production with explicit numerators and
  denominators. Keep restrained-window diagnostics separate. Zero hits remain
  zero; selected NAC snapshots are not a population sample.
- Show replica results and time-block behavior. Correlated frames are not
  independent samples; a short completed run does not demonstrate convergence.
- MM/PBSA is an end-state estimate, not a reaction barrier. Document entropy
  treatment and inapplicable partitions. Report any requested analyses that fail as
  failed.
- Each sampled structure needs source trajectory/frame/time/stage/replica,
  atom mapping, method, seed, reason, and hashes. Select essential waters
  explicitly.

Use [assets/report-template.html](assets/report-template.html) for the standalone
report layout and [assets/report-template.md](assets/report-template.md) for the writing
structure. Generate numbers and plots from actual data, separate observation
from interpretation, include failures/exclusions and limits, and inspect the
self-contained HTML and editable Markdown before delivery.
In Methods, cite the primary sources for the models actually used and justify
each override with its value, units, and source or practical reason; use
[methods_and_defaults.md](methods_and_defaults.md) as the reference.

## References

- [pitfalls.md](pitfalls.md): imaging, restraint diagnostics, and execution errors.
- [distance_restraints.md](distance_restraints.md): distance/angle atom addressing.
- [mcp_usage.md](mcp_usage.md): optional MCP; CLI is sufficient.
- Repository `benchmark.md`: tested versions, cases, interventions, and limits.

Report completed stages, replicas, native frame counts, result/snapshot paths,
scientific limits, and any failed or excluded requests.
