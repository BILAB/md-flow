# Agent skills and MCP

English | [日本語](agents.ja.md)

## MCP

Install the optional `mcp` extra (`pip install -e '.[mcp]'`),
then register the stdio server with Claude Code:

```bash
claude mcp add mdflow -- mdflow-mcp
```

Claude Code can then call `prepare`, `run`, `render_submit_script`, `status`,
and per-stage tools. See [`skills/mdflow/mcp_usage.md`](../skills/mdflow/mcp_usage.md)
for the full tool list and input schemas.

## skills

`skills/` holds `mdflow` and the supporting `mdflow-parameters` bundle. The
same Markdown resources work with Claude Code, Codex, and Antigravity. Keep both
bundles together so that parameter references resolve.

For Claude Code, copy the bundles or load this repository as a local plugin:

```bash
cp -r skills/* ~/.claude/skills/
claude --plugin-dir /absolute/path/to/mdflow
```

For Codex, copy both bundles into `~/.agents/skills/` or import the repository's
`.codex-plugin/plugin.json` through a supported plugin import.

For Antigravity, build a plugin directory with the manifest, skills and
license. Run the strict check on that directory from the repository root.

```bash
plugin_dir=$(mktemp -d)
cp -R .antigravity-plugin skills LICENSE "$plugin_dir/"
agy plugin validate --strict "$plugin_dir"
```

`skills/mdflow/` ships:

| file | scope |
| --- | --- |
| `SKILL.md` | scope, scientific choices, execution, and result interpretation |
| `prepare_system.md` | a_top: tleap and salt, input requirements, systems built elsewhere |
| `forcefield_setup.md` | GAFF2 + ABCG2 default / optional RESP and AM1-BCC / HF–ESP backend requirements / community prep DBs |
| `run_md.md` | b_min through f_pr; rest_pr / pre_pr; replicas; resuming; GPU preflight; verification |
| `engines.md` | pmemd, sander, OpenMM and cuPotential: what each runs, input mapping, differences, requirements |
| `distance_restraints.md` | NMR `disang.rst` generator, angle restraints |
| `restraint_recipes.md` | what to restrain for each reaction type; NAC criteria are not restraint targets |
| `run_mmpbsa.md` | GB or PB / decomp / strip masks |
| `pitfalls.md` | symptom → cause → fix for builds, restraints, audits, cpptraj analysis |
| `mcp_usage.md` | MCP server install + tool list |
| `analysis.md` | RMSD/RMSF/PCA/NAC, optional measurements, RMSD clustering, NAC statistics, joint distributions, error estimates, native-frame sampling, provenance, and reports |
| `methods_and_defaults.md` | primary references for the models, default values and their rationale |
| `assets/report-template.md` | editable writing template for methods, results, interpretation, and limits |
| `assets/report-template.html` | standalone report template with the same layout, typography, tables, and light/dark colors as the generated report |

## non-standard parameters

`skills/mdflow-parameters/` is the procedure for a ligand, cofactor, or modified
residue that tleap does not know:

| file | scope |
| --- | --- |
| `SKILL.md` | complete provenance and a compatible assembled model, the procedure, the tools it assumes |
| `references/single_provenance.md` | GAFF2 coverage check, published sets, detecting a fabricated set |
| `references/seed.md` | protonation state, conformers, stereochemistry |
| `references/geometry.md` | UMA + xTB ALPB geometry, the electronic-temperature failure |
| `references/charges.md` | HF/6-31G(d) Merz-Kollman ESP, two-stage multi-conformer RESP |
| `references/bonded_terms.md` | Hessian-projection bonded terms, filling gaps |
| `references/validation.md` | deployed-file check, comparing candidate sets, what to record |
| `references/pitfalls.md` | symptom → cause → fix |
