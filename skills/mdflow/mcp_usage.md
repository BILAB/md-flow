# mdflow MCP server

Use `mdflow-mcp` (an executable installed with the `mcp` extra) to drive the
pipeline from Claude Code.

## install + register

```bash
conda activate mdflow
pip install -e '.[mcp]'        # from the repository root; adds the `mcp` runtime
claude mcp add mdflow -- mdflow-mcp
```

Claude can now call the tools below over stdio.

## tools

| name | input | what it does |
| --- | --- | --- |
| `status` | `{config_path}` | report which stages have outputs |
| `prepare` | `{config_path[, workdir]}` | run a_top |
| `minimize` | same | run b_min |
| `equilibrate` | same | run c_eq |
| `rest_pr` | same | run d_rest_pr (skipped without restraints) |
| `pre_pr` | same | run e_pre_pr (skipped without restraints) |
| `production` | same | run f_pr |
| `mmpbsa` | same | run g_mmpbsa |
| `run` | `{config_path[, from_stage, to_stage, force]}` | full pipeline (mirrors CLI `run`) |
| `render_submit_script` | `{config_path[, site, jobname, replica]}` | emit a submit script (no qsub) |

The server's stdout carries only the MCP messages: the output of pmemd, tleap
and MMPBSA.py goes to stderr or to files in the stage directory, and a tool
returns its result when the stage ends. For multi-hour jobs, prefer
`render_submit_script` + an out-of-band `qsub`, not the in-process tool.

## non-goals

- The MCP server does NOT submit to the scheduler itself. Render the script
  and let the user (or the CLI's `mdflow submit`) call `qsub`.
- Trajectory analysis (RMSD plots, contact maps, etc.) is not exposed. Use
  cpptraj / MDAnalysis directly.
