"""MCP stdio server exposing mdflow stages as tools.

Register with Claude Code:
    claude mcp add mdflow -- mdflow-mcp

Tools (each takes `config_path` + optional `workdir`):
    status, prepare, minimize, equilibrate, rest_pr, pre_pr, production, mmpbsa,
    run, render_submit_script

Long-running tools run in a worker thread; child-process output goes to stderr
(stdout carries the JSON-RPC frames). For HPC submissions, prefer
`render_submit_script` (sync) followed by an external `qsub`.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict, Optional

try:
    from mcp.server import Server  # type: ignore
    from mcp.server.stdio import stdio_server  # type: ignore
    from mcp.types import Tool, TextContent  # type: ignore
except ImportError:  # pragma: no cover
    sys.stderr.write(
        "ERROR: `mcp` package not installed. "
        "Install with `pip install mdflow[mcp]`.\n"
    )
    raise

from .. import __version__
from .. import config as cfgmod
from .. import pipeline
from ..sites import merge_site_into_hpc
from ..sites.runner import render_submit_script


def _load(config_path: str) -> Dict[str, Any]:
    return cfgmod.load_config(config_path)


def _workdir(cfg: Dict[str, Any], override: Optional[str]) -> Path:
    return Path(override).resolve() if override else Path(cfg["_root"]).resolve()


def _ok(payload: Any) -> list[TextContent]:
    return [TextContent(type="text", text=json.dumps(payload, indent=2, default=str))]


class Failure(list):
    """The content of an answer that reports an error; clients read it as `isError`."""


def _err(msg: str) -> list[TextContent]:
    return Failure([TextContent(type="text", text=json.dumps({"error": msg}, indent=2))])


SCHEMA_CONFIG = {
    "type": "object",
    "properties": {
        "config_path": {"type": "string", "description": "Path to system.yaml"},
        "workdir": {"type": "string", "description": "Per-system working directory; defaults to config_path's parent"},
        "replica": {"type": "integer", "description": "Only this replica (1..replicas); default: all"},
    },
    "required": ["config_path"],
}


def tools() -> list[Tool]:
    return [
        Tool(name="status", description="Report which stages have produced expected outputs.",
             inputSchema=SCHEMA_CONFIG),
        Tool(name="prepare",
             description="Run a_top: tleap solvate + gmx genion → complex.parm7/.rst7/.pdb. "
                         "With input.parm7: check and copy the given system.",
             inputSchema=SCHEMA_CONFIG),
        Tool(name="minimize", description="Run b_min two-stage minimization.",
             inputSchema=SCHEMA_CONFIG),
        Tool(name="equilibrate",
             description="Run c_eq: NVT heat + descending-restraint NPT chain.",
             inputSchema=SCHEMA_CONFIG),
        Tool(name="rest_pr",
             description="Run d_rest_pr: NPT at full restraint strength, no positional restraints.",
             inputSchema=SCHEMA_CONFIG),
        Tool(name="pre_pr",
             description="Run e_pre_pr: release ladder scaling the restraint force constants.",
             inputSchema=SCHEMA_CONFIG),
        Tool(name="production",
             description="Run f_pr production MD (single or split-segment).",
             inputSchema=SCHEMA_CONFIG),
        Tool(name="mmpbsa",
             description="Run g_mmpbsa with per-residue + pairwise decomp.",
             inputSchema=SCHEMA_CONFIG),
        Tool(name="run", description="Run prepare→mmpbsa end-to-end (or a subrange via from_stage/to_stage). Mirrors the CLI `run` subcommand.",
             inputSchema={
                 **SCHEMA_CONFIG,
                 "properties": {
                     **SCHEMA_CONFIG["properties"],
                     "from_stage": {"type": "string", "enum": pipeline.STAGES},
                     "to_stage":   {"type": "string", "enum": pipeline.STAGES},
                     "force": {"type": "boolean"},
                 }}),
        Tool(name="render_submit_script",
             description="Render a submit script (local/PBS/TORQUE/SLURM/UGE) for the configured site without submitting it.",
             inputSchema={
                 **SCHEMA_CONFIG,
                 "properties": {
                     **SCHEMA_CONFIG["properties"],
                     "site": {"type": "string"},
                     "jobname": {"type": "string"},
                     "from_stage": {"type": "string", "enum": pipeline.STAGES},
                     "to_stage": {"type": "string", "enum": pipeline.STAGES},
                 }}),
    ]


async def call(name: str, args: Dict[str, Any]) -> list[TextContent]:
    import asyncio
    config_path = args.get("config_path")
    if not config_path:
        return _err("config_path is required")
    try:
        cfg = _load(config_path)
        wdir = _workdir(cfg, args.get("workdir"))
        if name == "status":
            return _ok(pipeline.status_replicas(wdir, cfg, args.get("replica")))
        if name in pipeline.STAGES:
            # blocking pmemd / MMPBSA runs — push to a thread so the
            # event loop stays responsive to other MCP frames.
            out = await asyncio.to_thread(
                pipeline.run_replicas, cfg, wdir,
                from_stage=name, to_stage=name, replica=args.get("replica"),
            )
            return _ok(out)
        if name == "run":
            out = await asyncio.to_thread(
                pipeline.run_replicas, cfg, wdir,
                from_stage=args.get("from_stage", "prepare"),
                to_stage=args.get("to_stage", "mmpbsa"),
                force=bool(args.get("force", False)),
                replica=args.get("replica"),
            )
            return _ok(out)
        if name == "render_submit_script":
            if args.get("site"):
                cfg["hpc"]["site"] = args["site"]
                cfg["hpc"]["site_file"] = None      # an explicit site also wins over hpc.site_file
            cfg = merge_site_into_hpc(cfg)
            replica = args.get("replica")
            pipeline.replica_dirs(cfg, wdir, replica)      # rejects a replica outside 1..replicas
            txt = render_submit_script(
                cfg["hpc_resolved"], wdir, Path(config_path).resolve(),
                jobname=args.get("jobname", "mdflow"),
                replica=replica,
                engine=cfg["md"].get("engine", "pmemd"),
                stages=args.get("from_stage", "all"),
                to_stage=args.get("to_stage", "mmpbsa"),
                nonbonded=cfg["md"]["openmm"]["nonbonded"],
                # as `mdflow submit`: stages before input.start do not run
                skip=tuple(pipeline.STAGES[1:pipeline.STAGES.index(cfgmod.entry_stage(cfg))]),
                build=not cfg["input"].get("parm7"),
                gate=cfg["md"]["gate"].get("enabled", True),
            )
            return [TextContent(type="text", text=txt)]
        return _err(f"unknown tool '{name}'")
    except Exception as e:  # noqa: BLE001
        return _err(f"{type(e).__name__}: {e}")


def build_server() -> Server:
    """The server for the installed SDK: 1.x registers the handlers with
    decorators, 2.x takes them as arguments."""
    if hasattr(Server, "list_tools"):
        server = Server("mdflow", version=__version__)

        @server.list_tools()
        async def _list() -> list[Tool]:
            return tools()

        @server.call_tool()
        async def _call(name: str, args: Dict[str, Any]) -> list[TextContent]:
            out = await call(name, args)
            if isinstance(out, Failure):
                raise RuntimeError(out[0].text)      # the SDK answers with isError and this text
            return out

        return server

    from mcp.types import CallToolResult, ListToolsResult

    async def _on_list(ctx, params) -> ListToolsResult:
        return ListToolsResult(tools=tools())

    async def _on_call(ctx, params) -> CallToolResult:
        out = await call(params.name, dict(params.arguments or {}))
        return CallToolResult(content=list(out), isError=isinstance(out, Failure))

    return Server("mdflow", version=__version__, on_list_tools=_on_list, on_call_tool=_on_call)


def main() -> int:
    """Entry point for `mdflow-mcp` console script."""
    import asyncio

    async def _serve() -> int:
        server = build_server()
        async with stdio_server() as (read, write):
            await server.run(read, write, server.create_initialization_options())
        return 0

    return asyncio.run(_serve())


if __name__ == "__main__":
    raise SystemExit(main())
