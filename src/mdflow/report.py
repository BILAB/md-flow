"""Portable HTML and editable Markdown reports from actual analysis artifacts."""
from __future__ import annotations

import base64
from importlib.resources import files
import json
from pathlib import Path
import shutil

from jinja2 import Environment, StrictUndefined
from .analysis import AnalysisError, _json, file_hash, load_completed


def _data_uri(path: Path, mime: str) -> str:
    return f"data:{mime};base64," + base64.b64encode(path.read_bytes()).decode("ascii")


def _markdown(value) -> str:
    return str(value).replace("|", "\\|").replace("\n", " ").replace("<", "&lt;").replace(">", "&gt;")


def _plots(result: dict, frames: list[dict], directory: Path) -> list[dict]:
    try:
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
    except ImportError as exc:
        raise AnalysisError("Report figures require matplotlib>=3.6; install the report extra") from exc
    replicas = [rep for rep in result["replicas"] if rep["status"] == "included"]
    palette = ["#256b8b", "#b15c26", "#557e3a", "#8a527c", "#645e56"]
    plots = []

    def figure(name, xlabel, ylabel):
        fig = Figure(figsize=(8, 4.2), constrained_layout=True)
        FigureCanvasAgg(fig)
        ax = fig.subplots()
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.tick_params(direction="in", top=True, right=True)
        ax.grid(alpha=0.15)
        return fig, ax

    def save(fig, ax, name, title, caption, legend=True):
        if legend:
            ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False)
        path = directory / f"{name}.png"
        fig.savefig(path, dpi=150)
        plots.append({"name": name, "title": title, "caption": caption,
                      "relative": path.name, "data": _data_uri(path, "image/png")})

    fig, ax = figure("rmsd", "Time (ns)", "RMSD (Å)")
    for i, rep in enumerate(replicas):
        data = [f for f in frames if f["replica"] == rep["id"]]
        time = [f["time_ps"] / 1000 for f in data]
        color = palette[i % len(palette)]
        for key, style, label in (("protein", "-", "protein"), ("substrate", "--", "substrate")):
            ax.plot(time, [f[f"{key}_rmsd_A"] for f in data], style, color=color,
                    linewidth=1, label=f"{rep['id']} {label}")
    save(fig, ax, "rmsd", "RMSD under the common protein fit",
         "Protein and substrate measurements use the same fitted frame; the substrate is not fitted separately.")
    fig, ax = figure("rmsf", "Original topology atom index", "RMSF (Å)")
    for i, rep in enumerate(replicas):
        ax.plot([v["atom"] for v in rep["rmsf"]], [v["rmsf_A"] for v in rep["rmsf"]],
                label=rep["id"], color=palette[i % len(palette)], linewidth=1)
    save(fig, ax, "rmsf", "Atomic fluctuations after fitting",
         "Fluctuations are measured around each replica's fitted mean coordinates.")
    fig, ax = figure("pca", "PC1 (Å)", "PC2 (Å)" if result["pca"]["components"] > 1 else "Replica")
    for i, rep in enumerate(replicas):
        data = [f for f in frames if f["replica"] == rep["id"]]
        ax.scatter([f["pc"][0] for f in data],
                   [f["pc"][1] for f in data] if result["pca"]["components"] > 1 else [i] * len(data),
                   s=7, alpha=0.55, color=palette[i % len(palette)], label=rep["id"])
    save(fig, ax, "pca", "Principal components in a common basis",
         "All included frames share one pooled mean and atom-matched, unweighted PCA basis.")
    if result["nac_definition"] is not None:
        fig, ax = figure("nac", "Replica", "Fraction of analyzed frames")
        for i, rep in enumerate(replicas):
            nac = rep["nac"]
            ax.bar(i, nac["fraction"], color=palette[i % len(palette)])
            ax.annotate(f"{nac['count']}/{nac['denominator']}", (i, nac["fraction"]),
                        xytext=(0, 5), textcoords="offset points", ha="center", fontsize=9)
        ax.set_xticks(range(len(replicas)), [r["id"] for r in replicas])
        ax.set_ylim(0, 1.12)
        save(fig, ax, "nac", "NAC counts by replica" if result["nac_definition"]["occurrence"]
             else "Configured geometry fractions by replica",
             "Exact configured geometry boundaries; overlapping channel hits count once per frame. "
             "No confidence interval or independent-frame assumption.", False)
    for index, observable in enumerate(result["observables"]):
        unit = "Å" if observable["kind"] == "distance" else "degrees"
        fig, ax = figure(f"observable_{index}", "Time (ns)", f"{observable['id']} ({unit})")
        for i, rep in enumerate(replicas):
            data = [f for f in frames if f["replica"] == rep["id"]]
            ax.plot([f["time_ps"] / 1000 for f in data],
                    [f["observables"][observable["id"]] for f in data],
                    color=palette[i % len(palette)], label=rep["id"], linewidth=1)
        save(fig, ax, f"observable_{index}", f"Geometry: {observable['id']}",
             f"{observable['kind'].capitalize()} from the explicit topology atom masks.")
    return plots


def write_report(analysis_dir: Path, output_path: Path, *, sampling_dir: Path | None = None) -> dict:
    """Write a self-contained HTML, matching Markdown and portable relative assets.

    Output suffix may be .html or .md; both are always generated. Interpretation
    remains explicitly unwritten; the writing template supplies instructions.
    """
    analysis_dir = Path(analysis_dir).resolve()
    output_path = Path(output_path).resolve()
    if output_path.suffix not in {".html", ".md"}:
        raise AnalysisError("Report output path must end in .html or .md")
    html_path, md_path = output_path.with_suffix(".html"), output_path.with_suffix(".md")
    assets = output_path.parent / f"{output_path.stem}_assets"
    if html_path.exists() or md_path.exists() or assets.exists():
        raise FileExistsError("Report outputs already exist; choose a new output name")
    result, frames = load_completed(analysis_dir)
    assets.mkdir(parents=True, exist_ok=False)
    _json(assets / "status.json", {"status": "running"})
    try:
        plots = _plots(result, frames, assets)
        links = []
        for name in ("result.json", "config.json", "frames.csv", "frames.json", "pca.json"):
            source = analysis_dir / name
            shutil.copyfile(source, assets / name)
            mime = "text/csv" if name.endswith("csv") else "application/json"
            links.append({"name": name, "relative": name, "data": _data_uri(source, mime)})
        snapshots = []
        if sampling_dir is not None:
            sampling_dir = Path(sampling_dir).resolve()
            manifest = json.loads((sampling_dir / "manifest.json").read_text())
            sampling_status = json.loads((sampling_dir / "status.json").read_text())
            if sampling_status.get("status") != "complete" or manifest.get("analysis_sha256") != file_hash(analysis_dir / "result.json"):
                raise AnalysisError("Snapshot set is incomplete or belongs to a different analysis")
            for name in ("atom_mapping.json", "selected.parm7"):
                shutil.copyfile(sampling_dir / name, assets / name)
                links.append({"name": name, "relative": name,
                              "data": _data_uri(sampling_dir / name, "application/octet-stream")})
            for i, snapshot in enumerate(manifest["snapshots"], 1):
                native_path = (sampling_dir / snapshot["coordinates"]).resolve()
                pdb_path = (sampling_dir / snapshot["pdb"]).resolve()
                if not native_path.is_relative_to(sampling_dir) or not pdb_path.is_relative_to(sampling_dir):
                    raise AnalysisError("Snapshot asset path escapes its sampling directory")
                if file_hash(native_path) != snapshot["coordinate_sha256"]:
                    raise AnalysisError("Snapshot coordinates changed after sampling")
                if file_hash(pdb_path) != snapshot["pdb_sha256"]:
                    raise AnalysisError("Snapshot PDB changed after sampling")
                prefix = f"snapshot_{i:03d}"
                shutil.copyfile(pdb_path, assets / f"{prefix}.pdb")
                shutil.copyfile(native_path, assets / f"{prefix}.rst7")
                # Export paths are relative to the copied manifest, not to the
                # sampling directory. All provenance fields and bytes stay intact.
                snapshot["pdb"] = f"{prefix}.pdb"
                snapshot["coordinates"] = f"{prefix}.rst7"
                snapshots.append({**snapshot, "relative": f"{prefix}.pdb",
                                  "restart": f"{prefix}.rst7", "data": _data_uri(pdb_path, "chemical/x-pdb"),
                                  "restart_data": _data_uri(native_path, "application/octet-stream")})
            _json(assets / "manifest.json", manifest)
            links.append({"name": "manifest.json", "relative": "manifest.json",
                          "data": _data_uri(assets / "manifest.json", "application/json")})
        template_dir = files("mdflow").joinpath("templates")
        writing = template_dir.joinpath("analysis_writing.md").read_text(encoding="utf-8")
        (assets / "writing_template.md").write_text(writing, encoding="utf-8")
        links.append({"name": "writing_template.md", "relative": "writing_template.md",
                      "data": _data_uri(assets / "writing_template.md", "text/markdown")})
        html_writing = template_dir.joinpath("analysis_writing.html").read_text(encoding="utf-8")
        (assets / "writing_template.html").write_text(html_writing, encoding="utf-8")
        links.append({"name": "writing_template.html", "relative": "writing_template.html",
                      "data": _data_uri(assets / "writing_template.html", "text/html")})
        context = {"result": result, "plots": plots, "snapshots": snapshots, "links": links,
                   "assets_name": assets.name, "writing": writing,
                   "report_css": template_dir.joinpath("report.css").read_text(encoding="utf-8"),
                   "master_css": template_dir.joinpath("master.css").read_text(encoding="utf-8"),
                   "replicas": result["replicas"], "included": [r for r in result["replicas"]
                                                               if r["status"] == "included"]}
        for destination, template_name, escape in ((html_path, "analysis_report.html.j2", True),
                                                    (md_path, "analysis_report.md.j2", False)):
            environment = Environment(autoescape=escape, undefined=StrictUndefined)
            environment.filters["md"] = _markdown
            template = environment.from_string(template_dir.joinpath(template_name).read_text(encoding="utf-8"))
            with destination.open("x", encoding="utf-8") as stream:
                stream.write(template.render(**context) + "\n")
        _json(assets / "status.json", {"status": "complete"})
        return {"html": str(html_path), "markdown": str(md_path), "assets": str(assets),
                "plots": len(plots), "snapshots": len(snapshots)}
    except Exception as exc:
        _json(assets / "status.json", {"status": "failed", "error": str(exc)})
        raise
