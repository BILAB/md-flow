"""Portable HTML and editable Markdown reports from actual analysis artifacts."""
from __future__ import annotations

import base64
import csv
from importlib.resources import files
import json
from pathlib import Path
import shutil

from jinja2 import Environment, StrictUndefined
import numpy as np

from .analysis import OBSERVABLE_UNITS, AnalysisError, _json, file_hash, load_completed


def _data_uri(path: Path, mime: str) -> str:
    return f"data:{mime};base64," + base64.b64encode(path.read_bytes()).decode("ascii")


def _markdown(value) -> str:
    return str(value).replace("|", "\\|").replace("\n", " ").replace("<", "&lt;").replace(">", "&gt;")


HELIX, STRAND = {"Alpha", "3-10", "Pi"}, {"Extended", "Bridge", "Para", "Anti"}


def _format(value, digits: int = 4) -> str:
    return "—" if value is None else f"{value:.{digits}g}"


def _replica_font(names: list[str]):
    from string import ascii_letters, digits
    from matplotlib import font_manager
    from matplotlib.ft2font import FT2Font

    needed = {ord(char) for text in [*names, ascii_letters, digits, " "] for char in text if char != "\n"}
    default = font_manager.findfont(font_manager.FontProperties())
    for path in dict.fromkeys([default, *(entry.fname for entry in font_manager.fontManager.ttflist)]):
        try:
            if needed.issubset(FT2Font(path).get_charmap()):
                return font_manager.FontProperties(fname=path)
        except (OSError, RuntimeError):
            continue
    return None


def _plots(result: dict, frames: list[dict], directory: Path, analysis_dir: Path):
    try:
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.colors import LinearSegmentedColormap
        from matplotlib.lines import Line2D
        from matplotlib.patheffects import Normal, Stroke
        from matplotlib.ticker import FuncFormatter, MaxNLocator
    except ImportError as exc:
        raise AnalysisError("Report figures require matplotlib>=3.6; install the report extra") from exc
    replicas = [rep for rep in result["replicas"] if rep["status"] == "included"]
    by_replica = {rep["id"]: [f for f in frames if f["replica"] == rep["id"]] for rep in replicas}
    font = _replica_font(list(by_replica))
    labels = {name: name if font is not None else f"rep{i}" for i, name in enumerate(by_replica, 1)}
    replica_labels = None if font is not None else {
        "title": "Replica labels",
        "caption": "Figure labels and their replica names.",
        "columns": ["Figure label", "Replica name"], "rows": [[label, name] for name, label in labels.items()]}
    palette = ["#256b8b", "#b15c26", "#557e3a", "#8a527c", "#645e56"]
    plots = []

    def style(ax, xlabel, ylabel):
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.tick_params(direction="in", top=True, right=True)
        ax.grid(alpha=0.15)

    def figure(name, xlabel, ylabel):
        fig = Figure(figsize=(8, 4.2), constrained_layout=True)
        FigureCanvasAgg(fig)
        ax = fig.subplots()
        style(ax, xlabel, ylabel)
        return fig, ax

    def save(fig, ax, name, title, caption, legend=True):
        if legend:
            key = ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, prop=font)
            for label in key.get_texts():
                label.set_parse_math(False)
        path = directory / f"{name}.png"
        fig.savefig(path, dpi=150)
        plots.append({"name": name, "title": title, "caption": caption,
                      "relative": path.name, "data": _data_uri(path, "image/png")})

    def series(name, ylabel, title, caption, parts, points=False):
        """One figure of framewise values against time; parts are (label, line style, value of a frame).

        ``points`` draws unjoined markers on a fixed -180 to 180 axis, for periodic angles.
        """
        fig, ax = figure(name, "Time (ns)", ylabel)
        if points:
            ax.set_ylim(-180, 180)
            ax.set_yticks(range(-180, 181, 60))
        for i, rep in enumerate(replicas):
            data = by_replica[rep["id"]]
            time = [f["time_ps"] / 1000 for f in data]
            for label, line, value in parts:
                ax.plot(time, [value(f) for f in data], "o" if points else line, markersize=2.5,
                        color=palette[i % len(palette)], linewidth=1, label=f"{labels[rep['id']]} {label}".strip())
        save(fig, ax, name, title, caption)

    series("rmsd", "RMSD (Å)", "RMSD under the common protein fit",
           "Protein and substrate measurements use the same fitted frame; the substrate is not fitted separately.",
           [("protein", "-", lambda f: f["protein_rmsd_A"]), ("substrate", "--", lambda f: f["substrate_rmsd_A"])])
    by_residue = all("rmsf_by_residue" in rep for rep in replicas)
    fig, ax = figure("rmsf", "Residue number" if by_residue else "Original topology atom index", "RMSF (Å)")
    for i, rep in enumerate(replicas):
        rows = rep["rmsf_by_residue"] if by_residue else rep["rmsf"]
        ax.plot([v["residue" if by_residue else "atom"] for v in rows], [v["rmsf_A"] for v in rows],
                label=labels[rep["id"]], color=palette[i % len(palette)], linewidth=1)
    save(fig, ax, "rmsf", "Residue fluctuations after fitting" if by_residue else "Atomic fluctuations after fitting",
         "Mass-weighted fluctuation of the selected atoms of each residue around each replica's fitted mean "
         "coordinates." if by_residue else "Fluctuations are measured around each replica's fitted mean coordinates.")
    explained = result["pca"].get("explained_fraction")

    def component(i):
        return f"PC{i + 1} (Å)" if explained is None else f"PC{i + 1} (Å; {100 * explained[i]:.1f}% of variance)"

    if result["pca"].get("status") != "not_available":
        two_axes = result["pca"]["components"] > 1
        fig, ax = figure("pca", component(0), component(1) if two_axes else "Replica")
        for i, rep in enumerate(replicas):
            data = by_replica[rep["id"]]
            ax.scatter([f["pc"][0] for f in data],
                       [f["pc"][1] for f in data] if two_axes else [i] * len(data),
                       s=7, alpha=0.55, color=palette[i % len(palette)], label=labels[rep["id"]])
        save(fig, ax, "pca", "Principal components in a common basis",
             "All included frames share one pooled mean and atom-matched, unweighted PCA basis.")
    if result["nac_definition"] is not None:
        fig, ax = figure("nac", "Replica", "Fraction of analyzed frames")
        for i, rep in enumerate(replicas):
            nac = rep["nac"]
            ax.bar(i, nac["fraction"], color=palette[i % len(palette)])
            ax.annotate(f"{nac['count']}/{nac['denominator']}", (i, nac["fraction"]),
                        xytext=(0, 5), textcoords="offset points", ha="center", fontsize=9)
        ax.set_xticks(range(len(replicas)), list(labels.values()), fontproperties=font, parse_math=False)
        ax.set_ylim(0, 1.12)
        save(fig, ax, "nac", "NAC counts by replica" if result["nac_definition"]["occurrence"]
             else "Configured geometry fractions by replica",
             "Exact configured geometry boundaries; overlapping channel hits count once per frame. "
             "No confidence interval or independent-frame assumption.", False)
    for index, (name, entry) in enumerate(result.get("distributions", {}).items()):
        with (analysis_dir / entry["file"]).open(newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        counts = np.array([float(row["frames"]) for row in rows]).reshape(entry["bins"])
        energy = np.array([float(row["free_energy_kcal_mol"] or "nan") for row in rows]).reshape(entry["bins"])
        edges = [np.linspace(*entry[f"{axis}_range"], bins + 1) for axis, bins in zip("xy", entry["bins"])]
        lines = _criteria_lines(result, entry["x"], entry["y"])
        ramp = ["#d3e2ea", "#256b8b", "#0e2f3d"]  # one hue; the darkest bins hold the most frames in both panels
        fig = Figure(figsize=(8, 3.9), constrained_layout=True)
        FigureCanvasAgg(fig)
        axes = fig.subplots(1, 2, sharey=True)
        for ax, grid, label, colors in zip(
                axes, (np.where(counts > 0, counts / entry["frames"], np.nan), energy),
                ("Fraction of analyzed frames", "−RT ln(P / P$_\\mathrm{max}$) (kcal/mol)"), (ramp, ramp[::-1])):
            style(ax, f"{entry['x']} ({entry['units'][0]})",
                  f"{entry['y']} ({entry['units'][1]})" if ax is axes[0] else "")
            ax.grid(False)
            mesh = ax.pcolormesh(edges[0], edges[1], grid.T, shading="flat", vmin=0,
                                 cmap=LinearSegmentedColormap.from_list("population", colors))
            fig.colorbar(mesh, ax=ax, shrink=0.85).set_label(label)
            for (horizontal, value), variant in lines.items():
                (ax.axhline if horizontal else ax.axvline)(
                    value, color="#1a1a1a", linewidth=1.5, linestyle="--" if variant else "-",
                    path_effects=[Stroke(linewidth=3.5, foreground="white"), Normal()])
            ax.set_xlim(*entry["x_range"])
            ax.set_ylim(*entry["y_range"])
        kinds = sorted(set(lines.values()))
        if kinds:
            fig.get_layout_engine().set(rect=(0, 0, 1, 0.93))  # room for the legend above both panels
            fig.legend([Line2D([], [], color="#1a1a1a", linewidth=1.5, linestyle="--" if variant else "-")
                        for variant in kinds],
                       ["NAC variant criterion" if variant else "NAC criterion" for variant in kinds],
                       loc="upper left", bbox_to_anchor=(0.07, 1.0), ncols=2, frameon=False)
        save(fig, axes[0], f"distribution_{index}", f"Joint distribution: {name}",
             f"Frames of all included replicas in {entry['bins'][0]} × {entry['bins'][1]} bins. Left: fraction of "
             f"the analyzed frames in each bin. Right: free energy relative to the most populated bin at "
             f"{entry['temperature_K']:g} K. Bins without frames are blank."
             + (f" {entry['frames_outside']} frames lie outside the plotted ranges."
                if entry["frames_outside"] else ""), False)
    for index, (name, entry) in enumerate(result.get("clustering", {}).items()):
        rows = [item["cluster"] for item in entry["clusters"][:10]] + ([-1] if entry["noise_frames"] else [])
        fig, ax = figure(f"clustering_{index}", "Time (ns)", "Cluster")
        for i, rep in enumerate(replicas):
            data = [f for f in by_replica[rep["id"]] if f["clusters"][name] in rows]
            shift = (i - (len(replicas) - 1) / 2) * 0.6 / len(replicas)
            ax.plot([f["time_ps"] / 1000 for f in data], [rows.index(f["clusters"][name]) + shift for f in data],
                    "o", markersize=2.5, color=palette[i % len(palette)], label=labels[rep["id"]])
        ax.set_yticks(range(len(rows)), ["noise" if number < 0 else str(number) for number in rows])
        ax.set_ylim(len(rows) - 0.5, -0.5)
        save(fig, ax, f"clustering_{index}", f"RMSD clusters over time: {name}",
             entry.get("reason", "Cluster of each clustered frame. Cluster 0 has the most frames.")
             + (f" The 10 most populated of {len(entry['clusters'])} clusters are shown."
                if len(entry["clusters"]) > 10 else "")
             + (" Analyzed frames outside the clustered selection are not drawn."
                if entry["frames_clustered"] < entry["frames_analyzed"] else ""))
    for index, observable in enumerate(result["observables"]):
        kind, name = observable["kind"], observable["id"]
        caption = f"{kind.capitalize()} from the explicit topology atom masks."
        if kind == "dihedral":
            caption = ("Dihedral angle of the four listed atoms, from −180° to 180°. "
                       "Points are not joined, because the angle is periodic.")
        elif kind == "min_distance":
            caption = "Shortest of the listed atom-pair distances in each frame."
        elif observable.get("center") is not None:
            caption = f"Distance between the centres of {observable['center']} of the two atom groups."
        series(f"observable_{index}", f"{name} ({OBSERVABLE_UNITS[kind]})", f"Geometry: {name}", caption,
               [("", "-", lambda f, name=name: f["observables"][name])], points=kind == "dihedral")
    measured = list(replicas[0].get("measures", {})) if replicas else []
    definitions = {(section, entry["id"]): entry for section, entries in result.get("measures", {}).items()
                   if isinstance(entries, list) for entry in entries}

    def measure(key):
        return lambda f: f["measures"][key]

    for index, (section, name) in enumerate(dict.fromkeys(tuple(key.split(".")[:2]) for key in measured
                                                           if not key.startswith("secondary_structure."))):
        entry, stem = definitions[(section, name)], f"{section}.{name}"
        if section == "water_sites":
            shells = [("first shell", f"{stem}.first_shell"), ("second shell", f"{stem}.second_shell")]
            most = int(max(f["measures"][key] for _, key in shells for f in frames))
            fig = Figure(figsize=(8, 3.6), constrained_layout=True)
            FigureCanvasAgg(fig)
            axes = fig.subplots(1, 2, sharey=True)
            width = 0.8 / len(replicas)
            for ax, (label, key) in zip(axes, shells):
                style(ax, f"Water molecules in the {label}", "Fraction of analyzed frames" if ax is axes[0] else "")
                for i, rep in enumerate(replicas):
                    counts = np.bincount([int(round(f["measures"][key])) for f in by_replica[rep["id"]]],
                                         minlength=most + 1)
                    ax.bar(np.arange(most + 1) + (i - (len(replicas) - 1) / 2) * width, counts / counts.sum(),
                           width * 0.85, color=palette[i % len(palette)], label=labels[rep["id"]])
                ax.set_xticks(range(most + 1))
            save(fig, axes[1], f"measure_{index}", f"Water near the site: {name}",
                 f"Fraction of analyzed frames with each number of water molecules within {entry['first_shell']} Å "
                 f"of the site atoms (first shell) and from there to {entry['second_shell']} Å (second shell).")
        elif section == "contacts":
            series(f"measure_{index}", "Atom pairs in contact", f"Contacts: {name}",
                   f"Atom pairs of the two selections within {entry['cutoff']} Å. Native pairs are also in "
                   "contact in the reference structure; the total adds the other pairs.",
                   [("native", "-", measure(f"{stem}.native")), ("total", "--", measure(f"{stem}.total"))])
        elif section == "radius_of_gyration":
            series(f"measure_{index}", "Radius of gyration (Å)", f"Radius of gyration: {name}",
                   "Mass-weighted radius of gyration of the selected atoms.", [("", "-", measure(stem))])
        else:
            series(f"measure_{index}", "Solvent-accessible surface area (Å²)", f"Solvent-accessible surface: {name}",
                   "LCPO estimate for the selected atoms within their solute.", [("", "-", measure(stem))])
    classes = [key.split(".", 1)[1] for key in measured if key.startswith("secondary_structure.")]
    if classes:
        def total(names):
            return lambda f: sum(f["measures"][f"secondary_structure.{name}"] for name in classes if name in names)
        series("secondary_structure", "Fraction of residues", "Secondary structure content",
               "DSSP classes of the selected residues. Helix sums α, 3-10 and π helices; "
               "strand sums extended strands and bridges.",
               [("helix", "-", total(HELIX)), ("strand", "--", total(STRAND))])
    if replicas and all("correlation" in rep for rep in replicas):
        matrix = np.mean([np.loadtxt(analysis_dir / rep["correlation"]["file"], ndmin=2) for rep in replicas], axis=0)
        residues = [result["atoms"][i - 1]["residue"] for i in result["selection_indices"]["correlation"]]
        distinct = len(set(residues)) == len(residues)
        fig = Figure(figsize=(6.4, 5.2), constrained_layout=True)
        FigureCanvasAgg(fig)
        ax = fig.subplots()
        image = ax.imshow(matrix, origin="lower", vmin=-1, vmax=1, interpolation="nearest", aspect="auto",
                          cmap=LinearSegmentedColormap.from_list("correlation", ["#2370cd", "#efefef", "#ec4647"]))
        fig.colorbar(image, ax=ax, shrink=0.85).set_label("Correlation of displacements")
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=6, integer=True))
            if distinct:
                axis.set_major_formatter(FuncFormatter(
                    lambda x, _: str(residues[int(round(x))]) if 0 <= round(x) < len(residues) else ""))
        ax.set_xlabel("Residue number" if distinct else "Atom, in the order of the selection")
        ax.set_ylabel("Residue number" if distinct else "Atom, in the order of the selection")
        save(fig, ax, "correlation", "Correlated motion of the selected atoms",
             "Mean over the included replicas of the normalised covariance of atomic displacements after fitting: "
             "1 for atoms that move together, −1 for atoms that move in opposite directions.", False)
    thermo = {}
    for rep in replicas:
        if "thermo" in rep:
            with (analysis_dir / rep["thermo"]["file"]).open(newline="", encoding="utf-8") as stream:
                rows = list(csv.DictReader(stream))
            thermo[rep["id"]] = {key: [float(row[key]) for row in rows] for key in rows[0]}
    panels = [(key, label) for key, label in (("temperature_K", "Temperature (K)"),
                                              ("density_g_cm3", "Density (g/cm³)"),
                                              ("potential_energy_kcal_mol", "Potential energy (kcal/mol)"))
              if thermo and all(key in table for table in thermo.values())]
    if panels:
        fig = Figure(figsize=(8, 1.9 * len(panels) + 0.9), constrained_layout=True)
        FigureCanvasAgg(fig)
        axes = fig.subplots(len(panels), 1, sharex=True, squeeze=False)[:, 0]
        for ax, (key, label) in zip(axes, panels):
            style(ax, "", label)
            for i, rep in enumerate(replicas):
                if rep["id"] in thermo:
                    ax.plot([t / 1000 for t in thermo[rep["id"]]["time_ps"]], thermo[rep["id"]][key],
                            color=palette[i % len(palette)], linewidth=1, label=labels[rep["id"]])
        axes[-1].set_xlabel("Time (ns)")
        save(fig, axes[0], "thermo", "Thermodynamic records of the analyzed window",
             "Instantaneous values from the MD output records inside the analyzed time windows.")
    return plots, replica_labels


def _criteria_text(definition: dict) -> str:
    def conjunction(criteria):
        return " and ".join(f"{c['observable']} {c['op']} {c['value']}" for c in criteria)
    if "criteria" in definition:
        return conjunction(definition["criteria"])
    return " or ".join(f"{channel['id']}: ({conjunction(channel['criteria'])})" for channel in definition["any_of"])


def _criteria_lines(result: dict, x: str, y: str) -> dict[tuple[bool, float], bool]:
    """NAC boundaries on two observables: (on the y axis, value) -> belongs to a variant only."""
    lines = {}
    definitions = ([(result["nac_definition"], False)] if result.get("nac_definition") else []) + [
        (variant, True) for variant in result.get("nac_variants", [])]
    for definition, variant in definitions:
        groups = ([definition["criteria"]] if "criteria" in definition
                  else [channel["criteria"] for channel in definition["any_of"]])
        for criterion in (c for criteria in groups for c in criteria):
            if criterion["observable"] in (x, y):
                lines.setdefault((criterion["observable"] == y, float(criterion["value"])), variant)
    return lines


def _tables(result: dict) -> dict[str, list[dict]]:
    """Summary tables by report section; every number is copied from result.json."""
    tables = {"structure": [], "energy": [], "methods": [], "supplement": []}
    included = [rep for rep in result["replicas"] if rep["status"] == "included"]
    across = result.get("across_replicas")
    names = across["replicas"] if across else []
    mmpbsa = result["mmpbsa"]

    def statistics(label, item, digits=4):
        return [label, str(item["n"]), _format(item["mean"], digits), _format(item["std_dev"], digits),
                _format(item["std_error"], digits), *[_format(item["values"].get(name), digits) for name in names]]

    if across:
        rows = [[name, item["unit"], *statistics(name, item)[1:]] for name, item in across["quantities"].items()
                if not name.startswith("mmpbsa.")]
        tables["structure"].append({
            "title": "Averages across replicas",
            "caption": "Each replica contributes one time average. SD is the sample standard deviation over "
                       "replicas and SE is SD divided by the square root of n. Dihedral means are circular.",
            "columns": ["Quantity", "Unit", "n", "Mean", "SD", "SE", *names], "rows": rows})
        for name, pairs in across["hbonds"].items():
            entry = next(item for item in result["measures"]["hbonds"] if item["id"] == name)
            shown = pairs[:15]
            tables["structure"].append({
                "title": f"Hydrogen bonds: {name}",
                "caption": f"Fraction of analyzed frames with the donor–acceptor distance within {entry['distance']} Å "
                           f"and the donor–hydrogen–acceptor angle at least {entry['angle']}°. "
                           f"The {len(shown)} most occupied of {len(pairs)} pairs are listed.",
                "columns": ["Acceptor", "Donor hydrogen", "Donor", *names, "Mean", "SE"],
                "rows": [[pair["acceptor"], pair["donor_hydrogen"], pair["donor"],
                          *[_format(pair["values"][rep], 3) for rep in names],
                          _format(pair["mean"], 3), _format(pair["std_error"], 2)] for pair in shown]})
            bridges = {}
            for rep in included:
                for bridge in rep["hbonds"][name].get("water_bridges", []):
                    bridges.setdefault(" – ".join(bridge["residues"]), {})[rep["id"]] = bridge["fraction"]
            if bridges:
                ranked = sorted(bridges.items(), key=lambda item: (-sum(item[1].values()), item[0]))[:15]
                tables["structure"].append({
                    "title": f"Water bridges: {name}",
                    "caption": "Fraction of analyzed frames in which one water molecule is hydrogen-bonded to all "
                               f"listed residues. The {len(ranked)} most frequent of {len(bridges)} bridges are listed.",
                    "columns": ["Bridged residues", *names],
                    "rows": [[label, *[_format(values.get(rep, 0.0), 3) for rep in names]]
                             for label, values in ranked]})
    population = result.get("nac_statistics")
    if population:
        settings = population["settings"]
        rows, visit_rows = [], []
        for name, item in population["definitions"].items():
            if item["count"]:
                energy = [_format(item["free_energy_kcal_mol"], 3), "—"]
                if item["free_energy_interval_kcal_mol"] is not None:
                    low, high = item["free_energy_interval_kcal_mol"]
                    energy[1] = (f"{_format(low, 3)} to {_format(high, 3)}" if high is not None
                                 else f"≥ {_format(low, 3)}")
            else:
                energy = [f"> {_format(item['free_energy_limit_kcal_mol'], 3)}", "—"]
            inefficiency = [value for value in item["statistical_inefficiency_frames"].values() if value is not None]
            rows.append([name, f"{item['count']} / {item['frames']}", _format(item["fraction"], 3),
                         (f"{_format(item['interval'][0], 3)} to {_format(item['interval'][1], 3)}"
                          if item["interval"] is not None else item["interval_reason"]), *energy,
                         str(item["blocks"]), _format(max(inefficiency), 3) if inefficiency else "—"])
            for replica, visit in item["visits"].items():
                visit_rows.append([name, replica] + (
                    [str(visit[key]) for key in ("visits", "entries", "exits")]
                    + [_format(visit[key], 4) for key in ("mean_dwell_ps", "median_dwell_ps", "max_dwell_ps")]
                    + [str(visit["censored_visits"])] if "visits" in visit
                    else [visit["reason"], "—", "—", "—", "—", "—", "—"]))
        percent = f"{100 * settings['confidence']:g}%"
        tables["structure"].append({
            "title": "NAC population",
            "caption": f"Frames of the included replicas pooled. The {percent} interval resamples the blocks of "
                       f"{settings['block_frames']} frames with replacement {settings['resamples']} times "
                       f"(seed {settings['seed']}). −RT ln p at {population['temperature_K']:g} K is the free "
                       "energy of forming the NAC relative to all analyzed frames; where no NAC frame was found, "
                       "the table gives −RT ln(1/frames), the largest value this number of frames can resolve. "
                       "The interval holds only when a block is much longer "
                       "than g, the statistical inefficiency of the NAC series in frames; the largest g of the "
                       "replicas is listed.",
            "columns": ["Definition", "Hits / frames", "Fraction p", f"{percent} interval", "−RT ln p (kcal/mol)",
                        f"{percent} interval (kcal/mol)", "Blocks", "g (frames)"], "rows": rows})
        tables["structure"].append({
            "title": "NAC visits",
            "caption": "A visit is a run of consecutive NAC frames and lasts its number of frames times the frame "
                       "spacing. Entries and exits count the crossings of the NAC boundary. A censored visit "
                       "touches the first or last frame of a continuous segment. A lone frame has no dwell estimate.",
            "columns": ["Definition", "Replica", "Visits", "Entries", "Exits", "Mean dwell (ps)",
                        "Median dwell (ps)", "Longest dwell (ps)", "Censored"], "rows": visit_rows})
    for name, entry in result.get("clustering", {}).items():
        shown = entry["clusters"][:10]
        ids = [rep["id"] for rep in included]
        tables["structure"].append({
            "title": f"RMSD clusters: {name}",
            "caption": f"{entry['frames_clustered']} of {entry['frames_analyzed']} analyzed frames"
                       + (" (the NAC frames)" if entry["settings"]["frames"] == "nac" else "")
                       + f" clustered by the {entry['metric']}."
                       + (f" The representative is the {entry['representative_rule']}." if shown else "")
                       + (f" The {len(shown)} most populated of {len(entry['clusters'])} clusters are listed."
                          if len(entry["clusters"]) > len(shown) else "")
                       + (f" {entry['noise_frames']} frames belong to no cluster." if entry["noise_frames"] else ""),
            "columns": ["Cluster", "Frames", "Fraction", *ids, "Within-cluster distance (Å)", "Silhouette",
                        "Representative replica", "Native frame", "Time (ns)"],
            "rows": [[str(item["cluster"]), str(item["frames"]), _format(item["fraction"], 3),
                      *[str(item["by_replica"][rep]) for rep in ids], _format(item["average_distance_A"], 3),
                      _format(item["silhouette"], 3), item["representative"]["replica"],
                      str(item["representative"]["frame"]), _format(item["representative"]["time_ps"] / 1000, 5)]
                     for item in shown]})
    if result["pca"].get("status") == "not_available":
        tables["structure"].append({"title": "Principal component analysis", "caption": result["pca"]["reason"],
                                    "columns": ["Measurement", "Status"], "rows": [["PCA", "Not available"]]})
    def residue_table(residues, title, units, deviation):
        shown = sorted(residues, key=lambda row: -abs(row["total"]["mean"]))[:10]
        if shown:
            tables["energy"].append({
                "title": title,
                "caption": f"The largest absolute total contributions to the binding difference in {units}. "
                           "Residue numbers follow the MMPBSA.py complex topology.",
                "columns": ["Residue", "Partner", "van der Waals", "Electrostatic", "Polar solvation",
                            "Nonpolar solvation", "Total", deviation],
                "rows": [[f"{row['resname']} {row['residue']}", row["partner"],
                          *[_format(row[term]["mean"], 4) for term in ("van_der_waals", "electrostatic",
                                                                      "polar_solvation", "nonpolar_solvation", "total")],
                          _format(row["total"].get("std_error", row["total"].get("reported_std_error")), 3)]
                         for row in shown]})

    if mmpbsa["status"] == "by_replica" and across:
        groups = across.get("mmpbsa_groups")
        if groups is None:
            from .analysis import _mmpbsa_groups
            groups = _mmpbsa_groups(mmpbsa)
        for group in groups:
            names = group["replicas"]
            label = f"{group['method'].upper()} ({', '.join(names)})"
            tables["energy"].append({
                "title": f"Energy terms across replicas — {label}",
                "caption": f"Terms of the binding difference in {group['units']}. "
                           f"Receptor {group['receptor_mask']} and substrate {group['substrate_mask']}. "
                           "Each replica contributes one mean. SD and SE are over replicas.",
                "columns": ["Term", "n", "Mean", "SD", "SE", *names],
                "rows": [statistics(name, item, 5) for name, item in group["quantities"].items()]})
            residue_table(group["decomposition"], f"Largest per-residue contributions — {label}",
                          group["decomposition_units"], "SE of total over replicas")
    elif mmpbsa["status"] == "parsed":
        if mmpbsa.get("components"):
            tables["energy"].append({
                "title": "Energy terms",
                "caption": f"Terms of the binding difference (complex − receptor − ligand) in {mmpbsa['units']}. "
                           "SD and SE are those reported by MMPBSA.py over frames, without a correlation correction.",
                "columns": ["Term", "Mean", "Reported SD", "Reported SE"],
                "rows": [[item["name"], _format(item["mean"], 5), _format(item["reported_std_dev"], 5),
                          _format(item["reported_std_error"], 5)] for item in mmpbsa["components"]]})
        decomposition = mmpbsa.get("decomposition", {})
        residue_table(decomposition.get("residues", []), "Largest per-residue contributions",
                      decomposition.get("units"), "Reported SE of total")
    rows = []
    for section, entries in result.get("measures", {}).items():
        for entry in entries if isinstance(entries, list) else [entries]:
            rows.append([section, entry.get("id", "—"),
                         "; ".join(f"{key}: {value}" for key, value in entry.items() if key != "id")])
    if rows:
        tables["methods"].append({"title": "Optional measurements",
                                  "caption": "Selections and cutoffs as configured; distances in Å, angles in degrees.",
                                  "columns": ["Measurement", "ID", "Settings"], "rows": rows})
    rows = [[variant["id"], _criteria_text(variant), variant["source"]] for variant in result.get("nac_variants", [])]
    if rows:
        tables["methods"].append({
            "title": "NAC variants",
            "caption": "Definitions applied to the same frames as the NAC criteria above.",
            "columns": ["ID", "Criteria", "Source"], "rows": rows})
    rows = [[name, entry["settings"]["mask"], str(entry["atoms"]),
             "; ".join(f"{key}: {str(value).lower() if isinstance(value, bool) else value}"
                       for key, value in entry["settings"].items() if key != "mask"),
             str(len(entry["clusters"])), _format(entry["quality"]["dbi"], 3), _format(entry["quality"]["psf"], 4)]
            for name, entry in result.get("clustering", {}).items()]
    if rows:
        tables["methods"].append({
            "title": "RMSD clustering",
            "caption": "Settings as configured; distances in Å. DBI is the Davies–Bouldin index (lower means "
                       "better separated clusters) and pSF the pseudo-F statistic (higher means better separated).",
            "columns": ["ID", "Mask", "Atoms", "Settings", "Clusters found", "DBI", "pSF"], "rows": rows})
    rows = []
    for rep in included:
        for name, error in rep.get("correlated_error", {}).items():
            estimated = error["status"] == "estimated"
            rows.append([rep["id"], name, str(error["frames"]),
                         _format(error["statistical_inefficiency"], 3) if estimated else "—",
                         _format(error["effective_samples"], 3) if estimated else "—",
                         _format(error["std_error"], 3) if estimated else error["reason"]])
    if rows:
        tables["supplement"].append({
            "title": "Within-replica standard errors",
            "caption": "Standard error of each time average, from the statistical inefficiency g of the series: "
                       "frames divided by g count as independent samples. Thermodynamic series count MD output "
                       "records instead of frames.",
            "columns": ["Replica", "Series", "Frames", "g", "Effective samples", "SE"], "rows": rows})
    return tables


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
        plots, replica_labels = _plots(result, frames, assets, analysis_dir)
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
                topology = snapshot.get("topology", "selected.parm7")
                source_topology = (sampling_dir / topology).resolve()
                if not source_topology.is_relative_to(sampling_dir):
                    raise AnalysisError("Snapshot topology path escapes its sampling directory")
                if "topology_sha256" in snapshot and file_hash(source_topology) != snapshot["topology_sha256"]:
                    raise AnalysisError("Snapshot topology changed after sampling")
                if topology != "selected.parm7":
                    topology = f"{prefix}.parm7"
                    shutil.copyfile(source_topology, assets / topology)
                    links.append({"name": topology, "relative": topology,
                                  "data": _data_uri(source_topology, "application/octet-stream")})
                snapshot["topology"] = topology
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
        context = {"result": result, "plots": plots, "tables": _tables(result),
                   "replica_labels": replica_labels,
                   "snapshots": snapshots, "links": links,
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
