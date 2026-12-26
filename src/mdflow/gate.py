"""Acceptance gate for the equilibration, checked before rest_pr/pre_pr/production.

"The stage finished" is not "the model is sound". Each criterion is measured from
the stage's own artefacts against the bounds in md.gate (defaults.DEFAULT_GATE).
Results go to c_eq/gate.json.
"""
from __future__ import annotations

import json
import re
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Dict, List

from . import pdb as pdblib
from .analysis import AnalysisError, _table, atom_indices, atom_mask, load_topology, run_cpptraj
from .completion import eq_stems

_NSTEP = re.compile(r"NSTEP\s*=\s*\d+\s+TIME\(PS\)\s*=\s*\S+\s+TEMP\(K\)\s*=\s*(\S+)")


def read_md_out(out_path: Path) -> Dict[str, float | None]:
    """Last instantaneous temperature before the AVERAGES block."""
    text = Path(out_path).read_text(errors="replace") if Path(out_path).is_file() else ""
    i = text.find("A V E R A G E S")
    inst = _NSTEP.findall(text[:i] if i >= 0 else text)
    return {"temp_end": float(inst[-1]) if inst else None}


def ca_rmsd(parm: Path, ref: Path, rst: Path, n_solute: int, log: Path,
            settings: dict) -> tuple[float | None, str]:
    """Fit and measure RMSD on the selected atoms."""
    top = load_topology(parm)
    if "rmsd_mask" in settings:
        mask = settings["rmsd_mask"]
        try:
            count = len(atom_indices(top, mask, allow_empty=True))
        except AnalysisError as exc:
            raise AnalysisError("md.gate.rmsd_mask must be a static Amber mask selecting at least three atoms") from exc
    else:
        solute = [atom for atom in top.atoms if atom.residue.idx < n_solute and atom.atomic_number > 1]
        alpha = [atom for atom in solute if atom.name == "CA" and atom.atomic_number == 6]
        backbone = [atom for atom in solute if atom.name in {"N", "CA", "C", "O", "OXT"}
                    and (atom.name != "CA" or atom.atomic_number == 6)]
        chosen = next((atoms for atoms in (alpha, backbone) if len(atoms) >= 3), solute)
        count = len(chosen)
        mask = atom_mask([atom.idx for atom in chosen]) if chosen else ""
    if count < 3:
        raise AnalysisError(f"Gate RMSD mask {mask!r} selects {count} atoms. "
                            "Set md.gate.rmsd_mask to a mask selecting at least three atoms")
    executable = shutil.which("cpptraj")
    if executable is None:
        return None, mask
    with tempfile.TemporaryDirectory(dir=log.parent) as tmp:
        directory = Path(tmp)
        (directory / "system.parm7").symlink_to(parm.resolve())
        solute = [atom.idx for atom in top.atoms if atom.residue.idx < n_solute]
        _write_whole(top, solute, {ref: directory / "ref.rst7", rst: directory / "eq.rst7"})
        try:
            run_cpptraj(executable, directory, ["parm system.parm7", "reference ref.rst7",
                                                "trajin eq.rst7", f"rms Drift {mask} reference out rmsd.dat"],
                        "gate")
            return float(_table(directory / "rmsd.dat", 1, 2)[0, 1]), mask
        except (RuntimeError, AnalysisError):
            return None, mask
        finally:
            output = (directory / "gate.log").read_text(encoding="utf-8", errors="replace")
            log.write_text(output, encoding="utf-8")


def _write_whole(top, solute: List[int], files: Dict[Path, Path]) -> None:
    """Copies of the structures with the molecules of the solute whole and side by side. The two may
    hold a chain in different periodic images, which is no drift. The second is put into the images
    that are closest to the arrangement of the first."""
    import numpy as np

    from .imaging import box_vectors, complex_edges, joined
    from .openmm_engine import write_ncrst
    from .topology import _read_restart
    bonds = [(b.atom1.idx, b.atom2.idx) for b in top.bonds]
    edges = first = None
    for source, target in files.items():
        state = _read_restart(source)
        if state.box is None or not solute:
            target.symlink_to(source.resolve())
            continue
        xyz, cell = np.asarray(state.coordinates, dtype=float).reshape(-1, 3), box_vectors(state.box)
        if edges is None:
            edges = complex_edges(xyz, cell, bonds, solute)
            whole = first = joined(xyz, cell, edges)
        else:
            whole = joined(xyz, cell, edges, like=first)
        write_ncrst(str(target), whole, None, list(state.box), float(state.time or 0.0),
                    "mdflow gate")


def nc_frames(paths: List[Path]) -> int:
    from .topology import _evict_amber_parmed
    _evict_amber_parmed()
    from parmed.amber import NetCDFTraj  # type: ignore
    return sum(int(NetCDFTraj.open_old(str(p)).frame) for p in paths if p.is_file())


def _verdict(passed: bool | None) -> str:
    return "SKIP" if passed is None else ("PASS" if passed else "FAIL")


def run_gate(cfg: Dict, rundir: Path, a_top: Path, reference: Path | None = None) -> Dict:
    """Measure every criterion, write c_eq/gate.json and return it. A criterion
    that cannot apply (no restraints, trajectories not kept) is SKIP, not PASS.
    `reference` is the structure the equilibration started from when that is not
    b_min/min2.rst7 (input.start: equilibrate)."""
    g = cfg["md"]["gate"]
    eq = cfg["md"]["equilibrate"]
    c_eq = Path(rundir) / "c_eq"
    stems = eq_stems(cfg)
    npt = stems[1:]
    res: Dict[str, Dict] = {}

    n_solute = (pdblib.parm_solute_residue_count(a_top / "complex.parm7") if cfg["input"].get("parm7")
                else pdblib.solute_residue_count(a_top / "complex.cif"))
    want = eq["restraint_mask_template"].format(n_solute_residues=n_solute)
    m = re.search(r"restraintmask\s*=\s*'([^']*)'", (c_eq / "md1.in").read_text()
                  if (c_eq / "md1.in").is_file() else "")
    used = m.group(1) if m else None
    res["mask"] = {"value": used, "expected": want, "pass": used == want}

    last = read_md_out(c_eq / f"{stems[-1]}.out")
    t, target = last["temp_end"], float(eq["temp_final"])
    res["temp"] = {"value": t, "target": target, "tol_K": g["temp_tol_K"],
                   "pass": t is not None and abs(t - target) < g["temp_tol_K"]}

    r, fit_mask = ca_rmsd(a_top / "complex.parm7", reference or Path(rundir) / "b_min" / "min2.rst7",
                          c_eq / f"{stems[-1]}.rst7", n_solute, c_eq / "gate_cpptraj.log", g)
    res["drift"] = {"value": r, "mask": fit_mask, "max_A": g["ca_rmsd_max_A"],
                    "pass": r is not None and r < g["ca_rmsd_max_A"]}
    if r is None:
        res["drift"]["note"] = "RMSD not measured: cpptraj is not on PATH or failed (see gate_cpptraj.log)"

    from .topology import _evict_amber_parmed
    _evict_amber_parmed()
    import parmed as pmd  # type: ignore
    q = sum(a.charge for a in pmd.load_file(str(a_top / "complex.parm7")).atoms)
    res["charge"] = {"value": round(float(q), 5), "tol": g["charge_tol"],
                     "pass": abs(q) < g["charge_tol"]}

    restraints = (cfg.get("restraints") or {}).get("distance") or []
    if restraints:
        disang = c_eq / "disang.rst"
        n_emit = len(re.findall(r"^&rst", disang.read_text(), re.M)) if disang.is_file() else 0
        cols = {}
        for s in stems:
            lines = [ln.split() for ln in (c_eq / f"{s}_dist.dat").read_text().splitlines()
                     if ln.strip()] if (c_eq / f"{s}_dist.dat").is_file() else []
            cols[s] = len(lines[0]) - 1 if lines else 0
        res["restraints"] = {"emitted": n_emit, "configured": len(restraints), "trace_columns": cols,
                             "pass": n_emit == len(restraints)
                             and all(c == len(restraints) for c in cols.values())}
    else:
        res["restraints"] = {"pass": None, "note": "no restraints configured"}

    if eq.get("keep_trajectories", True):
        n = nc_frames([c_eq / f"{s}.nc" for s in npt])
        res["frames"] = {"value": n, "min": g["min_frames"], "pass": n >= g["min_frames"]}
    else:
        res["frames"] = {"pass": None, "note": "keep_trajectories is false"}

    passed = all(v["pass"] is not False for v in res.values())
    report = {"passed": passed, "criteria": res}
    (c_eq / "gate.json").write_text(json.dumps(report, indent=2) + "\n")
    for k, v in res.items():
        shown = (f"{v['emitted']}/{v['configured']} emitted, trace columns {v['trace_columns']}"
                 if "emitted" in v else v.get("value", v.get("note", "")))
        print(f"[mdflow] gate {k:<10} {_verdict(v['pass'])}  {shown}", file=sys.stderr)
    print(f"[mdflow] gate {'ACCEPT' if passed else 'REJECT'} ({c_eq / 'gate.json'})",
          flush=True, file=sys.stderr)
    return report
