"""Read the AMBER inputs mdflow writes: the mdin namelists and DISANG restraints.

Used by engines other than pmemd/sander (mdflow.openmm_engine) so that every
stage keeps one rendered `.in` file as the single description of what a segment
runs. Only the subset of the format that mdflow's templates emit is supported;
anything else is an error rather than silently ignored (see SUPPORTED_CNTRL).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List

import numpy as np


def image_shifts(displacements, box):
    """Lattice shifts to the images used by OpenMM's periodic forces."""
    delta = np.array(displacements, dtype=float, copy=True)
    shifts = np.empty(delta.shape, dtype=np.int64)
    for axis in (2, 1, 0):
        shifts[..., axis] = -np.floor(delta[..., axis] / box[axis, axis] + 0.5)
        delta += shifts[..., axis, None] * box[axis]
    return shifts

# &cntrl keys the OpenMM engine understands. Keys that only tune pmemd/sander
# internals and have no physical meaning for another engine are accepted and
# ignored (IGNORED_CNTRL); every other key raises, so a template change cannot
# quietly drop a setting.
SUPPORTED_CNTRL = {
    "imin", "irest", "ntx", "nstlim", "dt", "igb", "ntp", "barostat", "ntb", "ntc", "ntf",
    "cut", "iwrap", "ntpr", "ntwx", "ntwr", "ntt", "gamma_ln", "ig", "temp0", "tempi",
    "ntr", "restraintmask", "restraint_wt", "ioutfm", "nmropt", "ntxo", "ibelly",
    "bellymask", "ntmin", "maxcyc", "ncyc", "tol", "pres0", "mcbarint", "drms",
}
IGNORED_CNTRL = {"nscm", "jfastw", "watnam", "owtnm", "hwtnm1", "hwtnm2", "ntave", "taup"}

_VALUE = r"""('(?:[^']*)'|"(?:[^"]*)"|[^,\s/]+)"""
_PAIR = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*" + _VALUE)
_GROUP = re.compile(r"&(\w+)(.*?)(?:^|\s)/", re.S | re.M)


def _convert(raw: str):
    raw = raw.strip()
    if raw[:1] in "'\"":
        return raw[1:-1]
    text = raw.replace("D", "E").replace("d", "e")
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        return raw


def _pairs(body: str) -> Dict[str, object]:
    return {k.lower(): _convert(v) for k, v in _PAIR.findall(body)}


@dataclass
class MdIn:
    title: str
    cntrl: Dict[str, object]
    wt: List[Dict[str, object]] = field(default_factory=list)
    ewald: Dict[str, object] = field(default_factory=dict)
    files: Dict[str, str] = field(default_factory=dict)   # DISANG=, DUMPAVE=

    def get(self, key: str, default=None):
        return self.cntrl.get(key, default)


def parse_mdin(text: str) -> MdIn:
    """Parse an mdin text: title line, &cntrl / &ewald / &wt groups, KEY=file lines."""
    lines = text.splitlines()
    title = lines[0].strip() if lines else ""
    body = "\n".join(lines[1:])
    cntrl: Dict[str, object] = {}
    ewald: Dict[str, object] = {}
    wt: List[Dict[str, object]] = []
    for name, group in _GROUP.findall(body):
        name = name.lower()
        values = _pairs(group)
        if name == "cntrl":
            cntrl.update(values)
        elif name == "ewald":
            ewald.update(values)
        elif name == "wt":
            wt.append({k: (v.upper() if k == "type" and isinstance(v, str) else v)
                       for k, v in values.items()})
        else:
            raise ValueError(f"mdin namelist &{name} is not supported by this engine")
    unknown = sorted(set(cntrl) - SUPPORTED_CNTRL - IGNORED_CNTRL)
    if unknown:
        raise ValueError(f"mdin &cntrl key(s) not supported by this engine: {', '.join(unknown)}")
    files = {}
    for line in body.splitlines():
        m = re.match(r"\s*(DISANG|DUMPAVE|LISTIN|LISTOUT)\s*=\s*(\S+)", line, re.I)
        if m:
            files[m.group(1).upper()] = m.group(2)
    return MdIn(title=title, cntrl=cntrl, wt=wt, ewald=ewald, files=files)


def read_mdin(path: str | Path) -> MdIn:
    return parse_mdin(Path(path).read_text())


@dataclass
class NmrRestraint:
    """One &rst entry. `iat` is 1-based; r1..r4 are Angstrom (2 atoms) or degrees
    (3 atoms); rk2/rk3 are kcal/mol/A^2 or kcal/mol/rad^2. AMBER's energy has no 1/2:
    E = rk2 (r - r2)^2 on the lower wall, rk3 (r - r3)^2 on the upper wall, flat
    between r2 and r3, and linear (same slope as the parabola) below r1 and above r4."""
    iat: List[int]
    r1: float
    r2: float
    r3: float
    r4: float
    rk2: float
    rk3: float

    @property
    def kind(self) -> str:
        return {2: "distance", 3: "angle"}[len(self.iat)]


def parse_disang(text: str) -> List[NmrRestraint]:
    out: List[NmrRestraint] = []
    stripped = "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))
    for block in re.findall(r"&rst(.*?)(?:^|\s)/", stripped, re.S | re.M):
        m = re.search(r"iat\s*=\s*([-0-9,\s]+?)(?:,\s*)?(?=[A-Za-z]|$)", block, re.S)
        if not m:
            raise ValueError(f"&rst without iat: {block.strip()}")
        iat = [int(x) for x in re.split(r"[,\s]+", m.group(1).strip()) if x]
        if len(iat) not in (2, 3):
            raise ValueError(f"&rst with {len(iat)} atoms; only distances (2) and angles (3) "
                             "are supported")
        rest = block[m.end():]
        values = {k.lower(): float(_convert(v)) for k, v in _PAIR.findall(rest)}
        missing = [k for k in ("r1", "r2", "r3", "r4", "rk2", "rk3") if k not in values]
        if missing:
            raise ValueError(f"&rst iat={iat} lacks {', '.join(missing)}")
        out.append(NmrRestraint(iat=iat, **{k: values[k] for k in
                                            ("r1", "r2", "r3", "r4", "rk2", "rk3")}))
    return out


def nmr_energy(value: float, r: NmrRestraint) -> float:
    """AMBER flat-bottom energy (kcal/mol) at `value` (Angstrom, or radians for an
    angle, with r1..r4 then also given in radians). Reference for tests."""
    if value < r.r1:
        return r.rk2 * (r.r1 - r.r2) ** 2 + 2 * r.rk2 * (r.r2 - r.r1) * (r.r1 - value)
    if value < r.r2:
        return r.rk2 * (value - r.r2) ** 2
    if value <= r.r3:
        return 0.0
    if value <= r.r4:
        return r.rk3 * (value - r.r3) ** 2
    return r.rk3 * (r.r4 - r.r3) ** 2 + 2 * r.rk3 * (r.r4 - r.r3) * (value - r.r4)


def temp0_schedule(mdin: MdIn):
    """(istep1, istep2, value1, value2) of a TEMP0 weight change, or None."""
    for w in mdin.wt:
        if w.get("type") == "TEMP0":
            return (int(w.get("istep1", 0)), int(w.get("istep2", 0)),
                    float(w["value1"]), float(w["value2"]))
    return None


def dumpfreq(mdin: MdIn) -> int | None:
    for w in mdin.wt:
        if w.get("type") == "DUMPFREQ":
            return int(w.get("istep1", 0)) or None
    return None


def unsupported_wt(mdin: MdIn) -> List[str]:
    return [str(w.get("type")) for w in mdin.wt if w.get("type") not in ("TEMP0", "DUMPFREQ", "END")]
