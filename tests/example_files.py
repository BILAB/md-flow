"""Files as the external programs write them, for tests that replace the programs."""
from pathlib import Path

import numpy as np

_RESULTS = """\
|Receptor mask:                  ":1-3"
|Ligand mask:                    ":4-6"
|All units are reported in kcal/mole.
-------------------------------------------------------------------------------

{heading}:

Differences (Complex - Receptor - Ligand):
Energy Component            Average              Std. Dev.   Std. Err. of Mean
-------------------------------------------------------------------------------
VDWAALS                      0.3532                0.0100              0.0050
EEL                         -1.3984                0.0100              0.0050
{polar}                          2.2582                0.0100              0.0050

DELTA TOTAL                  {total:.4f}                0.0200              0.0100

-------------------------------------------------------------------------------
"""


def mmpbsa_results(method: str = "gb", total: float = 0.871) -> str:
    """The parts of an MMPBSA.py result that mdflow reads (AmberTools 25)."""
    heading, polar = ("POISSON BOLTZMANN", "EPB") if method == "pb" else ("GENERALIZED BORN", "EGB")
    return _RESULTS.format(heading=heading, polar=polar, total=total)


def trajectory(path: Path, seed: int = 0, frames: int = 3, atoms: int = 4, box: bool = True, title: str = "",
               first_time: float = 1.0) -> Path:
    from mdflow.topology import _evict_amber_parmed
    _evict_amber_parmed()
    from parmed.amber import NetCDFTraj
    xyz = np.random.default_rng(seed).uniform(0, 10, (frames, atoms, 3))
    out = NetCDFTraj.open_new(str(path), atoms, box=box, title=title)
    for i, frame in enumerate(xyz):
        out.add_coordinates(frame)
        if box:
            out.add_box([30.0, 30.0, 30.0, 90.0, 90.0, 90.0])
        out.add_time(first_time + i)
    out.close()
    return path
