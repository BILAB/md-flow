"""YAML config loader.

system.yaml schema (every field optional except the input: `input.pdb`, or
`input.parm7` with `input.rst7`):

    input:
      pdb: complex.cif | complex.pdb         # a solute structure; prepare builds the system
      # or a system built elsewhere (prepare only checks and copies it):
      # parm7: system.parm7
      # rst7: system.rst7                    # one file, or a list with one per replica
      # start: minimize                      # the stage rst7 feeds: minimize | equilibrate |
      #                                      # rest_pr | pre_pr | production | mmpbsa
      # trajectory: md.nc                    # with start: mmpbsa, instead of rst7
      # coordinates_only: false              # with start: rest_pr | pre_pr | production: true ignores
      #                                      # the velocities in rst7 and draws new ones
    forcefield:
      protein: ff19SB
      water: opc
      general: gaff2
      custom_prep: [ATP.prep]
      custom_frcmod: [frcmod.phos]
      extra_atom_types: ['"O3" "O" "sp3"']
    solvent:
      buffer_A: 10.0
      ion_concentration: 0.15
    md:
      minimize:
        stage1: { nstlim: 200, maxcyc: 500, ncyc: 100 }
        stage2: { nstlim: 200, maxcyc: 500, ncyc: 100 }
      equilibrate:
        nvt_steps: 100000
        npt_steps: [100000, 50000, 50000, 50000, 50000, 50000, 50000]
        restraint_weights: [10.0, 10.0, 5.0, 2.0, 1.0, 0.5, 0.2, 0.1]
      production:
        total_steps: 100000000                 # 200 ns
        split_segments: 20
      engine: pmemd                          # pmemd | sander | openmm
      openmm:                                # read only with engine: openmm
        platform: auto                       # auto | CUDA | OpenCL | CPU
        precision: mixed
        nonbonded: openmm                    # openmm | cupotential
    restraints:
      distance:                              # NMR-style distance restraints
        - { atoms: ["A:59@NH1", "A:229@OE2"], r2: 0.5, r3: 3.2, r4: 8.0, k: 2.0 }
    mmpbsa:
      receptor_chains: [A]                   # auto: all chains except last hetero
      ligand_chains: [B]
      receptor_extra: [ATP, MG]
      startframe: 1
      endframe: null                         # null = last production frame
      interval: 1
      igb: 8
      saltcon: 0.15
      decomp: [2, 4]
    hpc:
      site: pbs                              # local | pbs | torque | slurm | uge | path/to/profile.yaml
      queue: default
      walltime: "08:00:00"
      ngpus: 1
      conda_env: mdflow
      amber_sh: /path/to/ambertools/amber.sh   # AmberTools tree
      pmemd_sh: /path/to/pmemd/amber.sh        # separate pmemd tree (AMBER ≥ 24)
"""
from __future__ import annotations

import copy
from pathlib import Path
from typing import Any, Dict

import yaml

from . import defaults


def _deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    out = copy.deepcopy(base)
    for k, v in override.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def _default_config() -> Dict[str, Any]:
    return {
        # ligand_resnames is read nowhere; it stays so that system.yaml files written
        # by earlier versions of `mdflow init` still load
        "input": {"pdb": None, "ligand_resnames": None,
                  "parm7": None, "rst7": None, "start": None, "trajectory": None,
                  "coordinates_only": None},
        "replicas": defaults.DEFAULT_REPLICAS,
        "forcefield": copy.deepcopy(defaults.DEFAULT_FORCEFIELD),
        "solvent": copy.deepcopy(defaults.DEFAULT_SOLVENT),
        "md": {
            "seed": None,               # base for fixed per-segment pmemd seeds (mdstage.segment_seed)
            "engine": "pmemd",          # pmemd | sander (AmberTools, CPU) | openmm (only when chosen)
            "openmm": copy.deepcopy(defaults.DEFAULT_OPENMM),
            "minimize": copy.deepcopy(defaults.DEFAULT_MIN),
            "equilibrate": copy.deepcopy(defaults.DEFAULT_EQUIL),
            "gate": copy.deepcopy(defaults.DEFAULT_GATE),
            "rest_pr": copy.deepcopy(defaults.DEFAULT_REST_PR),
            "pre_pr": copy.deepcopy(defaults.DEFAULT_PRE_PR),
            "production": copy.deepcopy(defaults.DEFAULT_PROD),
        },
        "restraints": {"distance": []},
        "mmpbsa": {
            **copy.deepcopy(defaults.DEFAULT_MMPBSA),
            "receptor_chains": None,
            "ligand_chains": None,
            "receptor_extra": [],
            "ligand_mask": None,        # AMBER mask of the ligand residues, in place of the chains
        },
        "hpc": copy.deepcopy(defaults.DEFAULT_HPC),
    }


# keys the code reads that have no entry in defaults
_EXTRA_KEYS = {
    ("md", "gate"): {"rmsd_mask"},
    ("md", "equilibrate"): {"dumpfreq"},
    ("md", "production"): {"dumpfreq"},
    ("md", "rest_pr"): {"dumpfreq"},
    ("md", "pre_pr"): {"dumpfreq"},
    ("hpc",): {"extra_env", "conda_init", "gromacs_bin", "node_select",
               "extra_pbs_directives", "mpi_np_minimize", "uge_resources"},
}
_RESTRAINT_KEYS = {"atoms", "r1", "r2", "r3", "r4", "k", "comment"}


def validate_user_config(user_cfg: Dict[str, Any], where: str = "system.yaml") -> None:
    """Reject keys mdflow does not read. A misspelt key used to be merged in and
    ignored, so the run silently used the default instead (e.g. `totl_steps`)."""
    import difflib
    if not isinstance(user_cfg, dict):
        raise ValueError(f"{where}: top level must be a mapping, got {type(user_cfg).__name__}")
    unknown: list = []

    def walk(user: Dict, ref: Dict, path: tuple) -> None:
        allowed = set(ref) | _EXTRA_KEYS.get(path, set())
        for k, v in user.items():
            here = path + (k,)
            if k not in allowed:
                near = difflib.get_close_matches(str(k), sorted(allowed), n=1)
                unknown.append(".".join(map(str, here)) + (f" (did you mean '{near[0]}'?)" if near else ""))
                continue
            if isinstance(ref.get(k), dict):
                if not isinstance(v, dict):
                    raise ValueError(f"{where}: {'.'.join(map(str, here))} must be a mapping")
                walk(v, ref[k], here)

    walk(user_cfg, _default_config(), ())
    for i, r in enumerate((user_cfg.get("restraints") or {}).get("distance") or []):
        if not isinstance(r, dict):
            raise ValueError(f"{where}: restraints.distance[{i}] must be a mapping")
        for k in r:
            if k not in _RESTRAINT_KEYS:
                unknown.append(f"restraints.distance[{i}].{k}")
    if unknown:
        raise ValueError(f"{where}: unknown key(s) " + "; ".join(unknown))


ENTRY_STAGES = ("minimize", "equilibrate", "rest_pr", "pre_pr", "production", "mmpbsa")
# the stages that continue a run: entered from input.rst7 they read its velocities
VELOCITY_STAGES = ("rest_pr", "pre_pr", "production")


def is_set(cfg: Dict[str, Any], *keys: str) -> bool:
    """Whether system.yaml itself gives this key (cfg holds the merged defaults as well)."""
    node: Any = cfg.get("_user")
    for key in keys:
        if not isinstance(node, dict) or node.get(key) is None:
            return False
        node = node[key]
    return True


def entry_stage(cfg: Dict[str, Any]) -> str:
    """The stage the input coordinates feed: `input.start` of a parm7 input, else minimize."""
    return (cfg.get("input") or {}).get("start") or "minimize"


def _as_list(value: Any) -> list:
    return list(value) if isinstance(value, (list, tuple)) else [value]


def _check_input(cfg: Dict[str, Any], user_cfg: Dict[str, Any], path: Path) -> None:
    """`input` names either a structure to build a system from (pdb) or a system
    built elsewhere (parm7 with rst7, or with a trajectory for MM/PBSA alone)."""
    inp = cfg["input"]
    if not inp["parm7"]:
        if not inp["pdb"]:
            raise ValueError(f"{path}: input.pdb, or input.parm7 with input.rst7, is required")
        given = [k for k in ("rst7", "start", "trajectory", "coordinates_only") if inp[k]]
        if given:
            raise ValueError(f"{path}: input.{given[0]} is read only with input.parm7")
        chains = [k for k in ("receptor_chains", "ligand_chains", "receptor_extra")
                  if (user_cfg.get("mmpbsa") or {}).get(k)]
        if cfg["mmpbsa"]["ligand_mask"] and chains:
            raise ValueError(f"{path}: give mmpbsa.ligand_mask or mmpbsa.{chains[0]}, not both: the mask "
                             f"alone selects the ligand, and everything else is the receptor")
        return
    if inp["pdb"]:
        raise ValueError(f"{path}: give input.pdb or input.parm7, not both")
    unused = [k for k in ("forcefield", "solvent") if user_cfg.get(k)]
    if unused:
        raise ValueError(f"{path}: {' and '.join(unused)} would have no effect: input.parm7 is used "
                         f"as it is. Remove the section{'s' if len(unused) > 1 else ''}")
    start = entry_stage(cfg)
    if start not in ENTRY_STAGES:
        raise ValueError(f"{path}: input.start must be one of {', '.join(ENTRY_STAGES)}, got {start!r}")
    only = inp["coordinates_only"]
    if only is not None and not isinstance(only, bool):
        raise ValueError(f"{path}: input.coordinates_only must be true or false, got {only!r}")
    if only and start not in VELOCITY_STAGES:
        raise ValueError(f"{path}: input.coordinates_only would have no effect with start: {start}, "
                         f"which never reads velocities. It applies to start: "
                         f"{', '.join(VELOCITY_STAGES[:-1])} or {VELOCITY_STAGES[-1]}")
    wanted, other = ("trajectory", "rst7") if start == "mmpbsa" else ("rst7", "trajectory")
    if not inp[wanted]:
        raise ValueError(f"{path}: input.{wanted} is required with input.parm7"
                         + (" and start: mmpbsa" if start == "mmpbsa" else ""))
    if inp[other]:
        raise ValueError(f"{path}: input.{other} is not read with start: {start}"
                         + ("" if start == "mmpbsa" else "; a trajectory is read only with start: mmpbsa"))
    files = _as_list(inp[wanted])
    if start == "mmpbsa" and len(files) == 1 and not user_cfg.get("replicas"):
        cfg["replicas"] = 1            # one trajectory is one sample, whatever the default
    n = int(cfg.get("replicas", 1))
    if isinstance(inp[wanted], (list, tuple)) and len(files) != n:
        raise ValueError(f"{path}: input.{wanted} lists {len(files)} file(s) for replicas: {n}; "
                         f"give one file, or one per replica")
    if start == "mmpbsa" and n > 1:
        paths = input_files({"input": inp, "_root": str(path.parent)}, wanted)
        if len(set(paths)) != n:
            raise ValueError(f"{path}: replicas: {n} needs {n} different input.trajectory files, got "
                             f"{len(set(paths))}. The same trajectory counted twice is not a second sample; "
                             f"for one trajectory set replicas: 1")
    chains = [k for k in ("receptor_chains", "ligand_chains", "receptor_extra")
              if (user_cfg.get("mmpbsa") or {}).get(k)]
    if chains:
        raise ValueError(f"{path}: mmpbsa.{chains[0]} needs chain IDs, which a parm7 does not carry; "
                         f"with input.parm7 choose the ligand by mmpbsa.ligand_mask (e.g. ':291')")
    for i, r in enumerate(cfg["restraints"]["distance"] or []):
        for atom in r.get("atoms") or []:
            if ":" in str(atom) and str(atom).split(":", 1)[0].strip():
                raise ValueError(
                    f"{path}: restraints.distance[{i}] atom {atom!r} has a chain prefix, which a parm7 "
                    f"does not carry; write 'RESIDUE@ATOM' with the residue index of the topology")


def input_files(cfg: Dict[str, Any], key: str) -> list:
    """Absolute paths of input.<key> (parm7, rst7 or trajectory); [] when unset."""
    value = cfg["input"].get(key)
    if not value:
        return []
    root = Path(cfg["_root"])
    out = []
    for entry in _as_list(value):
        p = Path(str(entry)).expanduser()
        out.append((p if p.is_absolute() else root / p).resolve())
    return out


def load_config(path: str | Path) -> Dict[str, Any]:
    """Load system.yaml and merge over defaults. Keeps source path in `_root`."""
    path = Path(path).resolve()
    with open(path, "r", encoding="utf-8") as f:
        user_cfg = yaml.safe_load(f) or {}
    validate_user_config(user_cfg, str(path))
    cfg = _deep_merge(_default_config(), user_cfg)
    # what the user wrote, before defaults were merged in: site profiles must be
    # able to override defaults but not explicit settings
    cfg["_user"] = copy.deepcopy(user_cfg)
    cfg["_root"] = str(path.parent)
    cfg["_config_path"] = str(path)
    _check_input(cfg, user_cfg, path)
    omm = cfg["md"]["openmm"]
    for key, value, allowed in (("md.engine", cfg["md"]["engine"], ("pmemd", "sander", "openmm")),
                                ("md.openmm.platform", omm["platform"],
                                 ("auto", "CUDA", "OpenCL", "CPU", "Reference")),
                                ("md.openmm.precision", omm["precision"], ("single", "mixed", "double")),
                                ("md.openmm.nonbonded", omm["nonbonded"], ("openmm", "cupotential")),
                                ("mmpbsa.method", cfg["mmpbsa"]["method"], ("gb", "pb"))):
        if value not in allowed:
            raise ValueError(f"{path}: {key} must be one of {', '.join(allowed)}, got {value!r}")
    if omm["nonbonded"] == "cupotential" and (
            omm["platform"] not in ("auto", "CUDA") or float(omm["ewald_error_tolerance"]) != 0.0005):
        raise ValueError(f"{path}: md.openmm.nonbonded: cupotential needs platform auto or CUDA and "
                         f"ewald_error_tolerance 0.0005")
    ff, written = cfg["forcefield"], user_cfg.get("forcefield") or {}
    if ff["water"] != defaults.DEFAULT_FORCEFIELD["water"]:
        unset = [k for k in ("water_box", "water_frcmod", "ions_frcmod") if k not in written]
        if unset:
            raise ValueError(
                f"{path}: forcefield.water is {ff['water']!r}, but {', '.join(unset)} still name the "
                f"{defaults.DEFAULT_FORCEFIELD['water']} files. Set water_box, water_frcmod and ions_frcmod "
                f"for that water model too (TIP3P: TIP3PBOX, frcmod.tip3p, frcmod.ionsjc_tip3p)")
    decomp = cfg["mmpbsa"]["decomp"]
    if not isinstance(decomp, list):
        raise ValueError(f"{path}: mmpbsa.decomp must be a list of decomposition passes "
                         f"(2 per-residue, 4 pairwise; [] for none), got {decomp!r}")
    return cfg


def resolve_input_path(cfg: Dict[str, Any]) -> Path:
    p = Path(cfg["input"]["pdb"])
    if not p.is_absolute():
        p = Path(cfg["_root"]) / p
    return p.resolve()
