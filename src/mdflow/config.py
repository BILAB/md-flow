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
        npt_steps: [5000, 95000, 50000, 50000, 50000, 50000, 50000, 50000]
        restraint_weights: [10.0, 10.0, 10.0, 5.0, 2.0, 1.0, 0.5, 0.2, 0.1]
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
import sys
from pathlib import Path
from types import UnionType
from typing import Any, Dict, get_args, get_origin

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


# Types for keys without a scalar or a populated list as their default.
_FIELD_TYPES = {
    "input": {
        "pdb": str | None, "parm7": str | None, "start": str | None,
        "rst7": str | list[str] | None, "trajectory": str | list[str] | None,
        "ligand_resnames": list[str] | None, "coordinates_only": bool | None,
    },
    "forcefield": {"custom_prep": list[str], "custom_frcmod": list[str],
                   "extra_atom_types": list[str]},
    "md": {
        "seed": int | None,
        "openmm": {"device_index": int | str | None},
        "gate": {"rmsd_mask": str},
        "equilibrate": {"dumpfreq": int},
        "rest_pr": {"temp": float | None, "dumpfreq": int},
        "pre_pr": {"temp": float | None, "dumpfreq": int},
        "production": {"temp": float | None, "dumpfreq": int},
    },
    "restraints": {"distance": list[dict]},
    "mmpbsa": {
        "receptor_chains": list[str] | None, "ligand_chains": list[str] | None,
        "receptor_extra": list[str], "ligand_mask": str | None, "endframe": int | None,
    },
    "hpc": {
        "queue": str | None, "walltime": str | None, "modules": list[str],
        "conda_env": str | None, "amber_sh": str | None, "pmemd_sh": str | None,
        "site_file": str | None, "conda_init": str | None, "gromacs_bin": str | None,
        "node_select": str | None, "mpi_np_minimize": int | None,
        "extra_pbs_directives": list[str], "uge_resources": list[str],
        "uge_gpu_resource": str | None, "uge_parallel_env": str | None,
        "extra_env": dict[str, str | int | float | bool],
    },
}
_RESTRAINT_TYPES = {
    "atoms": list[str], "r1": float, "r2": float, "r3": float, "r4": float,
    "k": float, "comment": str,
}


def _default_types(defaults: Dict) -> Dict:
    return {key: _default_types(value) if isinstance(value, dict)
            else list[type(value[0])] if isinstance(value, list) and value
            else type(value) for key, value in defaults.items()}


def _matches_type(value: Any, expected: Any) -> bool:
    if get_origin(expected) is UnionType:
        return any(_matches_type(value, option) for option in get_args(expected))
    if expected is float:
        return type(value) in (int, float)
    return type(value) is (get_origin(expected) or expected)


def _type_description(expected: Any) -> str:
    origin = get_origin(expected)
    if origin is UnionType:
        return " or ".join(map(_type_description, get_args(expected)))
    if origin is list:
        return "a list"
    if origin is dict or expected is dict:
        return "a mapping"
    return {bool: "true or false", int: "an integer", float: "a number",
            str: "a string (quote it if needed)", type(None): "null"}[expected]


class _UniqueKeyLoader(yaml.SafeLoader):
    def __init__(self, stream):
        super().__init__(stream)
        self.checked = set()

    def flatten_mapping(self, node):
        # Check before flattening so explicit keys can still override YAML merges.
        if node not in self.checked:
            self.checked.add(node)
            seen = set()
            for key_node, _ in node.value:
                if not isinstance(key_node, yaml.ScalarNode):
                    raise ValueError(f"mapping keys must be scalars at {key_node.start_mark}")
                if key_node.tag in ("tag:yaml.org,2002:merge", "tag:yaml.org,2002:value"):
                    key = key_node.value
                else:
                    key = self.construct_object(key_node)
                if key in seen:
                    raise ValueError(f"duplicate key {key!r}. Write it once at {key_node.start_mark}")
                seen.add(key)
        super().flatten_mapping(node)


def load_yaml_mapping(path: Path) -> Any:
    with path.open(encoding="utf-8") as stream:
        result = yaml.load(stream, Loader=_UniqueKeyLoader)
    return {} if result is None else result


def validate_user_config(user_cfg: Dict[str, Any], where: str = "system.yaml") -> None:
    """Check the keys and types before merging the defaults."""
    import difflib
    if not isinstance(user_cfg, dict):
        raise ValueError(f"{where}: top level must be a mapping, got {type(user_cfg).__name__}")
    unknown: list = []

    def check(value: Any, expected: Any, key: str) -> None:
        if isinstance(expected, dict):
            if not isinstance(value, dict):
                raise ValueError(f"{where}: {key} must be a mapping")
            walk(value, expected, key + ".")
            return
        if not _matches_type(value, expected):
            raise ValueError(f"{where}: {key} must be {_type_description(expected)}, got {value!r}")
        if get_origin(expected) is UnionType:
            expected = next(option for option in get_args(expected) if _matches_type(value, option))
        if get_origin(expected) is list:
            item_type, = get_args(expected)
            for i, item in enumerate(value):
                check(item, _RESTRAINT_TYPES if key == "restraints.distance" else item_type,
                      f"{key}[{i}]")
        elif get_origin(expected) is dict:
            key_type, value_type = get_args(expected)
            for name, item in value.items():
                check(name, key_type, f"{key} key {name!r}")
                check(item, value_type, f"{key}.{name}")

    def walk(user: Dict, ref: Dict, prefix: str) -> None:
        for k, v in user.items():
            here = f"{prefix}{k}"
            if k not in ref:
                near = difflib.get_close_matches(str(k), sorted(ref), n=1)
                unknown.append(here + (f" (did you mean '{near[0]}'?)" if near else ""))
                continue
            check(v, ref[k], here)

    walk(user_cfg, _deep_merge(_default_types(_default_config()), _FIELD_TYPES), "")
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
    written = user_cfg.get("input", {})
    if "ligand_resnames" in written:
        print("[mdflow] Warning: input.ligand_resnames has no effect. Remove it.", file=sys.stderr)
    if not inp["parm7"]:
        if not inp["pdb"]:
            raise ValueError(f"{path}: input.pdb, or input.parm7 with input.rst7, is required")
        given = [k for k in ("rst7", "start", "trajectory", "coordinates_only") if inp[k]]
        if given:
            raise ValueError(f"{path}: input.{given[0]} is read only with input.parm7")
        for key in ("rst7", "start", "trajectory", "coordinates_only"):
            if key in written:
                print(f"[mdflow] Warning: input.{key} has no effect with input.pdb. Remove it.",
                      file=sys.stderr)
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
    if only and start not in VELOCITY_STAGES:
        raise ValueError(f"{path}: input.coordinates_only would have no effect with start: {start}, "
                         f"which never reads velocities. It applies to start: "
                         f"{', '.join(VELOCITY_STAGES[:-1])} or {VELOCITY_STAGES[-1]}")
    if "coordinates_only" in written and start not in VELOCITY_STAGES:
        print(f"[mdflow] Warning: input.coordinates_only has no effect with start: {start}. Remove it.",
              file=sys.stderr)
    wanted, other = ("trajectory", "rst7") if start == "mmpbsa" else ("rst7", "trajectory")
    if not inp[wanted]:
        raise ValueError(f"{path}: input.{wanted} is required with input.parm7"
                         + (" and start: mmpbsa" if start == "mmpbsa" else ""))
    if inp[other]:
        raise ValueError(f"{path}: input.{other} is not read with start: {start}"
                         + ("" if start == "mmpbsa" else "; a trajectory is read only with start: mmpbsa"))
    if other in written:
        print(f"[mdflow] Warning: input.{other} has no effect with start: {start}. Remove it.",
              file=sys.stderr)
    files = _as_list(inp[wanted])
    if start == "mmpbsa" and len(files) == 1 and not user_cfg.get("replicas"):
        cfg["replicas"] = 1            # one trajectory is one sample, whatever the default
    n = cfg["replicas"]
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


def _pair_mmpbsa_settings(cfg: Dict[str, Any], user_cfg: Dict[str, Any], path: Path) -> None:
    """Settings that belong together: a GB model with its radii, and the salt of the box with
    that of the implicit solvent. One that is left out follows the other; a mismatch is reported."""
    mb, written = cfg["mmpbsa"], user_cfg.get("mmpbsa") or {}
    paired = defaults.GB_RADII.get(mb["igb"])
    if mb["method"] == "gb":
        if mb["igb"] not in defaults.GB_RADII:
            raise ValueError(f"{path}: mmpbsa.igb must be one of {', '.join(map(str, defaults.GB_RADII))}, "
                             f"got {mb['igb']}")
        if written.get("radii") is None:
            mb["radii"] = paired or mb["radii"]
        elif paired and mb["radii"] != paired:
            print(f"[mdflow] Warning: mmpbsa.igb: {mb['igb']} was parameterized with {paired} radii, "
                  f"not {mb['radii']}", file=sys.stderr)
    salt = (user_cfg.get("solvent") or {}).get("ion_concentration")
    if salt is not None and written.get("saltcon") is None:
        mb["saltcon"] = salt
    ff = cfg["forcefield"]
    if ff["protein"] == "ff19SB" and ff["water"] != "opc" and not cfg["input"]["parm7"]:
        print(f"[mdflow] Warning: ff19SB was developed with OPC water, not {ff['water']}. For TIP3P use ff14SB",
              file=sys.stderr)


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
    user_cfg = load_yaml_mapping(path)
    validate_user_config(user_cfg, str(path))
    cfg = _deep_merge(_default_config(), user_cfg)
    # what the user wrote, before defaults were merged in: site profiles must be
    # able to override defaults but not explicit settings
    cfg["_user"] = copy.deepcopy(user_cfg)
    cfg["_root"] = str(path.parent)
    cfg["_config_path"] = str(path)
    if cfg["replicas"] < 1:
        raise ValueError(f"{path}: replicas must be a positive integer")
    _check_input(cfg, user_cfg, path)
    from .restraints import resolve_window
    cfg["restraints"]["distance"] = [resolve_window(r, f"{path}: restraints.distance[{i}]")
                                     for i, r in enumerate(cfg["restraints"]["distance"] or [])]
    _pair_mmpbsa_settings(cfg, user_cfg, path)
    if "gromacs_bin" in (user_cfg.get("hpc") or {}):
        print("[mdflow] Warning: hpc.gromacs_bin has no effect: mdflow no longer uses GROMACS. Remove it.",
              file=sys.stderr)
    eq, own = cfg["md"]["equilibrate"], (user_cfg.get("md") or {}).get("equilibrate") or {}
    weights = list(eq["restraint_weights"])
    if own.get("npt_steps") is None and len(weights) == len(eq["npt_steps"]):
        # written for the seven NPT stages of earlier versions; the first of them is now two stages
        eq["restraint_weights"] = weights = [*weights[:2], *weights[1:]]
        print(f"[mdflow] md.equilibrate.restraint_weights: the first NPT stage is split in two, "
              f"so its weight {weights[1]} is used for both", file=sys.stderr)
    if len(weights) != 1 + len(eq["npt_steps"]):
        raise ValueError(f"{path}: md.equilibrate.restraint_weights ({len(weights)}) must have one value for NVT "
                         f"and one for each of the {len(eq['npt_steps'])} npt_steps")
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
    return cfg


def resolve_input_path(cfg: Dict[str, Any]) -> Path:
    p = Path(cfg["input"]["pdb"])
    if not p.is_absolute():
        p = Path(cfg["_root"]) / p
    return p.resolve()
