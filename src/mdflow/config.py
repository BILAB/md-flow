"""YAML config loader.

system.yaml schema (every field optional except `input.pdb`):

    input:
      pdb: complex.cif | complex.pdb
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
        "input": {"pdb": None, "ligand_resnames": None},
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
        },
        "hpc": copy.deepcopy(defaults.DEFAULT_HPC),
    }


# keys the code reads that have no entry in defaults
_EXTRA_KEYS = {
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
    if not cfg["input"]["pdb"]:
        raise ValueError(f"input.pdb is required in {path}")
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
    if not isinstance(decomp, list) or not decomp:
        raise ValueError(f"{path}: mmpbsa.decomp must list at least one decomposition pass "
                         f"(2 per-residue, 4 pairwise), got {decomp!r}")
    return cfg


def resolve_input_path(cfg: Dict[str, Any]) -> Path:
    p = Path(cfg["input"]["pdb"])
    if not p.is_absolute():
        p = Path(cfg["_root"]) / p
    return p.resolve()
