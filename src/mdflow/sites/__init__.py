"""Site profile loader. A site profile = a YAML file describing scheduler
flags, module loads, conda env, and amber.sh path. Bundled with the package:
generic `local`, `pbs`, `torque`, `slurm`, `uge` skeletons. Cluster-specific profiles must be
kept OUTSIDE the package and referenced via
`hpc.site_file: /path/to/your_profile.yaml` in system.yaml.
"""
from __future__ import annotations

import copy
from importlib import resources
from pathlib import Path
from typing import Any, Dict

from ..config import load_yaml_mapping, validate_user_config
from .runner import SCHEDULERS


def _bundled(name: str) -> Path:
    return Path(resources.files("mdflow.sites") / f"{name}.yaml")


def load_site(name_or_path: str, base_dir: str | Path | None = None, *,
              allow_short_name: bool = True) -> Dict[str, Any]:
    """Load a site profile by short name (`local` / `pbs` / `uge`) or by path to a
    user-supplied YAML file. A relative path is tried against `base_dir` (the
    directory of system.yaml) and then the current directory; `~` is expanded."""
    if allow_short_name and name_or_path in SCHEDULERS:
        p = _bundled(name_or_path)
    else:
        p = Path(name_or_path).expanduser()
        if not p.is_absolute() and base_dir is not None and (Path(base_dir) / p).is_file():
            p = Path(base_dir) / p
    if not p.is_file():
        raise FileNotFoundError(
            f"site profile {name_or_path!r} is not a file. "
            "Use a profile YAML file or a bundled name with hpc.site or --site."
        )
    site = load_yaml_mapping(p)
    validate_user_config({"hpc": site}, str(p))
    site["_source"] = str(p)
    return site


def merge_site_into_hpc(cfg: Dict[str, Any], site_override: str | None = None) -> Dict[str, Any]:
    """Resolve cfg['hpc']['site'] → bundled or user profile, then merge.

    Precedence: package defaults < site profile < values the user wrote under
    `hpc:` in system.yaml. Without `_user` (cfg not built by load_config) every
    hpc value counts as explicit.
    """
    hpc = cfg.get("hpc", {})
    explicit = (cfg.get("_user") or {}).get("hpc") if "_user" in cfg else hpc
    explicit = explicit or {}
    site_file = hpc.get("site_file") if not site_override else None
    site_ref = site_override or site_file or hpc.get("site") or "local"
    site = load_site(site_ref, cfg.get("_root"), allow_short_name=site_file is None)
    skip = ("site", "site_file")
    merged = {k: copy.deepcopy(v) for k, v in hpc.items() if v is not None and k not in skip}
    merged.update({k: v for k, v in site.items() if v is not None})
    for k, v in explicit.items():
        if v is not None and k not in skip:
            merged[k] = copy.deepcopy(v)
    if site_override:
        merged["scheduler"] = site.get("scheduler", merged.get("scheduler"))
    cfg["hpc_resolved"] = merged
    return cfg
