"""Jinja2 wrapper that loads templates from the package's templates/ dir."""
from __future__ import annotations

import os
from importlib import resources
from pathlib import Path
from typing import Any, Dict

from jinja2 import Environment, FileSystemLoader, StrictUndefined


def atomic_write_text(path: str | Path, text: str, encoding: str = "utf-8") -> Path:
    """Write text via tmp+rename so a SIGINT mid-write cannot leave a half-
    written file. Used by every text-output path in the package."""
    out = Path(path)
    tmp = out.with_suffix(out.suffix + ".tmp")
    tmp.write_text(text, encoding=encoding)
    os.replace(tmp, out)
    return out


def _templates_dir() -> Path:
    return Path(resources.files("mdflow") / "templates")


def render(template_name: str, ctx: Dict[str, Any]) -> str:
    env = Environment(
        loader=FileSystemLoader(str(_templates_dir())),
        undefined=StrictUndefined,
        keep_trailing_newline=True,
        trim_blocks=False,
        lstrip_blocks=False,
    )
    return env.get_template(template_name).render(**ctx)


def render_to(template_name: str, ctx: Dict[str, Any], out_path: str | Path) -> Path:
    text = render(template_name, ctx)
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    return atomic_write_text(out, text)


def package_static(name: str) -> Path:
    """Path to a static (non-templated) file under templates/."""
    return _templates_dir() / name
