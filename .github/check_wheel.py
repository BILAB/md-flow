"""Check an installed mdflow wheel: it is not the source tree, and it carries every
template and site profile the source tree has, and nothing else beside them."""
import sys
from importlib import resources
from pathlib import Path

import mdflow
from mdflow import render, sites

src = Path(__file__).resolve().parents[1] / "src" / "mdflow"
pkg = Path(mdflow.__file__).parent
if src in (pkg, *pkg.parents):
    sys.exit(f"mdflow was imported from the source tree ({pkg}), not the wheel")

for sub, pattern in (("templates", "*"), ("sites", "*.yaml")):
    want = sorted(p.name for p in (src / sub).glob(pattern) if p.is_file() and p.suffix != ".py")
    got = sorted(p.name for p in (pkg / sub).glob(pattern) if p.is_file() and p.suffix != ".py")
    if want != got:
        sys.exit(f"{sub}/: wheel has {got}, source tree has {want}")

render.render("min1.in.j2", {"maxcyc": 1, "ncyc": 1, "nstlim": 1, "ntpr": 1, "ntwr": 1,
                             "ibelly": 1, "bellymask": "", "nmropt": 0, "disang": "", "dumpave": ""})
for y in (pkg / "sites").glob("*.yaml"):
    sites.load_site(y.stem)
print(f"wheel OK: mdflow {mdflow.__version__} from {pkg}, "
      f"{len(list(resources.files('mdflow').joinpath('templates').iterdir()))} templates")
