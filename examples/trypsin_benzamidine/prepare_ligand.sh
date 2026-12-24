#!/bin/bash
# Parameterize benzamidine (BEN) as the amidinium cation (+1, the form bound to
# Asp189 in 3PTB) for GAFF2 + ABCG2 using antechamber + parmchk2. Run this once
# after `prepare_input.py` and before `mdflow run -c system.yaml`. Requires
# AmberTools on PATH (`amber.sh` sourced).
set -euo pipefail
cd "$(dirname "$0")"

# The deposit has heavy atoms only. Add the 9 hydrogens of the amidinium from the
# heavy-atom geometry: one per ring CH along the outward bisector, two per NH2 in
# the plane of the amidine group at 120 degrees.
python - <<'PY'
import gemmi
import numpy as np

st = gemmi.read_structure("complex_2chain.cif")
res = st[0]["B"][0]
xyz = {a.name: np.array(a.pos.tolist()) for a in res}
unit = lambda v: v / np.linalg.norm(v)
hs = []
ring = ["C1", "C2", "C3", "C4", "C5", "C6"]
for i, name in enumerate(ring[1:], start=1):
    prev, nxt = xyz[ring[i - 1]], xyz[ring[(i + 1) % 6]]
    hs.append((f"H{i + 1}", xyz[name] + 1.08 * unit(2 * xyz[name] - prev - nxt)))
c = xyz["C"]
normal = unit(np.cross(xyz["N1"] - c, xyz["N2"] - c))
for n in ("N1", "N2"):
    u = unit(c - xyz[n])
    w = np.cross(normal, u)
    for k, sign in ((1, 1), (2, -1)):
        hs.append((f"H{n[1]}{k}", xyz[n] + 1.01 * (-0.5 * u + sign * 0.866 * w)))

lines = []
atoms = [(a.name, xyz[a.name], a.element.name) for a in res] + [(n, p, "H") for n, p in hs]
for i, (name, p, el) in enumerate(atoms, start=1):
    lines.append(f"HETATM{i:5d} {name:<4s} BEN B   1    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}"
                 f"  1.00  0.00          {el:>2s}")
open("BEN.pdb", "w").write("\n".join(lines) + "\nEND\n")
print(f"BEN.pdb: {len(atoms)} atoms ({len(hs)} H)")
PY

antechamber -i BEN.pdb -fi pdb -o BEN.prep -fo prepi \
    -c abcg2 -at gaff2 -nc 1 -m 1 -rn BEN -pf n

# antechamber rounds the charges to 0.001, and their sum is off the net charge by that much.
# Put the difference on the atom with the largest charge, so that the system is neutral.
python - <<'PY'
import re

lines = open("BEN.prep").read().splitlines()
rows = [i for i, ln in enumerate(lines) if len(ln.split()) >= 11 and ln.split()[0].isdigit()]
q = {i: float(lines[i].split()[10]) for i in rows}
off = 1 - sum(q.values())
i = max(q, key=lambda k: abs(q[k]))
lines[i] = re.sub(r"-?\d+\.\d+(?=\s*$)", f"{q[i] + off:.6f}", lines[i])
open("BEN.prep", "w").write("\n".join(lines) + "\n")
print(f"BEN.prep: net charge {sum(q.values()):.6f} set to 1 ({off:+.6f} on atom {lines[i].split()[1]})")
PY

parmchk2 -i BEN.prep -f prepi -o frcmod.BEN -s gaff2

echo "Wrote BEN.prep and frcmod.BEN — ready for mdflow run."
