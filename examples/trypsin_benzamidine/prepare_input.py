#!/usr/bin/env python3
"""Split PDB 3PTB into a 2-chain complex.cif suitable for mdflow.

3PTB (β-trypsin + benzamidine inhibitor) deposits everything under auth chain
A — protein, BEN, Ca²⁺, and waters all share one chain ID. mdflow's MMPBSA
mask derivation assumes the receptor and ligand are in separate chains, so we
re-label BEN into chain B and drop Ca²⁺ + waters. Run this once before
`mdflow run -c system.yaml`.

Requires: gemmi (already a mdflow dep).
"""
from __future__ import annotations

from pathlib import Path

import gemmi

HERE = Path(__file__).resolve().parent
SRC = HERE / "complex.cif"            # raw 3PTB.cif from RCSB
DEST = HERE / "complex_2chain.cif"    # the split output


def main() -> None:
    st = gemmi.read_structure(str(SRC))
    st.setup_entities()
    # Clone the source metadata (including polymer sequences and connections).
    # Constructing a blank Structure silently discarded all six disulfides.
    out = st.clone()
    while len(out):
        del out[0]
    model = gemmi.Model("1")

    chain_a = gemmi.Chain("A")   # protein
    chain_b = gemmi.Chain("B")   # BEN
    retained = {}
    for src_model in st:
        for src_chain in src_model:
            for src_res in src_chain:
                if src_res.name == "BEN":
                    chain_b.add_residue(src_res)
                    retained[(src_chain.name, str(src_res.seqid), src_res.name)] = "B"
                elif src_res.entity_type == gemmi.EntityType.Polymer:
                    chain_a.add_residue(src_res)
                    retained[(src_chain.name, str(src_res.seqid), src_res.name)] = "A"
                # else: HOH, CA²⁺ ions → drop (re-added by tleap solvate)
        break

    model.add_chain(chain_a)
    model.add_chain(chain_b)
    out.add_model(model)
    # Coordination to the deliberately omitted calcium/waters is outside this
    # example. Never discard a covalent/disulfide connection to a removed atom.
    for i in range(len(out.connections) - 1, -1, -1):
        connection = out.connections[i]
        partners = [connection.partner1, connection.partner2]
        keys = [(p.chain_name, str(p.res_id.seqid), p.res_id.name) for p in partners]
        if not all(key in retained for key in keys):
            if connection.type != gemmi.ConnectionType.MetalC:
                raise ValueError(f"Cannot drop an endpoint of connection {connection.name}")
            del out.connections[i]
            continue
        for partner, key in zip(partners, keys):
            partner.chain_name = retained[key]
    out.setup_entities()
    doc = out.make_mmcif_document()
    doc.write_file(str(DEST))
    print(f"wrote {DEST}")
    print(f"  chain A: {len(chain_a)} residues (protein)")
    print(f"  chain B: {len(chain_b)} residues (BEN)")


if __name__ == "__main__":
    main()
