# Restraint recipes by reaction type (what to restrain, what to only measure)

Restraints in mdflow are a **sampling aid**: they keep a substrate in a reaction-ready
region long enough to collect starting structures for reaction-path calculations.
They are not a definition of reactivity, and the published near-attack-conformation
(NAC) criteria are **classification thresholds** for MD frames, not targets to pin the
system at.

- The restrained stages (`rest_pr`, `pre_pr`) generate candidate structures. The fraction of
  restrained frames that satisfy a criterion is a biased diagnostic, never a NAC fraction.
- NAC fractions come from the **unrestrained** production stage, counting frames that satisfy
  all conditions (distance **and** angle) at the same time, with the autocorrelation of the
  indicator in the error estimate. Zero frames means "not observed", not probability zero.
- A flat-bottom wall has no force inside its window, so inside the window the relative
  probabilities are those of the unrestrained system; the wall changes how often the
  system is in the window and the dynamics. A wall placed at a classification cut-off is a
  defensible way to prepare starting structures; it is an operational choice, not an
  optimum, and the literature does not calibrate the force constants.
- Different atoms and species have different criteria. Do not carry a threshold from one
  element pair or electrophile to another.

## Recipes

| reaction | restrain | leave free (measure afterwards) |
|---|---|---|
| nucleophilic addition to a carbonyl carbon (acyl transfer, Claisen condensation, protease/esterase attack) | forming Nu···C distance (a heavy-atom contact about 3.2–3.5 Å) and the Bürgi–Dunitz angle Nu–C=O | attack face, lateral displacement (Flippin–Lodge), oxyanion-hole contacts |
| SN2-like transfer (SAM methyl transfer, in-line phosphoryl transfer) | forming Nu···C (or Nu···P) distance and the in-line angle Nu–C–LG (Nu–P–LG), flat-bottom 150–180° | the transition-state bond lengths (do not impose 1.9–2.2 Å on a reactant-state force field) |
| proton transfer (general base or acid) | D–H and H···acceptor **distances only** | the D–H···A angle, the acceptor-side direction (syn/anti lone pair, ring-plane orientation) |
| hydride transfer | donor···acceptor heavy-atom distance and the H···C distance | the C–H···C angle |
| concerted pericyclic Claisen (chorismate mutase) | forming C–C distance only | the orbital angles of the full published NAC, ring folding (chair/boat) |
| attack on an aromatic ring (Friedel–Crafts-type prenylation) | distance to the **attacked carbon** (not the ring centroid) and, where used, the angle between the attack vector and the ring normal | the leaving-group angle, allyl dihedrals |
| decarboxylation | forming distance if a new bond is made; the perpendicular alignment of the scissile bond with the π system is measured as a dihedral | an "anti" CO₂ orientation (unverified) |

Examples of published classification criteria, each the criterion of its own system and
not a default: in acetylated PksD, the same candidate water must satisfy
O···acetyl C1 ≤ 3.2 Å, O–C1–carbonyl O = 100–110°, and
His201 Nε2···water H ≤ 3 Å together (Fage 2025, PDF p. 6, journal p. 149,
doi 10.1021/jacsau.4c00837). This describes deacylation of the acetylated
Ser99 intermediate, not initial substrate attack. Other system-specific examples
are an SN2 methyl transfer O···C < 3.2 Å with
S–C–O > 165° (Lau & Bruice 1998, doi 10.1021/ja9827447); a phosphodiester in-line attack
O···P ≤ 3.25 Å with an in-line angle ≥ 150° (Torres & Bruice 2000, doi 10.1021/ja993094p);
a chorismate mutase NAC with C···C ≤ 3.7 Å and both orbital angles within 20° of their
transition-state values (Hur & Bruice 2003, doi 10.1073/pnas.1534873100); an aromatic
attack distance < 4.0 Å with the attack vector within 30° of the ring normal (Liu 2025,
doi 10.1021/acscatal.4c06489). The Bürgi–Dunitz angle itself is about 107° in small-molecule
crystals (Bürgi, Dunitz & Shefter 1973, doi 10.1021/ja00796a058) but about 89° in surveys
of enzyme complexes (serine proteases: Radisky & Koshland 2002, doi 10.1073/pnas.112332899;
asparaginases: Gilski 2026, doi 10.1107/S2052252525010826), so a window narrowed to the
small-molecule value can exclude geometries that enzymes actually adopt.

## Why the proton and the heavy atoms are treated differently

A proton is a bonded particle with a short bond; its "NAC" is essentially a hydrogen bond
plus a donor–acceptor distance, and classical MD cannot represent proton delocalisation or
tunnelling. Heavy-atom transfers (C, N, O, P, S) make a bond between atoms of van der Waals
size, so a contact-distance scale (the sum of van der Waals radii: C···C 3.4, C···O 3.2,
C···N 3.25, O···P 3.3 Å; Bondi 1964, Mantina 2009) and a directional criterion apply. Those sums
are reference scales, not NAC cut-offs.

## Aromatic rings and stacking

Describe a ring contact by the distance to the ring centre, the height above the ring plane,
the lateral offset and the angle between planes; interaction-detection tools (PLIP, ProLIF,
Arpeggio, BINANA) use different cut-offs, and these are classification rules, not energy
boundaries. For a reaction at a ring atom, use that atom, not the centroid.

AMBER notes: a distance to a ring centre is a restraint on two atom groups (negative `iat`
with `igr` lists; the point is the mass-weighted centre, which differs slightly from the
arithmetic centroid). `sander` also documents plane–point and plane–plane restraints, but
their vector starts at the centre of the plane atoms, not at the attacked atom, so they do
not reproduce an "attack vector against the ring normal" angle, and support in `pmemd.cuda`
should be tested before use. A torsion window that crosses ±180° must be written as one
contiguous range of angles; angles and torsions are undefined for collinear atoms, so keep
the window off the exact end point. Force constants follow AMBER (`U = k·Δ²`, no ½; degrees
for boundaries, rad⁻² for the constant); PLUMED and Colvars use other conventions.
