# Trajectory analysis and reports

English | [日本語](analysis.ja.md)

Use [the analysis reference](../skills/mdflow/analysis.md) to write `analysis.yaml`
from the actual topology and trajectories. The frame windows and atom selections
are explicit; there are no universal NAC thresholds. Fit before RMSF and use
one common PCA basis for replica comparisons. Measure substrate pose after the
protein fit, and count natural NAC occurrence only in unrestrained production.
For periodic inputs, cpptraj repairs bonds across box boundaries before imaging
and fitting. Hydrogen bonds and water bridges use the nearest periodic image.

`analysis.yaml` can also request dihedral angles, distances between group
centers, the shortest of several distances, hydrogen-bond occupancies with water
bridges, water counts around a site, radius of gyration, surface area, contacts,
secondary structure, displacement correlations, and the temperature, density and
energy series of the MD outputs. Averages come with a standard error within each
replica that accounts for correlated frames, and with the mean and standard error
across replicas.

For mechanism studies, `analysis.yaml` can request RMSD clustering of the
frames with a representative frame for each cluster, and the joint distribution
of two observables with the NAC criteria drawn on it. For the NAC it can apply
alternative definitions next to the main one and report the fraction over the
pooled replicas with a block-bootstrap interval, the free energy −RT ln p and
the visits to the NAC. `mdflow sample` can take the cluster representatives,
frames spread over chosen observables or a fixed number of frames from each
replica, and can add the waters closest to a site in each frame.
Visits, autocorrelation and bootstrap blocks stay within continuous segments.
Thermodynamic averages use the union of selected time windows. Each sampled
frame lists its topology in the snapshot manifest.

```bash
mdflow analyze -a analysis.yaml -o analysis
mdflow sample -a analysis -o snapshots --method uniform --count 5 --seed 17
mdflow sample -a analysis -o nac_snapshots --method cluster --count 5 --seed 17 --nac-only
mdflow report -a analysis -o report.html --snapshots snapshots
```

Analysis and sampling use cpptraj and the package's numerical dependencies.
Reporting requires the optional `report` extra. Output paths must not already
exist, to protect existing results. The report shares data with editable Markdown, records failed
or excluded inputs, and preserves source information for each sampled frame.
MM/PBSA is executed separately by `mdflow mmpbsa`; analysis can incorporate its
existing outputs, including the energy terms and the per-residue decomposition,
with explicit method, partition, and entropy information.
The report groups compatible MM/PBSA results by solvent model, energy terms,
receptor and substrate selections, and decomposition. It records unavailable
PCA or clustering results with the reason. If no font covers the replica names,
figures use numbered labels and the report gives the corresponding names.
