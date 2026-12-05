# Validation scope

English | [日本語](benchmark.ja.md)

The release candidate completed the short three-system validation below. The production defaults remain three
independent replicas with 50 ns restrained sampling, staged restraint release
and 200 ns unrestrained production. No production-size success is claimed here.

| Check | Result | Scope |
| --- | --- | --- |
| Python tests | 198 passed, 0 skipped, 0 failed | Numerical analysis/report controls, atom-identity and connectivity regressions, and interrupted-resume controls; the final analysis controls also passed with real cpptraj and AmberTools reference outputs |
| Real coordinate engine | cpptraj V6.29.13 in numerical controls; V6.24.0 in all three enzyme cases | Periodic imaging, common fit, RMSD/RMSF/PCA, geometry and native-frame extraction |
| MM/PBSA | PB/GB parser controls and actual enzyme PB calculations | All nine enzyme replicas, 20 native production frames per replica; reported uncertainty is not corrected for frame correlation |
| Three-replica report control | Passed | Separate energy summaries, visible failed result, missing-result rejection |
| HTML display | Light and dark, 1400 px | No horizontal page overflow or browser errors; figures and tables inspected |
| Agent evaluation | Nine replicas and all three systems' analysis, sampling and reports verified | Three enzyme–substrate systems, three independent replicas each, 10 ns production; 1,800 native frames and 36 sampled structures; GAFF2/ABCG2 with a provisional NADP RESP exception; failures and parent interventions retained |

Campaign state verified on 16 November 2026:

| System | Verified native output | Scientific scope |
| --- | --- | --- |
| 2DHC | All three independently minimized/equilibrated replicas completed 10 ns and 200 frames each; RMSD/RMSF/PCA, PB, 12 actual snapshots and HTML/Markdown reports verified | No unresolved delivery requirement for this case; short trajectories do not establish equilibrium convergence or reproduce experimental kinetics |
| 4YMZ | All three independently minimized/equilibrated replicas completed 10 ns and 200 frames each; RMSD/RMSF/PCA, PB, 12 actual snapshots and HTML/Markdown reports verified | Structural adoption uses standard Amber equilibration plus atom/bond/stereochemical checks; the PB endpoint treats two substrates jointly against the intact dimer; NAC is not defined |
| 2HK9 | All three independently minimized/equilibrated replicas completed 10 ns and 200 frames each; RMSD/RMSF/PCA, nine distance/angle observables, PB, 12 actual snapshots and HTML/Markdown reports verified | NADP uses five-conformer PySCF HF/6-31G(d) and two-stage RESP with unresolved ESP-grid sensitivity; four SKM proper-torsion analogies remain unvalidated; NAC is not defined |

Earlier 2DHC trajectories under a superseded charge protocol are preserved
as reference evidence and are not added to the current campaign count. Parent
interventions are recorded separately from an unassisted agent success.

The coordinate controls use designed numerical trajectories, rather than fresh
enzyme MD. Their known geometry checks the calculation and extraction logic.
They do not measure force-field quality, docking accuracy, convergence or NAC
populations in an enzyme. Environment-specific tests require
`MDFLOW_TEST_CPPTRAJ` and `MDFLOW_TEST_MMPBSA_RESULTS`; unavailable tools produce
explicit skips. ParmEd currently warns when using its SciPy NetCDF fallback.

The bare-agent evaluation retains the supplied inputs, exact tool versions,
commands, seeds, independent preparation, native trajectory windows, failures,
parent interventions, extracted structures and report/data correspondence.
Parent-assisted recoveries were required; this is not an unassisted-agent
success. Publication remains subject to review of the final candidate and
explicit approval.
