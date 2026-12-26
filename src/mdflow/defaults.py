"""Single source of truth for all mdflow default constants.

Any threshold or default referenced from docs / skills / templates must trace
back to this file. Do not duplicate constants elsewhere.
"""
from __future__ import annotations

# --- topology / a_top stage ----------------------------------------------------
DEFAULT_FORCEFIELD = {
    "protein": "ff19SB",
    "water": "opc",
    "general": "gaff2",
    "custom_prep": [],          # extra .prep files (e.g. ATP.prep)
    "custom_frcmod": [],        # extra .frcmod files (e.g. frcmod.phos)
    "extra_atom_types": [],     # leap addAtomTypes lines, e.g. ['"O3" "O" "sp3"']
    "ions_frcmod": "frcmod.ionslm_126_opc",
    "water_frcmod": "frcmod.opc",
    "water_box": "OPCBOX",
}

DEFAULT_SOLVENT = {
    "buffer_A": 10.0,           # solvateBox padding (Å)
    "ion_concentration": 0.15,  # M
    "ion_pos": "Na+",
    "ion_neg": "Cl-",
}

DEFAULT_SOLVENT_RESNAMES = (
    "WAT", "HOH", "SOL", "TIP", "TIP3", "TIP3P", "H2O",
    "NA", "CL", "Na+", "Cl-", "K", "K+",
    # other monovalent salt; divalent ions are often part of the protein and stay solute
    "LI", "Li+", "RB", "Rb+", "CS", "Cs+", "F", "F-", "BR", "Br-", "IOD", "I-",
)

# `solvent.ion_pos` / `ion_neg`, without the sign and in upper case (also the name
# in the messages): charge, and the residue and atom name of the LEaP unit
SALT_IONS = {
    "NA": (1, "Na+", "Na+"), "K": (1, "K+", "K+"), "LI": (1, "LI", "LI"),
    "RB": (1, "RB", "RB"), "CS": (1, "CS", "CS"),
    "CL": (-1, "Cl-", "Cl-"), "BR": (-1, "BR", "BR"), "F": (-1, "F", "F"),
    "IOD": (-1, "IOD", "I"),
}

# mol/L of water at 25 C: 997.05 g/L over 18.0153 g/mol
WATER_MOLARITY = 55.34
# least distance of an added ion from the solute and from other ions, as in GROMACS genion
ION_SEPARATION_A = 6.0

# --- replicas -------------------------------------------------------------------
# Independent minimize/equilibrate/.../production runs from one topology, in
# repNN/.
DEFAULT_REPLICAS = 3

# --- minimization / b_min ------------------------------------------------------
DEFAULT_MIN = {
    # 500 cycles each: enough to remove clashes before the restrained heat-up;
    # convergence is not needed
    "stage1": {  # solvent only (ibelly)
        "maxcyc": 500, "ncyc": 100, "nstlim": 200,
        "ibelly": 1, "bellymask": ":WAT,Na+,Cl-",
        "ntpr": 20, "ntwr": 2000,
    },
    "stage2": {  # full
        "maxcyc": 500, "ncyc": 100, "nstlim": 200,
        "ntpr": 20, "ntwr": 2000,
    },
}

# --- equilibration / c_eq ------------------------------------------------------
# Default recipe: NVT 200 ps + NPT 800 ps with restraint weights 10→0.1 kcal/mol/Å².
# The box changes fastest in the first 10 ps of NPT. They are a stage of their own, because
# pmemd on a GPU can stop if a box edge shrinks by several per cent in one run (cut: 10).
# Override either lengths or weights via system.yaml; the two lists must satisfy len(weights) == 1 + len(npt_steps).
DEFAULT_EQUIL = {
    "dt": 0.002,
    "temp_init": 100.0,
    "temp_final": 300.0,
    "nvt_steps": 100000,                                            # 200 ps
    "npt_steps": [5000, 95000, 50000, 50000, 50000, 50000, 50000, 50000],
    "restraint_weights": [10.0, 10.0, 10.0, 5.0, 2.0, 1.0, 0.5, 0.2, 0.1],
    "restraint_mask_template": ":1-{n_solute_residues} & !@H=",
    "keep_trajectories": True,      # kept for inspection and acceptance checks
    "ntpr": 50000, "ntwx": 5000, "ntwr": 50000,     # ntwx 5000: ~100 frames over the default 1 ns
    "cut": 10.0, "gamma_ln": 2.0, "barostat": 2,
}

# --- equilibration gate (c_eq/gate.json) ------------------------------------------
# Checked before rest_pr/pre_pr/production; a failure stops the run. Change the
# bounds under md.gate, or turn the gate off with md.gate.enabled: false.
DEFAULT_GATE = {
    "enabled": True,
    "temp_tol_K": 15.0,         # last instantaneous T of the final stage vs temp_final
    "ca_rmsd_max_A": 2.0,       # solute CA, final eq structure vs b_min/min2.rst7
    "charge_tol": 0.001,        # |net charge|
    "min_frames": 50,           # frames kept over the NPT stages
}

# --- rest_pr / d_rest_pr --------------------------------------------------------
# NPT at full restraint strength, no positional restraints: relaxation inside the
# restrained basin and sampling for barrier calculations. 50 ns in 5 ns segments,
# 10 ps frames. Skipped when no restraints are configured.
DEFAULT_REST_PR = {
    "enabled": True,
    "dt": 0.002,
    "total_steps": 25000000,
    "split_segments": 10,
    "ntpr": 5000, "ntwx": 5000, "ntwr": 500000,
    "cut": 10.0, "gamma_ln": 2.0, "barostat": 2,
    "temp": None,               # None = equilibrate.temp_final
    "tol": 0.000001, "dsum_tol": 0.000001,
}

# --- pre_pr / e_pre_pr ----------------------------------------------------------
# Release ladder before the unrestrained production: one rung per scale factor,
# each multiplying every rk2/rk3 of the restraints (relative, so restraints of
# different strength keep their ratio). 7 x 715000 steps ~ 10 ns.
DEFAULT_PRE_PR = {
    "enabled": True,
    "scale": [1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01],
    "steps_per_rung": 715000,
    "dt": 0.002,
    "ntpr": 5000, "ntwx": 5000, "ntwr": 500000,
    "cut": 10.0, "gamma_ln": 2.0, "barostat": 2,
    "temp": None,               # None = equilibrate.temp_final
    "tol": 0.000001, "dsum_tol": 0.000001,
}

# --- production / f_pr -----------------------------------------------------------
# Unrestrained NPT, 200 ns in 10 ns segments,
# chained md1 → md2 → … → mdN and resumable after a walltime kill.
DEFAULT_PROD = {
    "dt": 0.002,
    "total_steps": 100000000,
    "split_segments": 20,
    "restraints": False,        # True keeps the configured restraints on in production
    "ntpr": 25000, "ntwx": 25000, "ntwr": 500000,
    "cut": 10.0, "gamma_ln": 2.0, "barostat": 2,
    "temp": None,               # None = equilibrate.temp_final
    # tighter SHAKE / PME tolerances than AMBER stock for paper-grade runs.
    "tol": 0.000001, "dsum_tol": 0.000001,
}

# --- OpenMM engine (md.engine: openmm) -------------------------------------------
# Runs the same rendered .in files with OpenMM (mdflow.openmm_engine). The PME
# tolerance is OpenMM's relative force error, not AMBER's dsum_tol; 5e-4 is
# OpenMM's default and the only value cuPotential accepts.
DEFAULT_OPENMM = {
    "platform": "auto",         # auto (CUDA > OpenCL > CPU) | CUDA | OpenCL | CPU | Reference
    "precision": "mixed",       # single | mixed | double (CUDA/OpenCL only)
    "nonbonded": "openmm",      # openmm | cupotential (NVIDIA nv-openmm-plugin, CUDA only)
    "ewald_error_tolerance": 0.0005,
    "device_index": None,       # GPU DeviceIndex; None = the platform's choice
}

# --- MM/PBSA / g_mmpbsa --------------------------------------------------------
DEFAULT_MMPBSA = {
    "method": "gb",             # gb | pb
    # every frame of the production trajectory;
    # endframe None = the last frame actually written
    "startframe": 1,
    "endframe": None,
    "interval": 1,
    "igb": 8,                   # GB-Neck2 (paired with mbondi3 radii)
    "saltcon": 0.15,
    "radii": "mbondi3",
    "strip_mask": ":WAT,Na+,Cl-",
    "decomp": [2, 4],           # 2: per-residue, 4: pairwise
    "verbose": 1,
    "keep_files": 0,
    # used when method is pb; istrng is taken from saltcon (M)
    "pb": {"indi": 1.0, "exdi": 80.0, "radiopt": 0, "inp": 2, "scale": 2.0,
           "fillratio": 4.0, "linit": 1000, "radii": "mbondi"},
}

# GB model (igb) and the radii recommended for it (Amber 2024 manual, table 4.1); none for GBNSR6 (66)
GB_RADII = {1: "mbondi", 2: "mbondi2", 5: "mbondi2", 7: "bondi", 8: "mbondi3", 66: None}

# --- HPC defaults --------------------------------------------------------------
DEFAULT_HPC = {
    "site": "local",
    "queue": None,
    "walltime": "08:00:00",
    "ngpus": 1,
    "ncpus": 16,
    "scheduler": "pbs",         # pbs (PBS Pro) | torque | uge | slurm | local
    "modules": [],
    "conda_env": "mdflow",
    "amber_sh": None,           # absolute path to AmberTools' amber.sh
    "pmemd_sh": None,           # absolute path to pmemd's amber.sh (AMBER ≥ 24 ships pmemd separately)
    "site_file": None,          # absolute path to a user-supplied site profile YAML
}
