"""
settings.py
===========
Central configuration file for the xTB azobenzene screening pipeline.

HOW TO USE
----------
Edit the "USER CONFIGURATION" block below before running any pipeline script.
Every other script imports its paths and constants from here, so you only
need to change things in one place.

Required external programs
--------------------------
- xTB  : https://github.com/grimme-lab/xtb
- xtb4stda / stda : https://github.com/grimme-lab/xtb4stda
- tQMC (git submodule) : https://github.com/koerstz/QMC

Authors
-------
Original pipeline: Schjelde et al. (Sci. Rep. 2025)
Lab adaptations : Armand Bussy, LIED – Université Paris Cité
                  Supervised by Pr. Aurélie Perrier-Pineau
"""

import os
import numpy as np
from typing import Dict, Optional

# =============================================================================
# USER CONFIGURATION  –  edit everything in this block
# =============================================================================

# Absolute path to the root of this repository on your cluster
BASE_PATH = "/path/to/your/project"

# Absolute path to the SQLite database file that will be created
DB_PATH = os.path.join(BASE_PATH, "molecule_data.db")

# SLURM settings
SLURM_USERNAME = "your_username"       # used by squeue to monitor your jobs
SLURM_PARTITION = "your_partition"     # SLURM partition / queue name
QUEUE = SLURM_PARTITION                # alias used throughout the pipeline

# Scratch directory for SLURM jobs  (a unique subfolder per job is created inside)
SLURM_SCRATCH = "/scratch"             # e.g. /scratch or /tmp

# Absolute paths to xTB and sTDA executables
XTB_PATH       = "/path/to/xtb"                        # full path, not alias
XTB4STDA_PATH  = "/path/to/xtb4stda/exe/xtb4stda"
STDA_PATH      = "/path/to/xtb4stda/exe/stda_v1.6.2"

# ORCA executable (only needed for the DFT helper scripts)
ORCA_PATH = "/path/to/orca/orca"

# =============================================================================
# DERIVED PATHS  –  do not edit below unless you restructure the repo
# =============================================================================

# tQMC submodule location
QMC_PATH = os.path.join(BASE_PATH, "tQMC", "QMC")

# Pipeline scripts – no "scripts/" prefix; they live at the repo root
STORAGE_ENERGY_SCRIPT          = os.path.join(BASE_PATH, "electronic_conf_search.py")
TRANSITION_STATE_SCRIPT        = os.path.join(BASE_PATH, "find_ts.py")
ABSORPTION_SCRIPT              = os.path.join(BASE_PATH, "find_max_abs.py")
DFT_GEOMETRY_OPTIMIZATION_SCRIPT = os.path.join(BASE_PATH, "ground_state_search_dft.py")
DFT_TRANSITION_STATE_SCRIPT    = os.path.join(BASE_PATH, "find_ts_dft.py")
DFT_MAX_ABS_SCRIPT             = os.path.join(BASE_PATH, "find_max_abs_dft.py")

# AM1.5G solar spectrum file (shipped with the repo)
AM15G_PATH = os.path.join(BASE_PATH, "am_15g.xls")

# =============================================================================
# SLURM JOB CONFIGURATION
# =============================================================================

#: Maps CLI job-type keywords to the script and SLURM job-name suffix.
#: Used by submit_calculations.py.
JOB_TYPE_CONFIG: Dict[str, Dict[str, Optional[str]]] = {
    # ---- xTB pipeline (three stages) ----
    "storage": {
        "python_script": STORAGE_ENERGY_SCRIPT,
        "job_suffix": "_energy",
    },
    "tbr": {
        "python_script": TRANSITION_STATE_SCRIPT,
        "job_suffix": "_TS",
    },
    "abs": {
        "python_script": ABSORPTION_SCRIPT,
        "job_suffix": "_abs",
    },
    # ---- DFT validation (not yet fully tested) ----
    "storage_dft": {
        "python_script": DFT_GEOMETRY_OPTIMIZATION_SCRIPT,
        "job_suffix": "_energy_dft",
    },
    "tbr_dft": {
        "python_script": DFT_TRANSITION_STATE_SCRIPT,
        "job_suffix": "_ts_dft",
    },
    "abs_dft": {
        "python_script": DFT_MAX_ABS_SCRIPT,
        "job_suffix": "_abs_dft",
    },
}

# SLURM script template for xTB jobs.
# {cpus} is passed as both --cpus-per-task and --tasks-per-node.
# {memory} is a string like "8GB".
SLURM_TEMPLATE = """\
#!/bin/sh
#SBATCH --job-name={job_name}
#SBATCH --cpus-per-task={cpus}
#SBATCH --tasks-per-node={cpus}
#SBATCH --mem={memory}
#SBATCH --ntasks=1
#SBATCH --error={working_dir}/{job_name}.stderr
#SBATCH --output={working_dir}/{job_name}.stdout
#SBATCH --time=1000:00:00
#SBATCH --partition={queue}
#SBATCH --no-requeue

# Create a unique scratch directory for this job
WORKDIR={scratch}/$SLURM_JOB_ID
mkdir -p $WORKDIR
cd $WORKDIR

echo "Job id: $SLURM_JOB_ID"
echo "Working dir: $WORKDIR"

# Make sure Python can find the project modules
export PYTHONPATH={base_path}:$PYTHONPATH

# Run the calculation script
python -u {python_script} {batch_name} {cpus}
"""

# =============================================================================
# xTB REACTION PATH SETTINGS
# =============================================================================

# Written to a path.inp file by find_ts.py before calling xtb --path.
# nrun / npoint / anopt control the number of MD runs, path points,
# and optimisation cycles respectively.
# kpush / kpull / ppull / alp tune the RMSD-biased meta-dynamics.
REACTION_PATH_TEMPLATE = """\
$path
nrun=6
npoint=35
anopt=10
kpush=0.003
kpull=-0.015
ppull=0.05
alp=0.7
$end
$md
 restart=true
$end
"""

# =============================================================================
# PHYSICAL CONSTANTS  (SI units unless noted)
# =============================================================================

AVOGADROS_NUMBER        = 6.02214199e23
SPEED_OF_LIGHT          = 299792458          # m / s
ELECTRON_CHARGE         = 1.60217662e-19     # C
ELECTRON_MASS           = 9.10938e-31        # kg
PERMITTIVITY_OF_VACUUM  = 8.8541878176e-12   # F / m

# Hartree-to-kJ/mol conversion factor
HARTREE_TO_KJMOL = 2625.49962

# =============================================================================
# SPECTRAL BROADENING PARAMETERS
# =============================================================================

# Gaussian broadening width (σ) for simulated UV-Vis spectra.
# Using FWHM = 0.25 eV  →  σ = FWHM / (2√(2 ln 2)) ≈ 0.106 eV
# as in Schjelde et al. (2025).
SIGMA_ELECTRON_VOLT = 0.106

# Convert σ from eV to cm⁻¹  (1 eV = 8065.544 cm⁻¹)
SIGMA_CM = SIGMA_ELECTRON_VOLT * 8065.544

# Pre-factor that converts oscillator strengths into molar extinction
# coefficients (L mol⁻¹ cm⁻¹) when multiplied by the Gaussian envelope.
FACTOR = (
    (AVOGADROS_NUMBER * ELECTRON_CHARGE**2)
    / (np.log(10) * 2 * ELECTRON_MASS * SPEED_OF_LIGHT**2 * PERMITTIVITY_OF_VACUUM)
    * np.sqrt(np.log(2) / np.pi)
    * 1e-1
)

# Wavelength grid for the broadened absorption spectrum (nm).
# Covers 125–525 nm with 593 equally-spaced points.
WAVELENGTH_RANGE = np.linspace(125, 525, 593)
