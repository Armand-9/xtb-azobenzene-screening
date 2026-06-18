# xTB Azobenzene MOST Screening Pipeline

Automated high-throughput screening of **azobenzene photoswitches** for
**Molecular Solar Thermal (MOST)** energy storage, using the semiempirical
tight-binding method [GFN1-xTB](https://github.com/grimme-lab/xtb) and the
simplified time-dependent DFT method [sTDA](https://github.com/grimme-lab/xtb4stda).

> Developed at the **Laboratoire Interdisciplinaire des Énergies de Demain (LIED)**  
> Université Paris Cité  
> Supervised by **Pr. Aurélie Perrier-Pineau**

---

## Background

MOST systems store solar energy as chemical potential in a metastable isomer
and release it on demand as heat.  Three properties must be optimised
simultaneously:

| Descriptor | Symbol | Target |
|---|---|---|
| Storage enthalpy | ΔH_storage | > 0.4 MJ kg⁻¹ |
| Thermal back-reaction barrier | ΔG‡ | > 100 kJ mol⁻¹ |
| Maximum absorption wavelength | λ_max | > 400 nm (visible) |

These are inherently trade-off quantities (Pareto problem) driven by
frontier-orbital gap physics.  This pipeline screens large libraries of
azobenzene derivatives to identify the best candidates.

The methodology follows:

- Schjelde *et al.*, *Sci. Rep.* **2025**, 15, 20750
  (semi-automated xTB/sTDA screening)
- Arpa & Durbeej, *Chem. Methods* **2023**, 3, e202200060
  (sTDA benchmarking for photoswitches)

---

## Pipeline Overview

```
azobenzenes_purs.csv
       │
       ▼
data_preparation.py  (fill → batches in molecule_data.db)
       │
       ▼
submit_calculations.py storage
       │
       ▼  electronic_conf_search.py  [GFN1-xTB opt]
       │  CalculationStage: storage → storage_completed
       │  Outputs: ReactantObject, ProductObject, StorageEnergy
       │
       ▼
submit_calculations.py tbr
       │
       ▼  find_ts.py  [xTB --path meta-dynamics]
       │  CalculationStage: storage_completed → ts_completed
       │  Outputs: TransitionStateObject, BackReactionBarrier
       │
       ▼
submit_calculations.py abs
       │
       ▼  find_max_abs.py  [xtb4stda + stda]
       │  CalculationStage: ts_completed → abs_completed
       │  Outputs: MaxAbsorption*, MaxOscillatorStrength*, SCE
       │
       ▼
extract_info.py  →  energy.res  +  *.xyz
```

---

## Prerequisites

### 1. External programs

| Program | Version tested | Source |
|---|---|---|
| xTB | 6.7.1 | https://github.com/grimme-lab/xtb |
| xtb4stda | — | https://github.com/grimme-lab/xtb4stda |
| stda | 1.6.2 | https://github.com/grimme-lab/xtb4stda |

Place `.param_stda1.xtb` and `.param_stda2.xtb` (from the xTB repo) in your
**home directory** before running sTDA calculations.

### 2. Python environment

```bash
conda env create -f environment.yml
conda activate screening_env
```

### 3. tQMC submodule

```bash
git submodule update --init --recursive
```

---

## Setup

### 1. Clone the repository

```bash
git clone --recurse-submodules https://github.com/<your-username>/xtb-azobenzene-screening.git
cd xtb-azobenzene-screening
```

### 2. Edit `pipeline/settings.py`

Open `pipeline/settings.py` and fill in the **USER CONFIGURATION** block:

```python
BASE_PATH      = "/path/to/your/project"
SLURM_USERNAME = "your_username"
SLURM_PARTITION= "your_partition"
SLURM_SCRATCH  = "/scratch"
XTB_PATH       = "/path/to/xtb"
XTB4STDA_PATH  = "/path/to/xtb4stda"
STDA_PATH      = "/path/to/stda"
```

### 3. Prepare your molecule CSV

The CSV must have four columns:

| comp_name | smiles | charge | multiplicity |
|---|---|---|---|
| azo_abc123 | C1=CC=C(...)N=N... | 0 | 1 |

### 4. Initialise the database

```bash
cd pipeline
python data_preparation.py create
python data_preparation.py fill your_molecules.csv
```

You will be prompted for a batch size (e.g. 20) and a short description.

---

## Running the Pipeline

```bash
# Stage 1 – ground-state conformer search
python submit_calculations.py storage

# Stage 2 – transition-state search
python submit_calculations.py tbr

# Stage 3 – excited-state absorption + SCE
python submit_calculations.py abs
```

Monitor progress at any time:

```bash
python data_preparation.py status
```

Export final results:

```bash
python extract_info.py
```

---

## Repository Structure

```
xtb-azobenzene-screening/
├── pipeline/
│   ├── settings.py                # Central configuration (edit this first)
│   ├── db_utils.py                # SQLite I/O
│   ├── data_preparation.py        # Database admin CLI
│   ├── generate_input.py          # Build a small test CSV
│   ├── submit_calculations.py     # SLURM job submission
│   ├── electronic_conf_search.py  # Stage 1: GFN1-xTB conformer search
│   ├── find_ts.py                 # Stage 2: reaction-path TS search
│   ├── find_max_abs.py            # Stage 3: sTDA absorption
│   ├── calc_sce.py                # Solar Conversion Efficiency
│   ├── extract_info.py            # Export XYZ + energy table
│   └── utils.py                   # Shared utility functions
├── io_helpers/
│   ├── io_xtb.py                  # xTB I/O helpers
│   ├── io_gaussian.py             # Gaussian 16 I/O helpers
│   ├── io_orca.py                 # ORCA I/O helpers
│   └── ...
├── tQMC/                          # Git submodule (Mads Koerstz)
├── am_15g.xls                     # AM1.5G solar spectrum
├── environment.yml
├── .gitignore
└── README.md
```

---

## Acknowledgements

- The **QMC package** (tQMC submodule) was originally developed by
  [Mads Koerstz](https://github.com/koerstz/QMC).  It provides the
  `QMMol` / `QMConf` molecule objects used throughout the pipeline.

- The **xTB** program and **sTDA** code are developed by the
  [Grimme group](https://github.com/grimme-lab).

- This work was carried out at **LIED, Université Paris Cité** under the
  supervision of **Pr. Aurélie Perrier-Pineau**, as part of an M1 internship
  project on computational screening for MOST energy storage.

---

## Licence

MIT License.  See [LICENSE](LICENSE) for details.
