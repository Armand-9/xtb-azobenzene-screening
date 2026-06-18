"""
extract_info.py
===============
Post-pipeline utility to export final results.

For every molecule that has completed the full pipeline
(CalculationStage = 'abs_completed') this script:
1. Writes reactant, product, and (if available) transition-state XYZ files.
2. Writes an 'energy.res' tab-separated text file with:
     HashedName | StorageEnergy (kJ/mol) | BackReactionBarrier (kJ/mol)
        | MaxAbsorptionReactant (nm) | SolarConversionEfficiency (%)

Usage
-----
    python extract_info.py

Important
---------
CalculationStage changes depending on how far the pipeline ran:
  - After storage only:     'storage_completed'
  - After TS search:        'ts_completed'
  - After absorption/SCE:  'abs_completed'   ← default filter used here

Always check the current pipeline state with:
    python data_preparation.py status

Then edit the FILTER_STAGE variable below if you want to export an
earlier stage.
"""

import os
import sys

sys.path.append(os.path.dirname(os.path.realpath(__file__)))

from db_utils import retrieve_data
from settings import HARTREE_TO_KJMOL, QMC_PATH

sys.path.append(QMC_PATH)
# QMConf / QMMol imported implicitly via pickle deserialisation
from tQMC.QMC.qmmol import QMMol    # noqa: F401
from tQMC.QMC.qmconf import QMConf  # noqa: F401


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# Change this to 'storage_completed' or 'ts_completed' if you want to
# export results from an earlier stage.
FILTER_STAGE = "abs_completed"

OUTPUT_FILE  = "energy.res"


# ---------------------------------------------------------------------------
# Main export
# ---------------------------------------------------------------------------

filters = {"CalculationStage": FILTER_STAGE}
df      = retrieve_data(filters, db_table="MoleculeData")

if df is None or df.empty:
    print(
        f"No molecules found at stage '{FILTER_STAGE}'.\n"
        "Run 'python data_preparation.py status' to check the current state."
    )
    sys.exit(0)

print(f"Exporting {len(df)} molecule(s) at stage '{FILTER_STAGE}' …")

# ---------------------------------------------------------------------------
# Write XYZ files
# ---------------------------------------------------------------------------

for _, row in df.iterrows():
    reactant = row.get("ReactantObject")
    product  = row.get("ProductObject")
    ts       = row.get("TransitionStateObject")

    if reactant is not None:
        reactant.write_xyz(to_file=True)
    if product is not None:
        product.write_xyz(to_file=True)
    if ts is not None:
        ts.write_xyz(to_file=True)

# ---------------------------------------------------------------------------
# Write energy table
# ---------------------------------------------------------------------------

with open(OUTPUT_FILE, "w") as f:
    f.write(
        "HashedName\t"
        "StorageEnergy(kJ/mol)\t"
        "BackReactionBarrier(kJ/mol)\t"
        "MaxAbsorptionReactant(nm)\t"
        "SolarConversionEfficiency(%)\n"
    )

    for _, row in df.iterrows():
        name    = row["HashedName"]

        # StorageEnergy is stored in Hartree → convert to kJ/mol
        storage = row.get("StorageEnergy")
        if storage is not None:
            storage = storage * HARTREE_TO_KJMOL

        # BackReactionBarrier is stored in kJ/mol already
        barrier = row.get("BackReactionBarrier")

        # λ_max in nm (reactant / E-isomer)
        lmax    = row.get("MaxAbsorptionReactant")

        # SCE in %
        sce     = row.get("SolarConversionEfficiency")

        f.write(f"{name}\t{storage}\t{barrier}\t{lmax}\t{sce}\n")

print(f"Written: {OUTPUT_FILE}  ({len(df)} rows)")
print("XYZ files written to the current directory.")
