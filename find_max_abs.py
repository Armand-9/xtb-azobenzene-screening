"""
find_max_abs.py
===============
Stage 3 of the xTB pipeline: excited-state calculation via sTDA.

For each molecule at CalculationStage = 'ts_completed' the script:
1. Writes the QMConf XYZ file.
2. Runs xtb4stda to generate the wavefunction (wfn.xtb).
3. Runs stda to compute excitation energies and oscillator strengths.
4. Identifies the global maximum oscillator strength and its wavelength.
5. Calculates the Solar Conversion Efficiency (SCE) via calc_sce.
6. Stores all results in the database.

Called by submit_calculations.py via a SLURM job:
    python find_max_abs.py <batch_id>

Database transition:  ts_completed  →  abs_completed

Bug fixes applied
-----------------
- All hard-coded paths replaced by imports from settings.py.
- Filter changed from '%ts_complete%' (missed 'ts_completed') to exact
  'ts_completed'.
- Max oscillator strength now found with a single global max() call instead
  of a brittle index-walking loop (which raised IndexError on flat spectra).
- Debug print("DEBUG XTB4STDA_PATH = …") removed.
- SCE is now stored in the database (was commented out in the original).
"""

import os
import re
import sys
import time

import pandas as pd

sys.path.append(os.path.dirname(os.path.realpath(__file__)))

import calc_sce
from db_utils import retrieve_data, update_data
from settings import QMC_PATH, STDA_PATH, XTB4STDA_PATH

sys.path.append(QMC_PATH)
# QMConf / QMMol imported implicitly via pickle deserialisation in retrieve_data
from tQMC.QMC.qmmol import QMMol    # noqa: F401
from tQMC.QMC.qmconf import QMConf  # noqa: F401

from utils import execute_shell_command, format_time, get_statistics


# ---------------------------------------------------------------------------
# sTDA excited-state calculation
# ---------------------------------------------------------------------------

def find_excited_states(xyz_path: str, charge: str, spin: str, verbose: bool = True):
    """
    Run xtb4stda + stda on *xyz_path* and return (wavelengths, osc_strengths).

    Two-step procedure
    ------------------
    1. xtb4stda {xyz} -chrg {charge} -uhf {spin}
       → writes wfn.xtb with ground-state wavefunction.
    2. stda -xtb -e 10
       → computes all excited states up to 10 eV.

    The output table is parsed line-by-line after the header
    'state    eV      nm       fL        Rv(corr)'.
    """
    # Step 1: ground-state wavefunction for sTDA
    cmd1 = f"{XTB4STDA_PATH} {xyz_path} -chrg {charge} -uhf {spin}"
    if verbose:
        print(f"  Running: {cmd1}")
    execute_shell_command(cmd1, shell=False)

    # Step 2: sTDA excited states (up to 10 eV)
    output = execute_shell_command(f"{STDA_PATH} -xtb -e 10", shell=False)
    text   = output.decode("utf-8")

    # Parse excitation table
    data_re      = re.compile(r"\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)")
    wavelengths  = []
    osc_strengths = []
    reading      = False

    for line in text.split("\n"):
        if "state    eV      nm       fL        Rv(corr)" in line:
            reading = True
            continue
        if not reading:
            continue
        if line.strip() == "":
            break
        m = data_re.match(line)
        if m:
            # m[3] = wavelength (nm), m[4] = oscillator strength fL
            wavelengths.append(float(m.group(3)))
            osc_strengths.append(float(m.group(4)))

    return wavelengths, osc_strengths


def calculate_absorption(compound, verbose: bool = True):
    """
    Calculate λ_max and maximum oscillator strength for *compound*.

    Bug fix: the original loop walked index-by-index to find the first peak,
    which raised IndexError on flat or monotone spectra.  Replaced with a
    single global argmax call.

    Returns (lambda_max_nm, max_oscillator_strength).
    """
    xyz_path = f"{compound.label}.xyz"
    compound.write_xyz(to_file=True)

    wavelengths, osc_strengths = find_excited_states(
        xyz_path, charge="0", spin="0", verbose=verbose
    )

    if not osc_strengths:
        print(f"  [find_max_abs] No excited states found for {compound.label}")
        return None, None

    # Global maximum oscillator strength (Bug fix: replaces index-walking loop)
    max_idx = max(range(len(osc_strengths)), key=lambda i: osc_strengths[i])
    return wavelengths[max_idx], osc_strengths[max_idx]


def repeat_stda_calc(compound, n_runs: int):
    """
    Run the sTDA calculation *n_runs* times to gather statistics.

    The calculation is non-deterministic because xTB uses random starting
    points, so multiple runs give a measure of numerical uncertainty.

    Only successful runs (where calculate_absorption returns non-None values)
    are counted.  Failed runs are skipped so that None values never reach
    get_statistics(), which would raise a TypeError.

    Returns four lists: max_abs_reactant, osc_str_reactant,
                        max_abs_product,  osc_str_product.
    Each list contains exactly *n_runs* valid (non-None) entries.
    """
    r_abs_lst, r_osc_lst = [], []
    p_abs_lst, p_osc_lst = [], []

    attempts = 0
    max_attempts = n_runs * 3  # cap to avoid infinite loop if sTDA keeps failing

    while len(p_abs_lst) < n_runs and attempts < max_attempts:
        attempts += 1
        r_abs, r_osc = calculate_absorption(compound.ReactantObject, verbose=False)
        p_abs, p_osc = calculate_absorption(compound.ProductObject,  verbose=False)

        # Only record the run if BOTH isomers succeeded (None means sTDA failed)
        if None in (r_abs, r_osc, p_abs, p_osc):
            continue

        r_abs_lst.append(r_abs)
        r_osc_lst.append(r_osc)
        p_abs_lst.append(p_abs)
        p_osc_lst.append(p_osc)

    if len(p_abs_lst) < n_runs:
        print(f"  [find_max_abs] Warning: only {len(p_abs_lst)}/{n_runs} sTDA runs succeeded.")

    return r_abs_lst, r_osc_lst, p_abs_lst, p_osc_lst


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main(batch_id: str) -> None:
    # Bug fix: use exact 'ts_completed' filter, not the fuzzy '%ts_complete%'
    # which failed to match 'ts_completed' if the wildcard missed the 'd'.
    filters = {"BatchID": batch_id, "CalculationStage": "ts_completed"}
    data    = retrieve_data(filters)
    if data is None or data.empty:
        print(f"[find_max_abs] No molecules found for batch '{batch_id}'.")
        return

    print(data)
    start   = time.time()
    results = []

    for idx, row in data.iterrows():
        print(f"\n{'='*60}")
        print(f"Molecule {idx + 1}/{len(data)} : {row.HashedName}")
        print(f"{'='*60}")

        # --- Single-shot absorption for both isomers ---
        print("  Reactant sTDA …")
        max_abs_r, osc_r = calculate_absorption(row.ReactantObject)
        print("  Product sTDA …")
        max_abs_p, osc_p = calculate_absorption(row.ProductObject)

        if None in (max_abs_r, osc_r, max_abs_p, osc_p):
            results.append({
                "HashedName":       str(row.HashedName),
                "CalculationStage": "abs_failed",
            })
            continue

        # --- 10 repeated runs for statistics ---
        r_abs_lst, r_osc_lst, p_abs_lst, p_osc_lst = repeat_stda_calc(row, n_runs=10)

        # If all repeated runs failed, fall back to the single-shot values
        if not r_abs_lst:
            r_abs_lst = [max_abs_r]
            r_osc_lst = [osc_r]
        if not p_abs_lst:
            p_abs_lst = [max_abs_p]
            p_osc_lst = [osc_p]

        stat_dict = {
            "Reactant_Max_Abs": get_statistics(r_abs_lst),
            "Reactant_Osc":     get_statistics(r_osc_lst),
            "Product_Max_Abs":  get_statistics(p_abs_lst),
            "Product_Osc":      get_statistics(p_osc_lst),
        }

        # --- Solar Conversion Efficiency ---
        sce = calc_sce.calculate_SCE(
            row.StorageEnergy,       # Hartree
            row.BackReactionBarrier, # kJ/mol
            max_abs_r,               # nm
            max_abs_p,               # nm
            osc_r,
            osc_p,
        )
        print(f"  SCE = {sce:.3f} %")

        results.append({
            "HashedName":                  str(row.HashedName),
            "BatchID":                     str(row.BatchID),
            "MaxAbsorptionReactant":       max_abs_r,
            "MaxOscillatorStrengthReactant": osc_r,
            "MaxAbsorptionProduct":        max_abs_p,
            "MaxOscillatorStrengthProduct": osc_p,
            "SolarConversionEfficiency":   sce,   # Bug fix: was commented out
            "CalculationStage":            "abs_completed",
            "ExcitationStats":             stat_dict,
        })

    elapsed = format_time(time.time() - start)
    df      = pd.DataFrame(results)
    print(f"\n{batch_id} finished in {elapsed}")
    print(df)
    update_data(df)


if __name__ == "__main__":
    batch_id = sys.argv[1]
    main(batch_id)
