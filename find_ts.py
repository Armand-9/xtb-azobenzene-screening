"""
find_ts.py
==========
Stage 2 of the xTB pipeline: transition-state search.

For each molecule that completed Stage 1 (CalculationStage = 'storage_completed')
the script:
1. Writes the reactant and product XYZ files.
2. Calls xTB with the --path (RMSD-biased meta-dynamics) algorithm to find
   the minimum-energy path and extract the transition-state geometry.
3. Parses the backward barrier (kcal/mol) and converts to kJ/mol.
4. Stores the TS QMConf object and BackReactionBarrier in the database.

Called by submit_calculations.py via a SLURM job:
    python find_ts.py <batch_id>

Database transition:  storage_completed  →  ts_completed  (or 'ts_failed')

Bug fixes applied
-----------------
- 'from turtle import forward' removed (unused import that pollutes the namespace).
- reaction_matches[-1] was mistakenly applied to the *pattern string* instead
  of the *match list* in the original code.  Fixed to use reaction_matches[-1].
- XTB_PATH now comes from settings.py (the 'xtb' alias is invisible to subprocess).
- 'TransistionStateStats' column name typo corrected to 'TransitionStateStats'.
"""

import os
import re
import sys
import time

import pandas as pd

sys.path.append(os.path.dirname(os.path.realpath(__file__)))

from db_utils import retrieve_data, update_data
from settings import QMC_PATH, REACTION_PATH_TEMPLATE, XTB_PATH

sys.path.append(QMC_PATH)
from tQMC.QMC.qmmol import QMMol
from tQMC.QMC.qmconf import QMConf

from utils import execute_shell_command, format_time, get_total_energy_xtb


# ---------------------------------------------------------------------------
# Output parsers
# ---------------------------------------------------------------------------

def get_tbr_reaction_path_search(output: bytes):
    """
    Parse the xTB --path output to extract:
    - backward barrier  (kcal/mol)  → ΔG‡ for the Z → E back-reaction
    - forward  barrier  (kcal/mol)
    - reaction energy   (kcal/mol)

    The xTB path algorithm runs several meta-dynamics rounds (nrun) and
    prints a summary for each round.  We always use the *last* reported
    value, which corresponds to the best path found.

    Bug fix: the original code applied list-indexing [-1] to the regex
    *pattern string* instead of the *match list* for reaction_energy.
    Fixed here by indexing reaction_matches[-1].

    Returns (tbr, forward_barrier, reaction_energy) in kcal/mol, or None
    for any value not found.
    """
    text = output.decode("utf-8")

    tbr_matches      = re.findall(r"backward barrier \(kcal\)  :\s*([\d\.]+)", text)
    forward_matches  = re.findall(r"forward  barrier \(kcal\)  :\s*([\d\.]+)", text)
    reaction_matches = re.findall(r"reaction energy \(kcal\)  :\s*([\d\.]+)", text)

    tbr             = float(tbr_matches[-1])      if tbr_matches      else None
    forward_barrier = float(forward_matches[-1])  if forward_matches  else None
    reaction_energy = float(reaction_matches[-1]) if reaction_matches else None  # Bug fix

    return tbr, forward_barrier, reaction_energy


# ---------------------------------------------------------------------------
# Transition-state finder
# ---------------------------------------------------------------------------

def find_transition_state(reactant, product, ts_name: str):
    """
    Run xTB --path to locate the transition state between *reactant* and
    *product* QMConf objects.

    Parameters
    ----------
    reactant, product : QMConf objects (with .write_xyz() method).
    ts_name           : label for the TS QMConf.

    Returns
    -------
    (ts_object, tbr_kcal, info_dict) or (None, None, None) on failure.
    tbr_kcal is the raw backward barrier in **kcal/mol** as reported by xTB.
    The caller (main) is responsible for converting to kJ/mol via × 4.184.
    """
    # Write XYZ inputs
    reactant_xyz = f"{reactant.label}.xyz"
    product_xyz  = f"{product.label}.xyz"
    try:
        reactant.write_xyz(to_file=True)
        product.write_xyz(to_file=True)
    except Exception as exc:
        print(f"[find_ts] Error writing XYZ files: {exc}")
        return None, None, None

    # Call xTB --path using the full executable path (not the shell alias)
    cmd = (
        f"{XTB_PATH} {reactant_xyz} "
        f"--path {product_xyz} "
        f"--input path.inp "
        f"--gfn 1"
    )
    print(f"[find_ts] Running path search for {reactant.label} …")

    output = None
    try:
        output = execute_shell_command(cmd, shell=False, timeout=2000)
    except TimeoutError:
        print("[find_ts] Reaction path search timed out.")
    except Exception as exc:
        print(f"[find_ts] Unexpected error: {exc}")

    if not output:
        return None, None, None

    # Parse backward barrier
    tbr_kcal, fwd_kcal, rxn_kcal = get_tbr_reaction_path_search(output)
    if tbr_kcal is None:
        print("[find_ts] Could not parse backward barrier.")
        return None, None, None

    # Build TS object from the xTB-generated path TS file
    try:
        ts_obj = QMConf("xtbpath_ts.xyz", fmt="xyz", label=ts_name)
        ts_obj.results["energy"] = get_total_energy_xtb(output)
    except Exception as exc:
        print(f"[find_ts] Error creating TS object: {exc}")
        return None, None, None

    # kJ/mol conversion (1 kcal = 4.184 kJ)
    info_dict = {
        "forward_barrier_kJ":  (fwd_kcal or 0.0) * 4.184,
        "reaction_energy_kJ":  (rxn_kcal or 0.0) * 4.184,
    }

    return ts_obj, tbr_kcal, info_dict


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main(batch_id: str, path_settings: str) -> None:
    filters = {"BatchID": batch_id, "CalculationStage": "storage_completed"}
    data    = retrieve_data(filters)
    if data is None or data.empty:
        print(f"[find_ts] No molecules found for batch '{batch_id}'.")
        return

    print(data)
    start = time.time()

    # Write the xTB path.inp control file once per batch
    with open("path.inp", "w") as f:
        f.write(path_settings)

    results = []
    for idx, row in data.iterrows():
        print(f"\n{'='*60}")
        print(f"Molecule {idx + 1}/{len(data)} : {row.HashedName}")
        print(f"{'='*60}")

        ts_name               = f"{row.HashedName}_ts"
        ts_obj, tbr_kcal, info = find_transition_state(
            row.ReactantObject, row.ProductObject, ts_name
        )

        if ts_obj is None or tbr_kcal is None:
            print(f"  No TS found for {row.HashedName}")
            results.append({
                "HashedName":       str(row.HashedName),
                "CalculationStage": "ts_failed",
            })
        else:
            tbr_kJ = tbr_kcal * 4.184
            print(f"  Back-reaction barrier: {tbr_kJ:.2f} kJ/mol")
            results.append({
                "HashedName":           str(row.HashedName),
                "TransitionStateObject": ts_obj,
                "BackReactionBarrier":   tbr_kJ,
                "CalculationStage":     "ts_completed",
                "TransitionStateStats": info,   # Bug fix: was 'TransistionStateStats'
            })

    elapsed = format_time(time.time() - start)
    df      = pd.DataFrame(results)
    print(f"\n{batch_id} finished in {elapsed}")
    print(df)
    update_data(df)


if __name__ == "__main__":
    batch_id = sys.argv[1]
    main(batch_id, REACTION_PATH_TEMPLATE)
