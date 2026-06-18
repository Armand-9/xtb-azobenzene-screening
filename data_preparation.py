"""
data_preparation.py
===================
Command-line interface for database administration tasks.

Usage
-----
    python data_preparation.py <command> [arguments]

Commands
--------
create                  Create the MoleculeData table (run once at setup).
orca                    Create the ORCAData table for DFT results.
fill <csv>              Populate the database from a CSV file.
                        Prompts for batch size; batches are named
                        batch_YYYYMMDD_HHMMSS_<description>.
status                  Print a colour-coded summary of pipeline progress.
change                  Overwrite CalculationStage for all rows  (asks for
                        confirmation before writing).
delete                  Drop a table (interactive).
rename                  Rename a table (interactive).
backup                  Copy a table to a timestamped backup.
add_batch <csv> <id>    Append molecules to an existing batch.

Database schema overview
------------------------
See db_utils.create_table() for full column documentation.
"""

import sys
import os
import datetime
import pandas as pd

# Make sure sibling modules are importable when the script is run directly
sys.path.append(os.path.dirname(os.path.realpath(__file__)))

from db_utils import (
    create_table,
    create_orca_table,
    delete_table,
    insert_data,
    set_calculation_stage,
    rename_table,
    backup_table,
    add_batch,
    connect_db,
    close_db,
)
from settings import QMC_PATH

# tQMC submodule – only needed to deserialise pickled QMConf objects retrieved
# from the database.  Wrapped in try/except so that lightweight commands like
# 'status', 'create', and 'fill' work even on machines where the submodule has
# not been initialised yet (e.g. a developer's Mac).
sys.path.append(QMC_PATH)
try:
    from tQMC.QMC.qmmol import QMMol      # noqa: F401 – pickle support
    from tQMC.QMC.qmconf import QMConf    # noqa: F401 – pickle support
except ImportError:
    pass  # harmless for commands that don't deserialise molecule objects


# ---------------------------------------------------------------------------
# ANSI colour helpers  (terminal only – falls back gracefully if unsupported)
# ---------------------------------------------------------------------------

def _colour(text: str, code: str) -> str:
    """Wrap *text* in an ANSI escape sequence."""
    return f"\033[{code}m{text}\033[0m"

GREEN  = "32"
YELLOW = "33"
RED    = "31"
CYAN   = "36"
BOLD   = "1"


# ---------------------------------------------------------------------------
# Core helpers
# ---------------------------------------------------------------------------

def create_batches(input_file: str) -> None:
    """
    Read a CSV molecule library and insert rows into the database in batches.

    The user is prompted for:
    - batch size  (number of molecules per SLURM job)
    - a short description  (appended to the auto-generated batch name)

    Batch names follow the pattern: batch_YYYYMMDD_HHMMSS_<description>
    This makes them unique and sortable even across repeated fill calls.

    CSV must contain columns: comp_name, smiles, charge, multiplicity
    """
    chunk_size = int(input("Batch size (molecules per job): "))
    description = input("Short description for this batch set (e.g. 'azobenzenes_round1'): ").strip()
    description = description.replace(" ", "_") or "unnamed"

    data = pd.read_csv(input_file)
    chunks = [data[i : i + chunk_size] for i in range(0, len(data), chunk_size)]

    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")

    for idx, chunk in enumerate(chunks):
        batch_name = f"batch_{timestamp}_{description}_{idx:04d}"
        print(f"  Inserting batch '{batch_name}' ({len(chunk)} molecules) …")
        for _, row in chunk.iterrows():
            insert_data({
                "HashedName":       row["comp_name"],
                "Smiles":           row["smiles"],
                "Multiplicity":     row["multiplicity"],
                "Charge":           row["charge"],
                "BatchID":          batch_name,
                "CalculationStage": "storage",
            })

    print(_colour(f"\nDone. Inserted {len(data)} molecules across {len(chunks)} batches.", BOLD))


def print_status() -> None:
    """
    Print a colour-coded pipeline status summary.

    Stage counts are colour-coded:
        Green  – completed (storage_completed, ts_completed, abs_completed)
        Yellow – in progress or partially done
        Red    – failed
        Cyan   – waiting (storage = not yet started)

    Alignment note: ANSI escape codes are invisible in the terminal but
    count as characters in Python's f-string width specifiers.  We therefore
    pad the *plain* stage name to the desired column width first, and wrap
    it in colour codes afterwards, so the Count and % columns always align.
    """
    conn = connect_db()
    cursor = conn.cursor()
    cursor.execute(
        "SELECT CalculationStage, COUNT(*) FROM MoleculeData GROUP BY CalculationStage"
    )
    rows = cursor.fetchall()
    close_db(conn)

    if not rows:
        print("No molecules in the database yet.")
        return

    total = sum(count for _, count in rows)
    COL_W = 35   # visible width of the Stage column
    print(_colour(f"\n{'Stage':<{COL_W}} {'Count':>8}  {'%':>6}", BOLD))
    print("─" * (COL_W + 18))

    for stage, count in sorted(rows):
        pct = 100.0 * count / total
        # Pad the plain text first so the padding is visible-character-based,
        # then wrap in colour – avoids the ANSI byte-width misalignment bug.
        padded = stage.ljust(COL_W)
        if "completed" in stage:
            tag = _colour(padded, GREEN)
        elif "failed" in stage:
            tag = _colour(padded, RED)
        elif stage == "storage":
            tag = _colour(padded, CYAN)
        else:
            tag = _colour(padded, YELLOW)
        print(f"  {tag} {count:>8}  {pct:>5.1f}%")

    print("─" * (COL_W + 18))
    print(f"  {'TOTAL':<{COL_W}} {total:>8}\n")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)

    command = sys.argv[1]

    # ---- create ----
    if command == "create":
        create_table()

    # ---- orca ----
    elif command == "orca":
        create_orca_table()

    # ---- fill ----
    elif command == "fill":
        if len(sys.argv) < 3:
            print("Usage: python data_preparation.py fill <input_csv>")
            sys.exit(1)
        create_batches(sys.argv[2])

    # ---- status ----
    elif command == "status":
        print_status()

    # ---- change  (asks for 'yes' before writing) ----
    elif command == "change":
        wanted_stage = input("New CalculationStage for ALL rows: ").strip()
        confirm = input(
            _colour(
                f"WARNING: this will overwrite CalculationStage for EVERY row "
                f"to '{wanted_stage}'. Type 'yes' to proceed: ",
                YELLOW,
            )
        ).strip()
        if confirm.lower() == "yes":
            set_calculation_stage(wanted_stage)
            print(_colour("Done.", GREEN))
        else:
            print("Aborted.")

    # ---- delete ----
    elif command == "delete":
        delete_table()

    # ---- rename ----
    elif command == "rename":
        rename_table()

    # ---- backup ----
    elif command == "backup":
        original = input("Table to back up: ").strip()
        ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        backup_name = f"{original}_{ts}"
        backup_table(original, backup_name)

    # ---- add_batch ----
    elif command == "add_batch":
        if len(sys.argv) < 4:
            print("Usage: python data_preparation.py add_batch <csv> <batch_id>")
            sys.exit(1)
        add_batch(sys.argv[2], sys.argv[3])

    else:
        print(f"Unknown command: '{command}'")
        print(__doc__)
        sys.exit(1)
