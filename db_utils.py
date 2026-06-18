"""
db_utils.py
===========
All database I/O for the xTB screening pipeline.

The pipeline uses a single SQLite file (DB_PATH from settings.py).
Every molecule is stored as a row in the MoleculeData table.
Complex Python objects (QMConf, statistics dicts) are binary-serialised
with pickle before being written to BLOB columns, and deserialised
when retrieved.

Key design choices
------------------
- connect_db() sets a 5-second busy-timeout so concurrent SLURM jobs
  don't immediately crash when the database is briefly locked.
- update_data() uses a temporary table + a single UPDATE statement to
  avoid row-level locking races between parallel jobs.
- insert_data() commits immediately after every INSERT.
"""

import os
import sys
import random
import sqlite3
from contextlib import contextmanager
from pickle import dumps, loads
from time import sleep, time

import pandas as pd

# Resolve DB_PATH from central settings
sys.path.append(os.path.dirname(os.path.realpath(__file__)))
from settings import DB_PATH


# ---------------------------------------------------------------------------
# Connection helpers
# ---------------------------------------------------------------------------

def connect_db() -> sqlite3.Connection:
    """Open a connection to the SQLite database with a 5 s busy-timeout."""
    conn = sqlite3.connect(DB_PATH)
    # Prevents immediate OperationalError when another job holds a write lock
    conn.execute("PRAGMA busy_timeout = 5000")
    return conn


def close_db(conn: sqlite3.Connection) -> None:
    """Close an open database connection."""
    conn.close()


@contextmanager
def locked_db_connection():
    """
    Context manager that opens a connection, yields it inside a transaction,
    and always closes it – even if an exception is raised.
    """
    conn = connect_db()
    try:
        with conn:          # begins a transaction; commits on exit, rolls back on exception
            yield conn
    except Exception as exc:
        print(f"[db_utils] Database error: {exc}")
    finally:
        close_db(conn)


# ---------------------------------------------------------------------------
# Serialisation helpers
# ---------------------------------------------------------------------------

def serialize_object(obj) -> bytes:
    """Pickle-serialise a Python object for storage in a BLOB column."""
    return dumps(obj)


def deserialize_object(blob: bytes):
    """Unpickle a BLOB column back into a Python object."""
    return loads(blob)


# ---------------------------------------------------------------------------
# Table creation
# ---------------------------------------------------------------------------

def create_table() -> None:
    """
    Create the MoleculeData table if it does not already exist.

    Column overview
    ---------------
    HashedName              SHA-1 hash (10 chars) of the canonical SMILES – unique row key.
    Smiles                  Reactant (E-isomer) SMILES string.
    Multiplicity / Charge   Spin multiplicity and formal charge.
    BatchID                 Groups molecules into parallel SLURM batches.
    CalculationStage        Pipeline progress flag:
                              storage  →  storage_completed  →  ts_completed
                              →  abs_completed  (or  *_failed)
    *Object columns         Pickled QMConf / QMMol objects.
    StorageEnergy           ΔH_storage in Hartree  (E_product − E_reactant).
    BackReactionBarrier     ΔG‡ in kJ/mol from the reaction-path search.
    MaxAbsorption*          λ_max in nm for reactant and product.
    MaxOscillatorStrength*  Oscillator strength f at λ_max.
    SolarConversionEfficiency  SCE in %.
    *Stats columns          Pickled DataFrames with statistics over conformer runs.
    """
    conn = connect_db()
    cursor = conn.cursor()
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS MoleculeData (
            ID                          INTEGER PRIMARY KEY AUTOINCREMENT,
            HashedName                  TEXT UNIQUE,
            Smiles                      TEXT,
            Multiplicity                REAL,
            Charge                      REAL,
            BatchID                     TEXT,
            CalculationStage            TEXT,
            ProductObject               BLOB,
            ReactantObject              BLOB,
            TransitionStateObject       BLOB,
            StorageEnergy               REAL,
            BackReactionBarrier         REAL,
            MaxAbsorptionProduct        REAL,
            MaxOscillatorStrengthProduct REAL,
            MaxAbsorptionReactant       REAL,
            MaxOscillatorStrengthReactant REAL,
            SolarConversionEfficiency   REAL,
            GroundStateStats            BLOB,
            TransitionStateStats        BLOB,
            ExcitationStats             BLOB
        )
    """)
    conn.commit()
    close_db(conn)
    print("[db_utils] MoleculeData table ready.")


def create_orca_table() -> None:
    """Create a lightweight ORCAData table for DFT validation results."""
    conn = connect_db()
    cursor = conn.cursor()
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS ORCAData (
            ID                          INTEGER PRIMARY KEY AUTOINCREMENT,
            HashedName                  TEXT,
            BatchID                     TEXT,
            CalculationStage            TEXT,
            StorageEnergy               REAL,
            BackReactionBarrier         REAL,
            MaxAbsorptionProduct        REAL,
            MaxOscillatorStrengthProduct REAL,
            MaxAbsorptionReactant       REAL,
            MaxOscillatorStrengthReactant REAL,
            SolarConversionEfficiency   REAL
        )
    """)
    conn.commit()
    close_db(conn)
    print("[db_utils] ORCAData table ready.")


# ---------------------------------------------------------------------------
# CRUD helpers
# ---------------------------------------------------------------------------

def insert_data(data: dict, db_table: str = "MoleculeData") -> None:
    """
    Insert a single row into *db_table*.

    dict / list values are automatically pickle-serialised so that complex
    objects (stats DataFrames, QMConf objects) can be stored in BLOB columns.

    Parameters
    ----------
    data      : column-name → value mapping for the new row.
    db_table  : target table (default: MoleculeData).
    """
    conn = connect_db()
    cursor = conn.cursor()

    keys = list(data.keys())
    # Pickle any complex Python types; leave scalars and None as-is
    values = [
        dumps(data[k]) if isinstance(data[k], (dict, list)) else data[k]
        for k in keys
    ]

    columns      = ", ".join(keys)
    placeholders = ", ".join(["?"] * len(keys))

    cursor.execute(
        f"INSERT INTO {db_table} ({columns}) VALUES ({placeholders})",
        values,
    )
    conn.commit()      # Bug fix: was missing in the original version
    close_db(conn)


def retrieve_data(filters: dict, db_table: str = "MoleculeData") -> pd.DataFrame:
    """
    Query *db_table* and return matching rows as a DataFrame.

    Supports both exact-match filters and LIKE patterns (when the value
    contains a '%' character).

    Parameters
    ----------
    filters   : {column_name: value_or_pattern}
    db_table  : table to query (default: MoleculeData).

    Returns
    -------
    pandas.DataFrame, or None if a database error occurs.
    """
    # Column names that hold pickled objects and must be deserialised
    BLOB_COLUMNS = [
        "ProductObject", "ReactantObject", "TransitionStateObject",
        "GroundStateStats", "TransitionStateStats", "ExcitationStats",
    ]

    conn = None
    try:
        conn = connect_db()
        cursor = conn.cursor()

        query_parts, params = [], []
        for key, value in filters.items():
            if isinstance(value, str) and "%" in value:
                query_parts.append(f"{key} LIKE ?")
            else:
                query_parts.append(f"{key} = ?")
            params.append(value)

        query = f"SELECT * FROM {db_table} WHERE " + " AND ".join(query_parts)
        cursor.execute(query, params)

        rows    = cursor.fetchall()
        columns = [desc[0] for desc in cursor.description]
        df      = pd.DataFrame(rows, columns=columns)

        # Deserialise BLOB columns
        for col in BLOB_COLUMNS:
            if col in df.columns:
                df[col] = df[col].apply(
                    lambda x: deserialize_object(x) if x is not None else x
                )
        return df

    except sqlite3.Error as exc:
        print(f"[db_utils] retrieve_data error: {exc}")
        return None
    finally:
        if conn:
            close_db(conn)


def update_data(data_df: pd.DataFrame, table: str = "MoleculeData") -> None:
    """
    Update rows in *table* from a DataFrame, matching on HashedName.

    Strategy
    --------
    1. Serialise all BLOB columns.
    2. Write the DataFrame to a unique temporary table.
    3. Issue a single UPDATE … WHERE EXISTS statement that joins on HashedName.
    4. Drop the temporary table.
    5. Retry up to 5 times if the database is locked by another SLURM job.

    The CalculationStage column uses a special CASE expression: it appends
    the new stage string rather than overwriting, so that a row that is
    already at 'storage_completed, ts_completed' does not lose that history.

    Parameters
    ----------
    data_df : DataFrame returned by the calculation scripts, with at least
              a HashedName column.
    table   : target table name (default: MoleculeData).
    """
    BLOB_COLUMNS = [
        "ProductObject", "ReactantObject", "TransitionStateObject",
        "GroundStateStats", "TransitionStateStats", "ExcitationStats",
    ]

    # --- Step 1: serialise BLOB columns ---
    df = data_df.copy()
    for col in BLOB_COLUMNS:
        if col in df.columns:
            df[col] = df[col].apply(
                lambda x: serialize_object(x) if x is not None else x
            )

    # --- Step 2-4: write via temp table, retry on lock ---
    for attempt in range(5):
        try:
            with locked_db_connection() as conn:
                # Unique temp table name to avoid clashes between parallel jobs
                tmp = f"_tmp_{int(time())}_{random.randint(1, 9999)}"
                df.to_sql(tmp, conn, if_exists="replace", index=False)

                # Build SET clause; CalculationStage appended, other columns replaced
                update_cols = [c for c in df.columns if c != "HashedName"]
                set_parts = []
                for col in update_cols:
                    if col == "CalculationStage":
                        # Only append if the new stage is not already recorded
                        set_parts.append(
                            f"{col} = CASE "
                            f"  WHEN {table}.{col} = 'storage' "
                            f"    THEN (SELECT {col} FROM {tmp} WHERE {tmp}.HashedName = {table}.HashedName) "
                            f"  WHEN instr({table}.{col}, "
                            f"    (SELECT {col} FROM {tmp} WHERE {tmp}.HashedName = {table}.HashedName)) > 0 "
                            f"    THEN {table}.{col} "
                            f"  ELSE {table}.{col} || ', ' || "
                            f"    (SELECT {col} FROM {tmp} WHERE {tmp}.HashedName = {table}.HashedName) "
                            f"END"
                        )
                    else:
                        set_parts.append(
                            f"{col} = (SELECT {col} FROM {tmp} "
                            f"WHERE {tmp}.HashedName = {table}.HashedName)"
                        )

                query = (
                    f"UPDATE {table} "
                    f"SET {', '.join(set_parts)} "
                    f"WHERE EXISTS "
                    f"(SELECT 1 FROM {tmp} WHERE {tmp}.HashedName = {table}.HashedName)"
                )
                conn.execute(query)
                conn.execute(f"DROP TABLE {tmp}")
            return  # success – exit the retry loop

        except sqlite3.OperationalError as exc:
            if "database is locked" in str(exc):
                print(f"[db_utils] Database locked, retry {attempt + 1}/5 …")
                sleep(100)
            else:
                raise


# ---------------------------------------------------------------------------
# Batch helpers (used by data_preparation.py)
# ---------------------------------------------------------------------------

def get_next_batch_index(conn: sqlite3.Connection) -> int:
    """
    Return the next integer batch index by counting distinct BatchIDs already
    in the database.  Used to generate sequential batch_N names.
    """
    cursor = conn.cursor()
    cursor.execute("SELECT COUNT(DISTINCT BatchID) FROM MoleculeData")
    result = cursor.fetchone()
    return result[0] if result else 0


def add_batch(input_file: str, batch_id: str) -> None:
    """
    Append molecules from *input_file* (CSV) into an existing batch *batch_id*.

    The CSV must have columns: comp_name, smiles, charge, multiplicity.
    """
    data = pd.read_csv(input_file)
    for _, row in data.iterrows():
        insert_data({
            "HashedName":    row["comp_name"],
            "Smiles":        row["smiles"],
            "Multiplicity":  row["multiplicity"],
            "Charge":        row["charge"],
            "BatchID":       batch_id,
            "CalculationStage": "storage",
        })


# ---------------------------------------------------------------------------
# Admin helpers (used by data_preparation.py)
# ---------------------------------------------------------------------------

def set_calculation_stage(stage: str) -> None:
    """Overwrite CalculationStage for ALL rows in MoleculeData.  Use with care."""
    conn = connect_db()
    cursor = conn.cursor()
    cursor.execute("UPDATE MoleculeData SET CalculationStage = ?", (stage,))
    conn.commit()
    close_db(conn)


def delete_table() -> None:
    """Interactively drop a table.  Prompts for confirmation by name."""
    table_name = input("Table to delete: ")
    conn = None
    try:
        conn = connect_db()
        conn.execute(f"DROP TABLE {table_name}")
        conn.commit()
        print(f"[db_utils] Table '{table_name}' deleted.")
    except sqlite3.Error as exc:
        print(f"[db_utils] delete_table error: {exc}")
    finally:
        if conn:
            close_db(conn)


def rename_table() -> None:
    """Interactively rename a table."""
    old = input("Current table name: ")
    new = input("New table name: ")
    conn = None
    try:
        conn = connect_db()
        conn.execute(f"ALTER TABLE {old} RENAME TO {new}")
        conn.commit()
        print(f"[db_utils] Renamed '{old}' → '{new}'.")
    except sqlite3.Error as exc:
        print(f"[db_utils] rename_table error: {exc}")
    finally:
        if conn:
            close_db(conn)


def backup_table(original: str, backup: str) -> None:
    """Copy *original* into a new table called *backup*."""
    conn = None
    try:
        conn = connect_db()
        cursor = conn.cursor()
        cursor.execute(
            "SELECT name FROM sqlite_master WHERE type='table' AND name=?",
            (backup,),
        )
        if cursor.fetchone():
            print(f"[db_utils] Backup table '{backup}' already exists.")
            return
        cursor.execute(f"CREATE TABLE {backup} AS SELECT * FROM {original}")
        conn.commit()
        print(f"[db_utils] '{original}' backed up as '{backup}'.")
    except sqlite3.Error as exc:
        print(f"[db_utils] backup_table error: {exc}")
    finally:
        if conn:
            close_db(conn)
