"""
submit_calculations.py
======================
SLURM job submission manager for the xTB screening pipeline.

Usage
-----
    python submit_calculations.py <job_type> [batch_id]

job_type values
---------------
storage         Submit Stage 1 (ground-state search) for all batches at
                CalculationStage = 'storage'.
tbr             Submit Stage 2 (TS search) for all batches at
                CalculationStage = 'storage_completed'.
abs             Submit Stage 3 (sTDA absorption) for all batches at
                CalculationStage = 'ts_completed'.
storage_dft     DFT geometry optimisation (validation tier, not yet fully tested).
tbr_dft         DFT TS search (validation tier).
abs_dft         DFT absorption (validation tier).

An optional second argument limits submission to a single batch:
    python submit_calculations.py tbr batch_20240101_120000_azos_0001

How it works
------------
1. Query the database for batches at the appropriate stage.
2. Write a SLURM script from SLURM_TEMPLATE in settings.py.
3. Submit via sbatch and record the SLURM job ID.
4. Poll squeue every 10 s; block submission if more than max_running_jobs
   jobs are queued/running.

Bug fix applied
---------------
Stage mapping for 'abs' now correctly uses 'ts_completed' (not the comma-
separated string 'storage_completed, ts_completed' which never matched any
single row in the database).
"""

import os
import sys
import textwrap
import time
from typing import List, Set

sys.path.append(os.path.dirname(os.path.realpath(__file__)))

from db_utils import close_db, connect_db
from settings import JOB_TYPE_CONFIG, QUEUE, SLURM_SCRATCH, SLURM_TEMPLATE, BASE_PATH, SLURM_USERNAME

# ---------------------------------------------------------------------------
# ANSI colour helpers
# ---------------------------------------------------------------------------

def _c(text: str, code: str) -> str:
    return f"\033[{code}m{text}\033[0m"

GREEN = "32"
CYAN  = "36"
BOLD  = "1"


# ---------------------------------------------------------------------------
# SLURM helpers
# ---------------------------------------------------------------------------

def prepare_slurm_script(
    batch_name: str,
    job_name:   str,
    python_script: str,
    cpus:       int,
    memory:     str,
    working_dir: str,
) -> str:
    """
    Render SLURM_TEMPLATE with the given parameters and write to a .tmp file.

    Returns the filename of the generated script.
    """
    script = SLURM_TEMPLATE.format(
        job_name     = job_name,
        cpus         = cpus,
        memory       = memory,
        working_dir  = working_dir,
        python_script= python_script,
        queue        = QUEUE,
        batch_name   = batch_name,
        scratch      = SLURM_SCRATCH,
        base_path    = BASE_PATH,
    )
    filename = f"{job_name}_qsub.tmp"
    with open(filename, "w") as f:
        f.write(textwrap.dedent(script))
    return filename


def submit_slurm_job(slurm_script: str) -> str:
    """Submit *slurm_script* via sbatch and return the allocated job ID."""
    raw    = os.popen(f"sbatch {slurm_script}").read()
    job_id = raw.strip().split()[-1]
    return job_id


def manage_job_submission(
    max_running_jobs: int, submitted_jobs: Set[str]
) -> None:
    """
    Block until the number of running SLURM jobs drops below *max_running_jobs*.

    Polls squeue every 10 seconds.  Only counts jobs belonging to SLURM_USERNAME
    on QUEUE.
    """
    while len(submitted_jobs) >= max_running_jobs:
        lines       = os.popen(f"squeue -u {SLURM_USERNAME} -p {QUEUE}").readlines()[1:]
        running_ids = {line.split()[0] for line in lines}
        submitted_jobs -= running_ids   # remove finished jobs

        if len(submitted_jobs) < max_running_jobs:
            break
        time.sleep(10)


def run_calculations(
    batch_files:     List[str],
    python_script:   str,
    memory:          str,
    cpus:            int,
    max_running_jobs: int,
    job_suffix:      str,
) -> None:
    """
    Submit one SLURM job per batch in *batch_files*, throttling to
    *max_running_jobs* concurrent jobs.
    """
    submitted_jobs: Set[str] = set()

    for batch_name in batch_files:
        job_name     = f"{batch_name}{job_suffix}"
        script_file  = prepare_slurm_script(
            batch_name, job_name, python_script, cpus, memory, os.getcwd()
        )
        job_id = submit_slurm_job(script_file)
        submitted_jobs.add(job_id)

        print(_c(f"  Submitted: {job_name}  →  SLURM job {job_id}", CYAN))
        manage_job_submission(max_running_jobs, submitted_jobs)

    print(_c(f"\nAll batches submitted ({len(batch_files)} jobs).", GREEN))


# ---------------------------------------------------------------------------
# Stage → CalculationStage mapping
# ---------------------------------------------------------------------------

# Bug fix: 'abs' must query 'ts_completed', not 'storage_completed, ts_completed'
# (the comma-separated string never matched any single database row).
STAGE_MAPPING = {
    "storage":     "storage",
    "tbr":         "storage_completed",
    "abs":         "ts_completed",           # Bug fix
    "storage_dft": "abs_completed",
    "tbr_dft":     "storage_completed",
    "abs_dft":     "ts_completed",
}


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    # --- Resource defaults ---
    CPUS             = 8
    MEMORY           = "8GB"
    MAX_RUNNING_JOBS = 15

    if len(sys.argv) < 2:
        print("Usage: python submit_calculations.py <job_type> [batch_id]")
        sys.exit(1)

    job_type = sys.argv[1]
    if job_type not in JOB_TYPE_CONFIG:
        print(f"Unknown job type '{job_type}'.  "
              f"Valid options: {list(JOB_TYPE_CONFIG.keys())}")
        sys.exit(1)

    config             = JOB_TYPE_CONFIG[job_type]
    specific_batch_id  = sys.argv[2] if len(sys.argv) > 2 else None

    conn   = connect_db()
    cursor = conn.cursor()

    if specific_batch_id:
        cursor.execute(
            "SELECT DISTINCT BatchID FROM MoleculeData WHERE BatchID = ?",
            (specific_batch_id,),
        )
        if not cursor.fetchone():
            print(f"Batch ID '{specific_batch_id}' not found in the database.")
            close_db(conn)
            sys.exit(1)
        batch_files = [specific_batch_id]
    else:
        stage = STAGE_MAPPING[job_type]
        cursor.execute(
            "SELECT DISTINCT BatchID FROM MoleculeData WHERE CalculationStage = ?",
            (stage,),
        )
        batch_files = [row[0] for row in cursor.fetchall()]

    close_db(conn)

    if not batch_files:
        print(f"No batches found at stage '{STAGE_MAPPING.get(job_type, job_type)}'.")
        sys.exit(0)

    print(_c(f"\nSubmitting {len(batch_files)} batch(es) for job type '{job_type}' …", BOLD))
    for bf in batch_files:
        print(f"  {bf}")

    run_calculations(
        batch_files,
        config["python_script"],
        MEMORY,
        CPUS,
        MAX_RUNNING_JOBS,
        config["job_suffix"],
    )
