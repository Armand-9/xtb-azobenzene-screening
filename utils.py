"""
utils.py
========
Shared utility functions for the xTB screening pipeline.

Contents
--------
- Shell execution wrapper (execute_shell_command)
- xTB energy parser (get_total_energy_xtb)
- ORCA energy parser and run helper
- Atom-mapping / reordering for reactant → product
- Gaussian broadening for simulated UV-Vis spectra
- Statistics helper
- Time formatter
"""

import copy
import os
import re
import subprocess
import sys
from datetime import timedelta

import numpy as np
import pandas as pd
from rdkit import Chem

sys.path.append(os.path.dirname(os.path.realpath(__file__)))
from settings import ORCA_PATH  # FACTOR/SIGMA_CM/WAVELENGTH_RANGE used in calc_sce only


# ---------------------------------------------------------------------------
# Shell execution
# ---------------------------------------------------------------------------

def execute_shell_command(cmd: str, shell: bool = False, timeout: int = None):
    """
    Execute *cmd* in a subprocess and return stdout bytes.

    Parameters
    ----------
    cmd     : command string.  If shell=False it is split on whitespace.
    shell   : pass True to run through /bin/sh (needed for pipes, aliases).
    timeout : seconds before the process is killed (returns None on timeout).

    Returns
    -------
    bytes | None
        stdout bytes, or None if the process timed out.
    """
    if shell:
        p = subprocess.Popen(
            cmd, shell=True,
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
    else:
        p = subprocess.Popen(
            cmd.split(),
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )

    try:
        output, _ = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        p.kill()
        output = None
    except Exception as exc:
        print(f"[utils] Command error '{cmd}': {exc}")
        output = None

    return output


# ---------------------------------------------------------------------------
# xTB energy parsing
# ---------------------------------------------------------------------------

def get_total_energy_xtb(output: bytes) -> float | None:
    """
    Extract the GFN-xTB total energy (Hartree) from stdout bytes.

    Bug fix (original): returned 0 when no match was found, which caused
    incorrect storage energies.  Now returns None so callers can detect
    failed jobs.

    Parameters
    ----------
    output : raw bytes from execute_shell_command.

    Returns
    -------
    float (Hartree) or None if the pattern is not found.
    """
    if output is None:
        return None

    pattern = r"\|\s*TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh\s*\|"
    match   = re.search(pattern, output.decode("utf-8"))
    # Return None (not 0) so the caller can detect a failed calculation
    return float(match.group(1)) if match else None


# ---------------------------------------------------------------------------
# ORCA helpers
# ---------------------------------------------------------------------------

def run_orca(input_file: str, timeout: int = None):
    """
    Run ORCA on *input_file* and return (stdout_bytes, stderr_bytes).

    The ORCA executable path is taken from settings.ORCA_PATH.
    """
    p = subprocess.Popen(
        [ORCA_PATH, input_file],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    )
    output, error = p.communicate(timeout=timeout)
    if p.returncode != 0:
        print(f"[utils] ORCA exited with status {p.returncode}")
    return output, error


def orca_terminated_normally(output: bytes) -> bool:
    """Return True if ORCA's output contains the normal-termination marker."""
    pattern = r"\*\*\*\*ORCA TERMINATED NORMALLY\*\*\*\*"
    return bool(re.search(pattern, output.decode("utf-8")))


def get_final_energy_orca(output, type: str = "out_file") -> float | None:
    """
    Parse the final SCF energy from ORCA output.

    Parameters
    ----------
    output : bytes or str.
    type   : 'out_file' to parse 'FINAL SINGLE POINT ENERGY …' lines;
             'prop_file' to parse 'SCF Energy: …' lines.

    Returns
    -------
    float (Hartree) or None.
    """
    if output is None:
        return None

    decoded = output.decode("utf-8") if isinstance(output, bytes) else output

    if type == "prop_file":
        pattern = r"\s*SCF Energy:\s+(-?\d+\.\d+)"
    else:
        pattern = r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)"

    matches = re.findall(pattern, decoded)
    return float(matches[-1]) if matches else None


# ---------------------------------------------------------------------------
# Atom mapping: reactant → product
# ---------------------------------------------------------------------------

def normalize_molecule(mol):
    """
    Return a copy of *mol* with all bonds set to SINGLE and all formal
    charges removed.  This lets us compare connectivity only, ignoring
    bond orders that differ between E and Z isomers.
    """
    mol = copy.deepcopy(mol)
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.SINGLE:
            bond.SetBondType(Chem.BondType.SINGLE)
    for atom in mol.GetAtoms():
        if atom.GetFormalCharge() != 0:
            atom.SetFormalCharge(0)
    return mol


def find_atom_mapping_reactant_to_product(reactant, product):
    """
    Return the atom-index permutation that maps *product* atoms onto
    *reactant* atoms, so that xTB's reaction-path search sees a consistent
    atom ordering.

    If a specific ring bond can be broken to help the substructure match
    (needed for some fused-ring systems), it is used; otherwise a direct
    substructure match is attempted.
    """
    r_copy = copy.deepcopy(reactant)
    p_copy = copy.deepcopy(product)

    Chem.Kekulize(r_copy, clearAromaticFlags=True)
    Chem.Kekulize(p_copy, clearAromaticFlags=True)

    r_norm = normalize_molecule(r_copy)
    p_norm = normalize_molecule(p_copy)

    # Try breaking an sp3 C–C ring bond to disambiguate the match
    smarts_bond = Chem.MolFromSmarts("[CX4;H0;R]-[CX4;H1;R]")
    indices = list(r_norm.GetSubstructMatch(smarts_bond))

    if indices:
        bond     = r_norm.GetBondBetweenAtoms(indices[0], indices[1])
        r_broken = Chem.FragmentOnBonds(r_norm, [bond.GetIdx()], addDummies=False)
        product_order = p_norm.GetSubstructMatch(r_broken)
    else:
        product_order = p_norm.GetSubstructMatch(r_norm)

    return product_order


def reorder_product_to_match_reactant(reactant, product):
    """
    Return a copy of *product* with atoms reordered to match *reactant*.
    This is required so that xTB --path receives aligned xyz files.
    """
    order = find_atom_mapping_reactant_to_product(reactant, product)
    return Chem.RenumberAtoms(product, order)


# ---------------------------------------------------------------------------
# Statistics helper
# ---------------------------------------------------------------------------

def get_statistics(value_list: list) -> pd.DataFrame:
    """
    Return a one-row DataFrame with descriptive statistics of *value_list*.

    Columns: value_mean, value_median, value_std, value_variance,
             value_range, value_len.
    """
    arr = np.array(value_list)
    return pd.DataFrame([{
        "value_mean":     np.mean(arr),
        "value_median":   np.median(arr),
        "value_std":      np.std(arr),
        "value_variance": np.var(arr),
        "value_range":    np.ptp(arr),
        "value_len":      len(arr),
    }])


# ---------------------------------------------------------------------------
# Gaussian broadening for UV-Vis simulation
# ---------------------------------------------------------------------------

def gaussian_distribution(
    wavelength_range: np.ndarray,
    center_wavelength: float,
    oscillator_strength: float,
    sigma_cm: float,
) -> np.ndarray:
    """
    Build a single Gaussian absorption peak.

    The peak is centred at *center_wavelength* (nm), has height proportional
    to *oscillator_strength*, and width determined by *sigma_cm* (cm⁻¹).
    Working in wavenumber space ensures the lineshape is symmetric on the
    energy (eV) axis.

    Parameters
    ----------
    wavelength_range     : 1-D array of wavelengths (nm) to evaluate over.
    center_wavelength    : λ_max of this transition (nm).
    oscillator_strength  : dimensionless oscillator strength f.
    sigma_cm             : Gaussian σ in cm⁻¹.

    Returns
    -------
    np.ndarray of absorption values at each wavelength in *wavelength_range*.
    """
    exponent = -4 * np.log(2) * (
        (1 / wavelength_range - 1 / center_wavelength) / (1e-7 * sigma_cm)
    ) ** 2
    return oscillator_strength * np.exp(exponent)


# ---------------------------------------------------------------------------
# Time formatting
# ---------------------------------------------------------------------------

def format_time(seconds: float) -> str:
    """
    Convert *seconds* into a human-readable 'X days, Y hours, Z minutes, W seconds' string.
    """
    delta   = timedelta(seconds=seconds)
    days    = delta.days
    hours, remainder = divmod(delta.seconds, 3600)
    minutes, secs    = divmod(remainder, 60)
    return f"{days} days, {hours} hours, {minutes} minutes, {secs} seconds"


# ---------------------------------------------------------------------------
# XYZ file writer (convenience wrapper)
# ---------------------------------------------------------------------------

def write_xyz(compound, name: str) -> None:
    """Write the XYZ coordinates of *compound* to disk as '{name}_{label}.xyz'."""
    compound.write_xyz(to_file=True)
    print(f"[utils] Written: {name}_{compound.label}.xyz")
