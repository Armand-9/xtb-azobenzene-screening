"""
generate_input.py
=================
Quick utility to build a small CSV molecule library from an explicit SMILES
list.  Useful for testing the pipeline with a handful of molecules before
running the full 477-molecule screening.

The output CSV (molecules.csv) can be passed directly to:
    python data_preparation.py fill molecules.csv

Bug fix
-------
Bug 14 (original): get_hashed_label was called without being imported.
Fix   : import get_hashed_label from the generate_azobenzenes notebook helper
        by re-implementing it inline here (it is a one-liner SHA-1 hash).
"""

import hashlib
import logging
import os
import sys

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from tqdm import tqdm

# ---------------------------------------------------------------------------
# Hashing helper  (previously lived only in generate_azobenzenes.ipynb)
# ---------------------------------------------------------------------------

def get_hashed_label(smiles: str, length: int = 10) -> str | None:
    """
    Return a *length*-character hexadecimal hash of *smiles*.

    Uses SHA-1 so that every unique canonical SMILES maps to a unique,
    reproducible short identifier.  This is the same function used in
    generate_azobenzenes.ipynb and data_preparation.py.

    Parameters
    ----------
    smiles : canonical SMILES string
    length : number of hex characters to keep (default 10)

    Returns
    -------
    str | None
    """
    if smiles is None:
        return None
    return hashlib.sha1(smiles.encode()).hexdigest()[:length]


# ---------------------------------------------------------------------------
# Molecule list  –  edit this to add/remove SMILES
# ---------------------------------------------------------------------------

# A small test set of azobenzene derivatives.
# The pipeline expects E-isomer SMILES (trans, /N=N/).
EASY_MOL = [
    "c1ccccc1N=Nc2occc2",          # phenyl-azo-furan
    "c1ccccc1N=Nc2sccc2",          # phenyl-azo-thiophene
    "c1ccccc1N=Nc2[nH]ccc2",       # phenyl-azo-pyrrole
    "c1ccccc1N=Nc2[nH]ncc2",       # phenyl-azo-pyrazole
    "c1ccccc1N=Nc2ncccc2",         # phenyl-azo-pyridine (2-substituted)
    "CCCCc1ccccc1/N=N/c2ccccc2",   # 4-n-butyl-azobenzene
]

# ---------------------------------------------------------------------------
# Build the CSV
# ---------------------------------------------------------------------------

logging.basicConfig(level=logging.INFO)

# Canonicalise SMILES and deduplicate
all_smiles = {
    Chem.MolToSmiles(Chem.MolFromSmiles(smi), canonical=True)
    for smi in EASY_MOL
    if Chem.MolFromSmiles(smi) is not None     # skip invalid SMILES silently
}

logging.info(f"Building CSV for {len(all_smiles)} unique molecules.")

rows = []
for smiles in tqdm(all_smiles, desc="Generating input CSV"):
    comp_hash = get_hashed_label(smiles)
    rows.append({
        "comp_name":    f"azo_{comp_hash}",
        "smiles":       smiles,
        "charge":       0,
        "multiplicity": 1,
    })

input_df = pd.DataFrame(rows)

# Optional: add molecular weight column (useful for filtering heavy molecules)
input_df["molecular_weight"] = input_df["smiles"].apply(
    lambda smi: Descriptors.MolWt(Chem.MolFromSmiles(smi))
)

output_path = "molecules.csv"
input_df.to_csv(output_path, index=False)
logging.info(f"Written: {output_path}  ({len(input_df)} molecules)")
