"""
electronic_conf_search.py
=========================
Stage 1 of the xTB pipeline: ground-state conformer search.

For each molecule in a batch the script:
1. Generates the Z-isomer SMILES from the E-isomer SMILES.
2. Creates random conformers with RDKit / QMMol.
3. Optimises every conformer with GFN1-xTB (crude level).
4. Validates the lowest-energy conformer by comparing its canonical SMILES
   to the input SMILES (chirality-aware with fallback).
5. Stores the reactant QMConf object, product QMConf object, and ΔH_storage
   (E_product − E_reactant, Hartree) in the database.

Called by submit_calculations.py via a SLURM job:
    python electronic_conf_search.py <batch_id> <num_cpus>

Database transition:  storage  →  storage_completed  (or 'failed')
"""

import os
import sys
import time

import pandas as pd
from concurrent.futures import ThreadPoolExecutor, TimeoutError, as_completed
from rdkit import Chem
from rdkit.Chem import AllChem, rdchem

sys.path.append(os.path.dirname(os.path.realpath(__file__)))

from db_utils import retrieve_data, update_data
from settings import QMC_PATH, XTB_PATH

sys.path.append(QMC_PATH)
from tQMC.QMC.conformers.create_conformers import RotatableBonds
from tQMC.QMC.qmmol import QMMol
from tQMC.QMC.qmconf import QMConf

from utils import (
    execute_shell_command,
    format_time,
    get_statistics,
    get_total_energy_xtb,
    reorder_product_to_match_reactant,
)


# ---------------------------------------------------------------------------
# SMILES transformation: E-isomer → Z-isomer
# ---------------------------------------------------------------------------

def generate_product_from_reactant(reactant_smi: str):
    """
    Convert an E-azobenzene SMILES to its Z-isomer.

    Returns (reactant_smi, product_smi), where reactant_smi may have been
    normalised (bare 'N=N' → '/N=N/').  Returns (smi, None) if no azo bond
    is found.
    """
    if "/N=N/" in reactant_smi:
        product_smi = reactant_smi.replace("/N=N/", "/N=N\\")
    elif "N=N" in reactant_smi:
        # Normalise first, then flip the geometry
        reactant_smi = reactant_smi.replace("N=N", "/N=N/")
        product_smi  = reactant_smi.replace("/N=N/", "/N=N\\")
    else:
        product_smi = None

    return reactant_smi, product_smi


# ---------------------------------------------------------------------------
# Conformer generation and optimisation
# ---------------------------------------------------------------------------

def create_conformers(name: str, rdkit_conf, charge: int, multiplicity: int, num_cpus: int):
    """
    Generate random 3-D conformers for a molecule using QMMol.

    The number of conformers scales with the number of rotatable bonds:
        n_conf = 5 + 5 × n_rot_bonds
    """
    qmmol = QMMol()
    qmmol.add_conformer(
        rdkit_conf, fmt="rdkit", label=name,
        charged_fragments=True, set_initial=True,
    )

    # Extra rotatable bonds from conjugated triple bonds in aromatic systems
    molecule     = qmmol.get_rdkit_mol()
    triple_smarts = "[c]:[c]-[CH0]#[CH0]"
    n_triple     = len(molecule.GetSubstructMatches(Chem.MolFromSmarts(triple_smarts))) // 2

    n_rot   = len(RotatableBonds(qmmol.initial_conformer.get_rdkit_mol())) + n_triple
    n_confs = 5 + 5 * n_rot
    print(f"  Generating {n_confs} conformers for {name}")

    qmmol.create_random_conformers(threads=num_cpus, num_confs=n_confs)
    return qmmol.conformers


def optimize_conformer(conformer, multiplicity: int, charge: int):
    """
    Run a GFN1-xTB crude geometry optimisation on a single conformer.

    Uses the full executable path (XTB_PATH) from settings.py because
    'xtb' is often a shell alias that subprocess cannot resolve.

    Returns the optimised QMConf object with energy stored in .results['energy'].
    Raises TimeoutError if the job exceeds 300 s.
    """
    label    = conformer.label
    xyz_file = f"{label}.xyz"
    conformer.write_xyz(to_file=True)

    unpaired = multiplicity - 1
    cmd = (
        f"{XTB_PATH} {xyz_file} "
        f"--gfn 1 --opt crude "
        f"--chrg {int(charge)} --uhf {int(unpaired)}"
    )
    output = execute_shell_command(cmd, shell=False, timeout=300)

    if output is None:
        raise TimeoutError(f"xTB optimisation timed out for {label}")

    energy = get_total_energy_xtb(output)   # returns None (not 0) on parse failure
    opt_conf = QMConf("xtbopt.xyz", fmt="xyz", label=label)
    opt_conf.results["energy"] = energy
    return opt_conf


def remove_chirality(mol):
    """Remove all stereo-centre flags from *mol* (in-place) and return it."""
    for atom in mol.GetAtoms():
        atom.SetChiralTag(rdchem.ChiralType.CHI_UNSPECIFIED)
    return mol


def find_and_validate_lowest_energy_conformer(initial_smiles: str, optimised_confs: list):
    """
    Return the lowest-energy conformer whose SMILES matches *initial_smiles*.

    Validation steps:
    1. Filter out conformers with None energy (failed xTB jobs).
    2. Pick the minimum-energy conformer.
    3. Compare canonical SMILES; if mismatched, try without chirality.
    4. If still mismatched, discard and try the next lowest.

    Returns None if no valid conformer is found.
    """
    valid = [c for c in optimised_confs if c.results.get("energy") is not None]
    if not valid:
        print("[electronic_conf_search] No valid conformers found.")
        return None

    valid.sort(key=lambda c: c.results["energy"])
    initial_smi_clean = Chem.MolToSmiles(
        Chem.RemoveHs(Chem.MolFromSmiles(initial_smiles)), canonical=True
    )

    for candidate in valid:
        conf_smi = Chem.MolToSmiles(
            Chem.RemoveHs(candidate.get_rdkit_mol()), canonical=True
        )
        if conf_smi == initial_smi_clean:
            return candidate

        # Fallback: compare without chirality tags
        no_chiral_init = Chem.MolToSmiles(
            Chem.RemoveHs(remove_chirality(Chem.MolFromSmiles(initial_smiles))),
            canonical=True,
        )
        no_chiral_conf = Chem.MolToSmiles(
            Chem.RemoveHs(remove_chirality(candidate.get_rdkit_mol())),
            canonical=True,
        )
        if no_chiral_init == no_chiral_conf:
            return candidate

    print("[electronic_conf_search] No conformers match the input SMILES.")
    return None


def find_ground_state_conformers(
    name: str, rdkit_conf, charge: int, multiplicity: int,
    num_cpus: int, smi: str,
):
    """
    Full conformer search: generate → optimise (parallel) → validate.

    Returns (lowest_energy_conformer, energy_stats, rmsd_stats) or None.

    Implementation note on retries
    --------------------------------
    as_completed() captures the iterable at call time, so adding new futures
    inside the loop would silently lose them.  We instead collect timed-out
    conformers in a retry list and process them in a second pass after the
    main executor completes.
    """
    all_confs  = create_conformers(name, rdkit_conf, charge, multiplicity, num_cpus)
    opt_confs  = []
    n_timeouts = 0
    to_retry   = []          # conformers that timed out in the first pass
    attempts   = {c: 0 for c in all_confs}

    # --- First pass: optimise all conformers in parallel ---
    with ThreadPoolExecutor(max_workers=num_cpus) as executor:
        futures = {
            executor.submit(optimize_conformer, c, multiplicity, charge): c
            for c in all_confs
        }
        for future in as_completed(futures):
            conf = futures[future]
            try:
                opt_confs.append(future.result())
            except TimeoutError:
                n_timeouts += 1
                attempts[conf] += 1
                to_retry.append(conf)
            except Exception as exc:
                print(f"[electronic_conf_search] Optimising {conf.label} failed: {exc}")

    # --- Second pass: retry timed-out conformers once (if we need more results) ---
    if to_retry and len(opt_confs) < 2:
        print(f"  Retrying {len(to_retry)} timed-out conformer(s) …")
        with ThreadPoolExecutor(max_workers=num_cpus) as executor:
            retry_futures = {
                executor.submit(optimize_conformer, c, multiplicity, charge): c
                for c in to_retry
            }
            for future in as_completed(retry_futures):
                conf = retry_futures[future]
                try:
                    opt_confs.append(future.result())
                except Exception as exc:
                    print(f"[electronic_conf_search] Retry failed for {conf.label}: {exc}")

    print(f"  {n_timeouts} conformer(s) timed out in the first pass.")

    if not opt_confs:
        print("[electronic_conf_search] No conformers were successfully optimised.")
        return None

    best = find_and_validate_lowest_energy_conformer(smi, opt_confs)
    if best is None:
        return None

    energies  = [c.results["energy"] for c in opt_confs if c.results["energy"] is not None]
    ref_mol   = best.get_rdkit_mol()
    rmsd_vals = [
        AllChem.GetBestRMS(ref_mol, c.get_rdkit_mol())
        for c in opt_confs
    ]

    return best, get_statistics(energies), get_statistics(rmsd_vals)


# ---------------------------------------------------------------------------
# Main ground-state search driver
# ---------------------------------------------------------------------------

def perform_ground_state_search(
    name: str, smi: str, charge: int, multiplicity: int, num_cpus: int,
):
    """
    Run the full reactant + product ground-state search.

    Returns
    -------
    (reactant_qmconf, product_qmconf, delta_energy_Hartree, stat_dict)
    Any of these may be None if the search fails.
    """
    reactant_smi, product_smi = generate_product_from_reactant(smi)
    if product_smi is None:
        print(f"[electronic_conf_search] Could not generate product SMILES for {name}")
        return None, None, None, {}

    reactant_mol = Chem.AddHs(Chem.MolFromSmiles(reactant_smi))
    try:
        product_mol = reorder_product_to_match_reactant(
            reactant_mol, Chem.AddHs(Chem.MolFromSmiles(product_smi))
        )
    except Exception:
        print("[electronic_conf_search] Product atom reorder failed; using original order.")
        product_mol = Chem.AddHs(Chem.MolFromSmiles(product_smi))

    reactant_qmconf = None
    product_qmconf  = None
    stat_dict       = {}

    for mol, suffix, label in [
        (reactant_mol, "_r", "Reactant"),
        (product_mol,  "_p", "Product"),
    ]:
        if suffix == "_p" and reactant_qmconf is None:
            print("  Skipping product (reactant failed).")
            continue

        AllChem.EmbedMolecule(mol)
        conf          = mol.GetConformer()
        mol_name      = name + suffix
        initial_smiles = Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)

        print(f"\n  {label} ground-state search …")
        try:
            result = find_ground_state_conformers(
                mol_name, conf, charge, multiplicity, num_cpus, initial_smiles
            )
            if result is None:
                raise ValueError("find_ground_state_conformers returned None")
            qmconf, e_stats, rmsd_stats = result
            stat_dict[f"{label}_Energy"] = e_stats
            stat_dict[f"{label}_RMSD"]   = rmsd_stats

            if suffix == "_r":
                reactant_qmconf = qmconf
            else:
                product_qmconf  = qmconf

        except Exception as exc:
            print(f"  {label} search failed: {exc}.  Retrying …")
            qmconf = None
            for attempt in range(3):
                try:
                    result = retry_ground_state_search(
                        mol_name, charge, multiplicity, num_cpus, initial_smiles
                    )
                    if result is not None:
                        qmconf, e_stats, rmsd_stats = result
                        stat_dict[f"{label}_Energy"] = e_stats
                        stat_dict[f"{label}_RMSD"]   = rmsd_stats
                        if suffix == "_r":
                            reactant_qmconf = qmconf
                        else:
                            product_qmconf  = qmconf
                        break
                except Exception as exc2:
                    print(f"  Retry {attempt + 1}/3 failed: {exc2}")

    delta_e = None
    if reactant_qmconf is not None and product_qmconf is not None:
        delta_e = (
            product_qmconf.results["energy"] - reactant_qmconf.results["energy"]
        )

    return reactant_qmconf, product_qmconf, delta_e, stat_dict


def retry_ground_state_search(
    mol_name: str, charge: int, multiplicity: int, num_cpus: int, smi: str,
):
    """Re-generate 3-D coordinates from scratch and retry the conformer search."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    Chem.SanitizeMol(mol)
    AllChem.EmbedMolecule(mol)
    conf = mol.GetConformer()
    return find_ground_state_conformers(mol_name, conf, charge, multiplicity, num_cpus, smi)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main(batch_id: str, num_cpus: int) -> None:
    filters = {"BatchID": batch_id, "CalculationStage": "storage"}
    data    = retrieve_data(filters)
    if data is None or data.empty:
        print(f"[electronic_conf_search] No molecules found for batch '{batch_id}'.")
        return

    print(data)
    start = time.time()
    results = []

    for idx, row in data.iterrows():
        print(f"\n{'='*60}")
        print(f"Molecule {idx + 1}/{len(data)} : {row.HashedName}")
        print(f"{'='*60}")

        r, p, dE, stats = perform_ground_state_search(
            str(row.HashedName),
            row.Smiles,
            row.Charge,
            row.Multiplicity,
            num_cpus,
        )

        if r is None or p is None:
            results.append({"HashedName": str(row.HashedName), "CalculationStage": "failed"})
        else:
            r.label = f"{row.HashedName}_r"
            p.label = f"{row.HashedName}_p"
            results.append({
                "HashedName":       str(row.HashedName),
                "ReactantObject":   r,
                "ProductObject":    p,
                "StorageEnergy":    dE,
                "CalculationStage": "storage_completed",
                "GroundStateStats": stats,
            })

    elapsed = format_time(time.time() - start)
    df      = pd.DataFrame(results)
    print(f"\n{batch_id} finished in {elapsed}")
    print(df)
    update_data(df)


if __name__ == "__main__":
    batch_id = sys.argv[1]
    num_cpus = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    main(batch_id, num_cpus)
