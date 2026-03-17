#!/usr/bin/env python3
"""
Skill-guided protocol v2: RDKit ETKDGv3 + Meeko.
KEY CHANGE from v1: PAINS/Brenk compounds are EXCLUDED (not just flagged).
This creates a smaller but cleaner library for VS.
"""

import csv
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, SaltRemover
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

import meeko

RDLogger.logger().setLevel(RDLogger.ERROR)

LIBRARY_SMI = Path(__file__).parent.parent / "library_combined_v2.smi"
OUTPUT_DIR = Path(__file__).parent / "pdbqt"
FILTER_REPORT = Path(__file__).parent / "filter_report_v2.csv"
LOG_FILE = Path(__file__).parent / "preparation_log_skill_v2.csv"

# PAINS + Brenk filter catalogs
_pains_params = FilterCatalogParams()
_pains_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
PAINS_CATALOG = FilterCatalog(_pains_params)

_brenk_params = FilterCatalogParams()
_brenk_params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
BRENK_CATALOG = FilterCatalog(_brenk_params)


def check_filters(mol):
    """Returns (pains_hit, brenk_hit, description)."""
    pains_entry = PAINS_CATALOG.GetFirstMatch(mol)
    brenk_entry = BRENK_CATALOG.GetFirstMatch(mol)
    pains_hit = pains_entry is not None
    brenk_hit = brenk_entry is not None
    descs = []
    if pains_hit:
        descs.append(f"PAINS:{pains_entry.GetDescription()}")
    if brenk_hit:
        descs.append(f"Brenk:{brenk_entry.GetDescription()}")
    return pains_hit, brenk_hit, "; ".join(descs)


def prepare_skill(smiles, compound_id, output_dir):
    """
    Prepare compound with RDKit ETKDGv3 + Meeko.
    Returns (success, message, excluded_by_filter, filter_description).
    """
    output_pdbqt = output_dir / f"{compound_id}.pdbqt"

    try:
        # Step 1: Parse SMILES
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return False, "Invalid SMILES", False, ""

        # Step 2: Salt removal
        remover = SaltRemover.SaltRemover()
        mol = remover.StripMol(mol)

        # Step 3: Check filters — EXCLUDE if flagged (v2 change)
        pains_hit, brenk_hit, filter_desc = check_filters(mol)
        if pains_hit or brenk_hit:
            return False, f"Filtered: {filter_desc}", True, filter_desc

        # Step 4: Add hydrogens
        mol = Chem.AddHs(mol)

        # Step 5: ETKDGv3 conformer
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.useSmallRingTorsions = True
        status = AllChem.EmbedMolecule(mol, params)
        if status == -1:
            params2 = AllChem.ETKDGv3()
            params2.randomSeed = 42
            params2.useRandomCoords = True
            status = AllChem.EmbedMolecule(mol, params2)
            if status == -1:
                return False, "Embedding failed", False, ""

        # Step 6: MMFF optimization
        try:
            result = AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
            if result == -1:
                AllChem.UFFOptimizeMolecule(mol, maxIters=500)
        except Exception:
            try:
                AllChem.UFFOptimizeMolecule(mol, maxIters=500)
            except Exception:
                pass

        # Step 7: Meeko PDBQT
        preparator = meeko.MoleculePreparation()
        mol_setups = preparator.prepare(mol)
        if not mol_setups:
            return False, "Meeko prep failed", False, ""

        mol_setup = mol_setups[0]
        pdbqt_string = meeko.PDBQTWriterLegacy.write_string(mol_setup)
        with open(output_pdbqt, "w") as f:
            f.write(pdbqt_string[0])

        if output_pdbqt.stat().st_size < 50:
            return False, "Empty PDBQT", False, ""

        return True, "OK", False, ""

    except Exception as e:
        return False, str(e)[:300], False, ""


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    compounds = []
    with open(LIBRARY_SMI) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                compounds.append((parts[0], parts[1]))
    print(f"Preparing {len(compounds)} compounds (skill protocol v2: RDKit ETKDGv3 + Meeko, PAINS/Brenk EXCLUDED)")

    results = []
    filter_results = []
    success = 0
    fail = 0
    filtered_out = 0

    for i, (smiles, cid) in enumerate(compounds):
        ok, msg, excluded, fdesc = prepare_skill(smiles, cid, OUTPUT_DIR)
        results.append({"compound_id": cid, "success": ok, "message": msg})

        if excluded:
            filtered_out += 1
            filter_results.append({
                "compound_id": cid,
                "filter_description": fdesc,
            })

        if ok:
            success += 1
        else:
            fail += 1

        if (i + 1) % 500 == 0:
            print(f"  [{i+1}/{len(compounds)}] Success: {success}, Failed: {fail}, Filtered: {filtered_out}")

    with open(LOG_FILE, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["compound_id", "success", "message"])
        writer.writeheader()
        writer.writerows(results)

    with open(FILTER_REPORT, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["compound_id", "filter_description"])
        writer.writeheader()
        writer.writerows(filter_results)

    rate = success / len(compounds) * 100 if compounds else 0
    print(f"\nDone. Success: {success}/{len(compounds)} ({rate:.1f}%)")
    print(f"  Failed (technical): {fail - filtered_out}")
    print(f"  Excluded (PAINS/Brenk): {filtered_out}")
    print(f"PDBQT files in: {OUTPUT_DIR}")
    print(f"Filter report: {FILTER_REPORT}")

    if rate >= 90:
        print("CP3 (skill): PASSED")
    else:
        print(f"CP3 (skill): WARNING - success rate {rate:.1f}% < 90%")


if __name__ == "__main__":
    main()
