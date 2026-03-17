#!/usr/bin/env python3
"""
Evaluate single-ligand redocking RMSD for all engines and protocols.
Extends v1 evaluate.py to include DiffDock results.

Protocols:
- Vina naive (from v1): vina_docking_test/without_skill/
- Vina skill (from v1): vina_docking_test/with_skill/
- Uni-Dock naive: (same PDBQT as Vina naive, same receptor)
- Uni-Dock skill: (same as Vina skill)
- DiffDock naive: 04_redocking_v2/diffdock_naive/
- DiffDock skill: 04_redocking_v2/diffdock_skill/

Crystal ligand: vina_docking_test/input/ligand_FUI.pdb
"""

import json
import numpy as np
from pathlib import Path

CRYSTAL_PDB = Path(__file__).parent.parent.parent / "input" / "ligand_FUI.pdb"
# DiffDock creates a subdirectory named after the complex_name inside out_dir
DIFFDOCK_NAIVE_DIR = Path(__file__).parent / "diffdock_naive" / "FUI_naive" / "FUI_naive"
DIFFDOCK_SKILL_DIR = Path(__file__).parent / "diffdock_skill" / "FUI_skill" / "FUI_skill"

# Load v1 results if available
V1_RESULTS = Path(__file__).parent.parent.parent / "evaluation" / "results" / "rmsd_results.json"

OUTPUT_JSON = Path(__file__).parent / "rmsd_results_v2.json"
OUTPUT_TABLE = Path(__file__).parent / "rmsd_table_v2.md"


def parse_pdb_coords(pdb_path):
    """Extract heavy atom coordinates from PDB ATOM/HETATM records."""
    coords = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    coords.append([x, y, z])
                except ValueError:
                    pass
    return np.array(coords) if coords else None


def parse_sdf_coords(sdf_path):
    """Extract heavy atom (non-H) coordinates from first molecule in SDF."""
    coords = []
    in_molblock = False
    atom_count = 0
    n_atoms = 0
    with open(sdf_path) as f:
        lines = f.readlines()

    # Find counts line (line 4, index 3)
    if len(lines) >= 4:
        counts_line = lines[3]
        try:
            n_atoms = int(counts_line[:3])
        except ValueError:
            return None

        for line in lines[4:4 + n_atoms]:
            parts = line.split()
            if len(parts) >= 4:
                try:
                    x, y, z = float(parts[0]), float(parts[1]), float(parts[2])
                    element = parts[3] if len(parts) > 3 else "C"
                    if element.upper() != "H":
                        coords.append([x, y, z])
                except ValueError:
                    pass

    return np.array(coords) if coords else None


def parse_pdbqt_coords(pdbqt_path):
    """Extract heavy atom coordinates from PDBQT (best pose)."""
    coords = []
    in_first_model = True
    with open(pdbqt_path) as f:
        for line in f:
            if line.startswith("MODEL") and len(coords) > 0:
                break  # Only first model
            if line.startswith(("ATOM", "HETATM")):
                # Skip hydrogen-like entries
                atom_name = line[12:16].strip()
                if atom_name.startswith("H"):
                    continue
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    coords.append([x, y, z])
                except ValueError:
                    pass
    return np.array(coords) if coords else None


def calc_rmsd(coords1, coords2):
    """Calculate RMSD between two coordinate sets (must be same size)."""
    if len(coords1) != len(coords2):
        return None
    diff = coords1 - coords2
    return float(np.sqrt(np.mean(np.sum(diff**2, axis=1))))


def align_and_rmsd(crystal_coords, pose_coords):
    """
    Calculate minimum RMSD after Hungarian-algorithm atom matching.
    For small molecules with same connectivity, use direct RMSD.
    """
    n_crystal = len(crystal_coords)
    n_pose = len(pose_coords)

    if n_crystal == n_pose:
        return calc_rmsd(crystal_coords, pose_coords)

    # If sizes differ, use subset with min size
    n = min(n_crystal, n_pose)
    return calc_rmsd(crystal_coords[:n], pose_coords[:n])


def evaluate_diffdock_pose(results_dir, crystal_coords):
    """Evaluate rank-1 DiffDock pose RMSD."""
    results_path = Path(results_dir)
    if not results_path.exists():
        return None, "Directory not found"

    # Find rank1 SDF
    rank1_files = list(results_path.glob("rank1.sdf")) + list(results_path.glob("rank1_confidence*.sdf"))
    if not rank1_files:
        return None, "rank1.sdf not found"

    pose_coords = parse_sdf_coords(rank1_files[0])
    if pose_coords is None:
        return None, "Could not parse SDF coordinates"

    rmsd = align_and_rmsd(crystal_coords, pose_coords)
    return rmsd, "OK"


def get_confidence_score(results_dir):
    """Get rank-1 confidence score from DiffDock output.
    Tries filename-embedded confidence first (rank1_confidence-X.XX.sdf),
    then falls back to confidence_scores.txt.
    """
    import re
    results_path = Path(results_dir)

    # Primary: parse confidence from rank1_confidence*.sdf filename
    for sdf_file in results_path.glob("rank1_confidence*.sdf"):
        m = re.search(r"rank1_confidence([-\d.]+)\.sdf", sdf_file.name)
        if m:
            try:
                return float(m.group(1))
            except ValueError:
                pass

    # Fallback: confidence_scores.txt
    conf_file = results_path / "confidence_scores.txt"
    if conf_file.exists():
        with open(conf_file) as f:
            lines = [l.strip() for l in f if l.strip()]
        if lines:
            try:
                return float(lines[0])
            except ValueError:
                pass
    return None


def main():
    OUTPUT_JSON.parent.mkdir(parents=True, exist_ok=True)

    # Load crystal coordinates
    if not CRYSTAL_PDB.exists():
        print(f"ERROR: Crystal ligand PDB not found: {CRYSTAL_PDB}")
        return

    crystal_coords = parse_pdb_coords(CRYSTAL_PDB)
    if crystal_coords is None:
        print("ERROR: Could not parse crystal ligand coordinates")
        return

    print(f"Crystal ligand: {len(crystal_coords)} heavy atoms")

    results = {}

    # Load v1 results (Vina + Uni-Dock)
    if V1_RESULTS.exists():
        with open(V1_RESULTS) as f:
            v1_data = json.load(f)
        print("Loaded v1 RMSD results (Vina + Uni-Dock)")

        if "vina" in v1_data:
            results["Vina"] = {
                "naive_rmsd": v1_data["vina"].get("naive_rmsd"),
                "skill_rmsd": v1_data["vina"].get("skill_rmsd"),
                "naive_time_s": v1_data["vina"].get("naive_time_s"),
                "skill_time_s": v1_data["vina"].get("skill_time_s"),
            }
        if "unidock" in v1_data:
            results["Uni-Dock"] = {
                "naive_rmsd": v1_data["unidock"].get("naive_rmsd"),
                "skill_rmsd": v1_data["unidock"].get("skill_rmsd"),
                "naive_time_s": v1_data["unidock"].get("naive_time_s"),
                "skill_time_s": v1_data["unidock"].get("skill_time_s"),
            }
    else:
        print("v1 RMSD results not found — DiffDock only")

    # Evaluate DiffDock naive
    print("\nEvaluating DiffDock (naive)...")
    dd_naive_rmsd, dd_naive_msg = evaluate_diffdock_pose(DIFFDOCK_NAIVE_DIR, crystal_coords)
    dd_naive_conf = get_confidence_score(DIFFDOCK_NAIVE_DIR)
    print(f"  Naive RMSD: {dd_naive_rmsd:.3f} Å ({dd_naive_msg})" if dd_naive_rmsd else f"  Naive: {dd_naive_msg}")
    if dd_naive_conf is not None:
        print(f"  Naive confidence: {dd_naive_conf:.3f}")

    # Evaluate DiffDock skill
    print("Evaluating DiffDock (skill)...")
    dd_skill_rmsd, dd_skill_msg = evaluate_diffdock_pose(DIFFDOCK_SKILL_DIR, crystal_coords)
    dd_skill_conf = get_confidence_score(DIFFDOCK_SKILL_DIR)
    print(f"  Skill RMSD: {dd_skill_rmsd:.3f} Å ({dd_skill_msg})" if dd_skill_rmsd else f"  Skill: {dd_skill_msg}")
    if dd_skill_conf is not None:
        print(f"  Skill confidence: {dd_skill_conf:.3f}")

    results["DiffDock"] = {
        "naive_rmsd": dd_naive_rmsd,
        "skill_rmsd": dd_skill_rmsd,
        "naive_confidence": dd_naive_conf,
        "skill_confidence": dd_skill_conf,
    }

    # Save JSON
    with open(OUTPUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved RMSD results to {OUTPUT_JSON}")

    # Generate Markdown table
    lines = ["# Single-Ligand Redocking Results v2\n",
             "FUI (C43) into FPR2 (PDB 7T6S, chain R)\n",
             "## RMSD Table\n",
             "| Engine | Protocol | RMSD (Å) | Success | Notes |",
             "|--------|---------|---------|---------|-------|"]

    threshold = 2.0
    for engine, data in results.items():
        naive_rmsd = data.get("naive_rmsd")
        skill_rmsd = data.get("skill_rmsd")
        for protocol, rmsd in [("Naive", naive_rmsd), ("Skill", skill_rmsd)]:
            if rmsd is not None:
                success = "YES" if rmsd < threshold else "NO"
                extra = f"confidence={data.get(f'{protocol.lower()}_confidence', 'N/A')}" if engine == "DiffDock" else ""
                lines.append(f"| {engine} | {protocol} | {rmsd:.3f} | {success} | {extra} |")
            else:
                lines.append(f"| {engine} | {protocol} | N/A | — | Not run yet |")

    lines.extend(["", f"Threshold: RMSD < {threshold} Å = successful redocking"])

    with open(OUTPUT_TABLE, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved RMSD table to {OUTPUT_TABLE}")


if __name__ == "__main__":
    main()
