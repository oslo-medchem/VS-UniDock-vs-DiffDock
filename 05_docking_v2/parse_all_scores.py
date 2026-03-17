#!/usr/bin/env python3
"""
Parse docking scores from all protocols:
- Uni-Dock naive: PDBQT REMARK VINA RESULT lines
- Uni-Dock skill: same
- DiffDock naive: confidence_scores.txt (rank 1)
- DiffDock skill: confidence_scores.txt (rank 1)

Outputs normalized CSVs: compound_id, best_score, engine, protocol
Convention: higher score = better (more likely active)
- Uni-Dock: negate raw score (more negative raw = better → higher negated)
- DiffDock: confidence is already "higher = better"
"""

import csv
import re
from pathlib import Path

BASE = Path(__file__).parent
TMP_BASE = Path("/home/farmasi/vina_bench_tmp/v2")
OUTPUT_DIR = BASE


def parse_unidock_results(results_dir):
    """Parse Uni-Dock PDBQT output files → {cid: best_score}"""
    scores = {}
    n_outliers = 0
    results_path = Path(results_dir)
    if not results_path.exists():
        print(f"  WARNING: Directory not found: {results_path}")
        return scores

    for pdbqt_file in sorted(results_path.glob("*.pdbqt")):
        cid = pdbqt_file.stem.removesuffix("_out")
        file_scores = []
        with open(pdbqt_file) as f:
            for line in f:
                if line.startswith("REMARK VINA RESULT:"):
                    parts = line.strip().split()
                    try:
                        s = float(parts[3])
                        # Filter corrupted scores: valid Vina range -30 to 0 kcal/mol
                        if -30.0 <= s <= 0.0:
                            file_scores.append(s)
                        else:
                            n_outliers += 1
                    except (IndexError, ValueError):
                        pass
        if file_scores:
            scores[cid] = min(file_scores)  # Most negative = best binding

    if n_outliers > 0:
        print(f"  WARNING: Filtered {n_outliers} corrupted score lines (|score| > 30 or positive)")
    return scores


def parse_diffdock_results(results_dir):
    """
    Parse DiffDock confidence scores.
    DiffDock embeds confidence in filename: rank1_confidence-1.87.sdf
    Returns {cid: rank1_confidence}  (higher = better)
    """
    scores = {}
    results_path = Path(results_dir)
    if not results_path.exists():
        print(f"  WARNING: Directory not found: {results_path}")
        return scores

    for cid_dir in sorted(results_path.iterdir()):
        if not cid_dir.is_dir():
            continue
        cid = cid_dir.name

        # Primary: parse confidence from rank1_confidence*.sdf filename
        for sdf_file in cid_dir.glob("rank1_confidence*.sdf"):
            m = re.search(r"rank1_confidence([-\d.]+)\.sdf", sdf_file.name)
            if m:
                try:
                    scores[cid] = float(m.group(1))
                except ValueError:
                    pass
            break

        if cid in scores:
            continue

        # Fallback: confidence_scores.txt (some DiffDock versions)
        conf_file = cid_dir / "confidence_scores.txt"
        if conf_file.exists():
            with open(conf_file) as f:
                lines = [l.strip() for l in f if l.strip()]
            if lines:
                try:
                    scores[cid] = float(lines[0])
                    continue
                except ValueError:
                    pass

        # Last resort: rank1.sdf REMARK field
        rank1_sdf = cid_dir / "rank1.sdf"
        if rank1_sdf.exists():
            with open(rank1_sdf) as f:
                for line in f:
                    if "confidence" in line.lower():
                        m = re.search(r"[-\d.]+", line)
                        if m:
                            try:
                                scores[cid] = float(m.group())
                                break
                            except ValueError:
                                pass

    return scores


def save_scores(scores, output_csv, engine, protocol, negate=False):
    """Save scores to CSV. If negate=True, flip sign so higher=better."""
    rows = []
    for cid, score in sorted(scores.items()):
        normalized = -score if negate else score
        rows.append({"compound_id": cid, "best_score": normalized, "raw_score": score,
                     "engine": engine, "protocol": protocol})

    with open(output_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["compound_id", "best_score", "raw_score",
                                                "engine", "protocol"])
        writer.writeheader()
        writer.writerows(rows)

    if rows:
        scores_vals = [r["best_score"] for r in rows]
        print(f"  {len(rows)} compounds, score range: {min(scores_vals):.3f} to {max(scores_vals):.3f}")
    else:
        print(f"  0 compounds (no results yet)")
    return rows


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Parsing Uni-Dock naive scores...")
    ud_naive = parse_unidock_results(TMP_BASE / "naive" / "results")
    save_scores(ud_naive, BASE / "unidock_naive" / "scores_naive_v2.csv",
                "unidock", "naive", negate=True)  # negate: more negative raw = better

    print("Parsing Uni-Dock skill scores...")
    ud_skill = parse_unidock_results(TMP_BASE / "skill")
    save_scores(ud_skill, BASE / "unidock_skill" / "scores_skill_v2.csv",
                "unidock", "skill", negate=True)

    print("Parsing DiffDock naive scores...")
    dd_naive = parse_diffdock_results(TMP_BASE / "diffdock_naive")
    save_scores(dd_naive, BASE / "diffdock_naive" / "scores_naive_v2.csv",
                "diffdock", "naive", negate=False)  # DiffDock: higher=better already

    print("Parsing DiffDock skill scores...")
    dd_skill = parse_diffdock_results(TMP_BASE / "diffdock_skill")
    save_scores(dd_skill, BASE / "diffdock_skill" / "scores_skill_v2.csv",
                "diffdock", "skill", negate=False)

    # Summary
    print("\n=== Score Parsing Summary ===")
    for name, d in [("Uni-Dock naive", ud_naive), ("Uni-Dock skill", ud_skill),
                    ("DiffDock naive", dd_naive), ("DiffDock skill", dd_skill)]:
        print(f"  {name}: {len(d)} compounds")


if __name__ == "__main__":
    main()
