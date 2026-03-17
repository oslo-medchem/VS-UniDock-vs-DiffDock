#!/usr/bin/env python3
"""
Compute comprehensive VS metrics for benchmark v2.
Top-tier metrics for Bioinformatics Application Notes (2024 standard).

Discriminative metrics:
  - ROC AUC + Hanley-McNeil SE + 95% CI
  - BEDROC (α=20, α=80.5, α=100): exponential early recognition weight
  - EF 0.5%, EF 1%, EF 2%, EF 5%, EF 10%: enrichment factors
  - LogAUC (Mysinger 2012): semi-log ROC metric
  - AUPRC / AP: average precision at all thresholds
  - pROC AUC at 1%, 5%, 10%, 20% FPR: partial ROC
  - Calibration: Brier score variant (precision at X%)
  - MCC at optimal threshold
  - Coverage: fraction of actives recovered in top 1%, 5%, 10%

Protocols evaluated:
  - Uni-Dock naive, Uni-Dock skill
  - DiffDock naive, DiffDock skill
"""

import csv
import json
import numpy as np
from pathlib import Path

from sklearn.metrics import (
    roc_auc_score, roc_curve, precision_recall_curve, auc,
    average_precision_score, matthews_corrcoef
)
from rdkit.ML.Scoring import Scoring as RDKitScoring

BASE = Path(__file__).parent.parent
LABELS_CSV = BASE / "03_library_preparation_v2" / "library_labels_v2.csv"
SCORES = {
    "unidock_naive": BASE / "05_docking_v2" / "unidock_naive" / "scores_naive_v2.csv",
    "unidock_skill": BASE / "05_docking_v2" / "unidock_skill" / "scores_skill_v2.csv",
    "diffdock_naive": BASE / "05_docking_v2" / "diffdock_naive" / "scores_naive_v2.csv",
    "diffdock_skill": BASE / "05_docking_v2" / "diffdock_skill" / "scores_skill_v2.csv",
}
OUTPUT_DIR = Path(__file__).parent / "results"

ACTIVES_CSV_V2 = BASE / "01_active_curation_v2" / "actives_curated_v2.csv"
DECOYS_CSV_V2 = BASE / "02_decoy_generation_v2" / "decoys_curated_v2.csv"


def load_labels():
    labels = {}
    with open(LABELS_CSV) as f:
        for row in csv.DictReader(f):
            labels[row["compound_id"]] = 1 if row["label"] == "active" else 0
    return labels


def load_scores(score_csv):
    """Load scores. best_score is already normalized: higher = better."""
    scores = {}
    if not Path(score_csv).exists():
        return scores
    with open(score_csv) as f:
        for row in csv.DictReader(f):
            scores[row["compound_id"]] = float(row["best_score"])
    return scores


# ── Core metric functions ─────────────────────────────────────────────────────

def calc_bedroc(y_true, y_score, alpha=80.5):
    """BEDROC using RDKit. y_score higher = better."""
    order = np.argsort(-y_score)
    sorted_data = [[float(y_score[i]), int(y_true[i])] for i in order]
    return RDKitScoring.CalcBEDROC(sorted_data, col=1, alpha=alpha)


def calc_rie(y_true, y_score, alpha=80.5):
    """Relative Initial Enhancement (Truchon & Bayly 2007)."""
    order = np.argsort(-y_score)
    sorted_data = [[float(y_score[i]), int(y_true[i])] for i in order]
    return RDKitScoring.CalcRIE(sorted_data, col=1, alpha=alpha)


def calc_enrichment_factor(y_true, y_score, fraction):
    n = len(y_true)
    n_actives = sum(y_true)
    if n_actives == 0:
        return 0.0
    order = np.argsort(-y_score)
    y_sorted = np.array(y_true)[order]
    n_top = max(1, int(n * fraction))
    actives_in_top = np.sum(y_sorted[:n_top])
    expected = n_actives * fraction
    return float(actives_in_top / expected) if expected > 0 else 0.0


def calc_coverage(y_true, y_score, fraction):
    """Fraction of actives recovered in top fraction% of library."""
    n = len(y_true)
    n_actives = sum(y_true)
    if n_actives == 0:
        return 0.0
    order = np.argsort(-y_score)
    y_sorted = np.array(y_true)[order]
    n_top = max(1, int(n * fraction))
    return float(np.sum(y_sorted[:n_top]) / n_actives)


def calc_logauc(y_true, y_score):
    """LogAUC (Mysinger 2012): AUC under semi-log ROC from 0.1% to 100% FPR."""
    fpr, tpr, _ = roc_curve(y_true, y_score)
    log_min = 0.001
    mask = fpr >= log_min
    if not np.any(mask):
        return 0.0
    fpr_log = fpr[mask]
    tpr_log = tpr[mask]
    if len(fpr_log) < 2:
        return 0.0
    log_fpr = np.log10(fpr_log)
    log_auc = np.trapezoid(tpr_log, log_fpr)
    log_range = np.log10(1.0) - np.log10(log_min)
    return float(log_auc / log_range)


def calc_auprc(y_true, y_score):
    """Average Precision (= AUPRC)."""
    return float(average_precision_score(y_true, y_score))


def calc_proc_auc(y_true, y_score, max_fpr=0.20):
    """Partial ROC AUC from 0 to max_fpr."""
    return float(roc_auc_score(y_true, y_score, max_fpr=max_fpr))


def calc_mcc_optimal(y_true, y_score):
    """MCC at optimal decision threshold (maximizes MCC)."""
    best_mcc = -1.0
    thresholds = np.unique(y_score)
    for t in thresholds:
        y_pred = (y_score >= t).astype(int)
        try:
            mcc = matthews_corrcoef(y_true, y_pred)
            if mcc > best_mcc:
                best_mcc = mcc
        except Exception:
            pass
    return float(best_mcc)


def calc_precision_at_top(y_true, y_score, k):
    """Precision (PPV) in top k compounds."""
    order = np.argsort(-y_score)
    y_sorted = np.array(y_true)[order]
    return float(np.sum(y_sorted[:k]) / k) if k > 0 else 0.0


def hanley_mcneil_se(auc_val, n_pos, n_neg):
    """Hanley & McNeil (1982) SE of AUC."""
    if n_pos * n_neg == 0:
        return np.nan
    q1 = auc_val / (2 - auc_val)
    q2 = 2 * auc_val**2 / (1 + auc_val)
    se = np.sqrt(
        (auc_val * (1 - auc_val) + (n_pos - 1) * (q1 - auc_val**2)
         + (n_neg - 1) * (q2 - auc_val**2))
        / (n_pos * n_neg)
    )
    return float(se)


# ── Main compute function ─────────────────────────────────────────────────────

def compute_all_metrics(y_true, y_score, name):
    """Compute full top-tier metric suite for one protocol."""
    y_true = np.array(y_true, dtype=int)
    y_score = np.array(y_score, dtype=float)
    n = len(y_true)
    n_pos = int(y_true.sum())
    n_neg = int(n - n_pos)

    # Core AUC
    auc_val = float(roc_auc_score(y_true, y_score))
    se = hanley_mcneil_se(auc_val, n_pos, n_neg)

    # BEDROC — three alpha values (20 = loose, 80.5 = standard, 100 = strict early)
    bedroc_20  = calc_bedroc(y_true, y_score, alpha=20.0)
    bedroc_805 = calc_bedroc(y_true, y_score, alpha=80.5)
    bedroc_100 = calc_bedroc(y_true, y_score, alpha=100.0)

    # RIE (α=80.5)
    rie_805 = calc_rie(y_true, y_score, alpha=80.5)

    # Enrichment factors
    ef05  = calc_enrichment_factor(y_true, y_score, 0.005)
    ef1   = calc_enrichment_factor(y_true, y_score, 0.01)
    ef2   = calc_enrichment_factor(y_true, y_score, 0.02)
    ef5   = calc_enrichment_factor(y_true, y_score, 0.05)
    ef10  = calc_enrichment_factor(y_true, y_score, 0.10)

    # Coverage (recall at top %)
    cov1  = calc_coverage(y_true, y_score, 0.01)
    cov5  = calc_coverage(y_true, y_score, 0.05)
    cov10 = calc_coverage(y_true, y_score, 0.10)

    # LogAUC
    logauc = calc_logauc(y_true, y_score)

    # AUPRC / Average Precision
    auprc = calc_auprc(y_true, y_score)

    # Partial ROC AUC at multiple FPR cutoffs
    proc_1  = calc_proc_auc(y_true, y_score, max_fpr=0.01)
    proc_5  = calc_proc_auc(y_true, y_score, max_fpr=0.05)
    proc_10 = calc_proc_auc(y_true, y_score, max_fpr=0.10)
    proc_20 = calc_proc_auc(y_true, y_score, max_fpr=0.20)

    # ROC and PR curves for figures
    fpr, tpr, _ = roc_curve(y_true, y_score)
    prec, rec, _ = precision_recall_curve(y_true, y_score)

    # Precision at absolute compound counts
    n_top_10 = max(1, int(n * 0.001))   # top 0.1%
    n_top_100 = max(1, int(n * 0.01))   # top 1%
    p_top10  = calc_precision_at_top(y_true, y_score, n_top_10)
    p_top100 = calc_precision_at_top(y_true, y_score, n_top_100)

    # MCC at optimal threshold (computationally expensive for large sets — sample)
    # Limit to 2000 unique threshold values for speed
    sorted_scores = np.sort(np.unique(y_score))
    if len(sorted_scores) > 2000:
        step = len(sorted_scores) // 2000
        sorted_scores = sorted_scores[::step]
    mcc_opt = -1.0
    for t in sorted_scores:
        y_pred = (y_score >= t).astype(int)
        try:
            mcc = matthews_corrcoef(y_true, y_pred)
            if mcc > mcc_opt:
                mcc_opt = mcc
        except Exception:
            pass

    # Random baseline comparison (fraction of actives)
    base_rate = n_pos / n

    metrics = {
        "name": name,
        "n_compounds": n,
        "n_actives": n_pos,
        "n_decoys": n_neg,
        "active_rate": float(base_rate),
        # AUC
        "AUC": auc_val,
        "AUC_SE": se,
        "AUC_95CI_low": auc_val - 1.96 * se,
        "AUC_95CI_high": auc_val + 1.96 * se,
        # BEDROC
        "BEDROC_a20":  float(bedroc_20),
        "BEDROC_a805": float(bedroc_805),
        "BEDROC_a100": float(bedroc_100),
        "RIE_a805": float(rie_805),
        # EF
        "EF05pct": float(ef05),
        "EF1pct":  float(ef1),
        "EF2pct":  float(ef2),
        "EF5pct":  float(ef5),
        "EF10pct": float(ef10),
        # Coverage (recall)
        "Recall_1pct":  float(cov1),
        "Recall_5pct":  float(cov5),
        "Recall_10pct": float(cov10),
        # LogAUC
        "LogAUC": float(logauc),
        # AUPRC / AP
        "AUPRC": float(auprc),
        # Partial ROC
        "pROC_AUC_1pct":  float(proc_1),
        "pROC_AUC_5pct":  float(proc_5),
        "pROC_AUC_10pct": float(proc_10),
        "pROC_AUC_20pct": float(proc_20),
        # Precision
        "Precision_top01pct": float(p_top10),
        "Precision_top1pct":  float(p_top100),
        # MCC
        "MCC_optimal": float(mcc_opt),
        # Curves (for figures)
        "roc_fpr": fpr.tolist(),
        "roc_tpr": tpr.tolist(),
        "pr_precision": prec.tolist(),
        "pr_recall": rec.tolist(),
    }

    print(f"\n{'='*55}")
    print(f"  {name}")
    print(f"{'='*55}")
    print(f"  N = {n} ({n_pos} actives [{100*base_rate:.1f}%], {n_neg} decoys)")
    print(f"  ROC AUC = {auc_val:.4f} ± {se:.4f}  "
          f"(95% CI: {auc_val-1.96*se:.4f}–{auc_val+1.96*se:.4f})")
    print(f"  BEDROC α=20    = {bedroc_20:.4f}")
    print(f"  BEDROC α=80.5  = {bedroc_805:.4f}")
    print(f"  BEDROC α=100   = {bedroc_100:.4f}")
    print(f"  RIE (α=80.5)   = {rie_805:.4f}")
    print(f"  EF 0.5%  = {ef05:.2f}    EF 1%  = {ef1:.2f}")
    print(f"  EF 2%    = {ef2:.2f}    EF 5%  = {ef5:.2f}    EF 10% = {ef10:.2f}")
    print(f"  Recall@1% = {cov1:.4f}   @5% = {cov5:.4f}   @10% = {cov10:.4f}")
    print(f"  LogAUC  = {logauc:.4f}")
    print(f"  AUPRC   = {auprc:.4f}")
    print(f"  pROC@1% = {proc_1:.4f}  @5% = {proc_5:.4f}  @10% = {proc_10:.4f}  @20% = {proc_20:.4f}")
    print(f"  Precision@top1% = {p_top100:.4f}")
    print(f"  MCC (optimal)   = {mcc_opt:.4f}")

    return metrics


# ── 1D property controls ──────────────────────────────────────────────────────

def compute_1d_controls(labels):
    """Compute 1D property ranking as controls (should be ~random)."""
    props = {}
    for csv_path, label_val in [(ACTIVES_CSV_V2, 1), (DECOYS_CSV_V2, 0)]:
        if not csv_path.exists():
            continue
        try:
            with open(csv_path) as f:
                for row in csv.DictReader(f):
                    cid = row.get("compound_id")
                    if not cid:
                        continue
                    props[cid] = {
                        "MW":    float(row.get("MW", 0) or 0),
                        "LogP":  float(row.get("LogP", 0) or 0),
                        "label": label_val,
                    }
        except Exception as e:
            print(f"  Warning reading {csv_path.name}: {e}")

    cids = sorted(c for c in labels if c in props)
    if not cids:
        return {}

    yt = [labels[c] for c in cids]
    controls = {}
    for prop_name in ["MW", "LogP"]:
        vals = [props[cid][prop_name] for cid in cids]
        try:
            auc_pos = roc_auc_score(yt, vals)
            auc_neg = roc_auc_score(yt, [-v for v in vals])
            controls[f"{prop_name}_AUC"] = float(max(auc_pos, auc_neg))
            print(f"  1D control {prop_name}: AUC = {controls[prop_name+'_AUC']:.4f}")
        except Exception as e:
            controls[f"{prop_name}_AUC"] = None

    return controls


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    labels = load_labels()
    all_scores = {name: load_scores(path) for name, path in SCORES.items()}

    # Report availability
    print("=== Protocol data availability ===")
    for name, scores in all_scores.items():
        print(f"  {name}: {len(scores)} compounds scored")

    available = {n: s for n, s in all_scores.items() if len(s) > 0}
    if not available:
        print("ERROR: No score data found. Run docking first.")
        return

    all_metrics = {}

    for name, scores in available.items():
        cids = sorted(set(labels.keys()) & set(scores.keys()))
        if len(cids) < 100:
            print(f"WARNING: Too few common compounds for {name} ({len(cids)})")
            continue
        y_true = [labels[c] for c in cids]
        y_score = [scores[c] for c in cids]
        metrics = compute_all_metrics(y_true, y_score, name)
        all_metrics[name] = metrics

        # Save individual metrics (exclude large curve arrays)
        metrics_clean = {k: v for k, v in metrics.items()
                         if k not in ("roc_fpr", "roc_tpr", "pr_precision", "pr_recall")}
        with open(OUTPUT_DIR / f"metrics_{name}.json", "w") as f:
            json.dump(metrics_clean, f, indent=2)

        # Save ROC/PR curves separately
        with open(OUTPUT_DIR / f"roc_{name}.json", "w") as f:
            json.dump({"fpr": metrics["roc_fpr"], "tpr": metrics["roc_tpr"]}, f)
        with open(OUTPUT_DIR / f"pr_{name}.json", "w") as f:
            json.dump({"precision": metrics["pr_precision"], "recall": metrics["pr_recall"]}, f)

    # 1D property controls
    print("\n=== 1D Property Controls ===")
    controls = compute_1d_controls(labels)

    # Random baseline (permutation)
    rng = np.random.RandomState(42)
    cids_all = sorted(labels.keys())
    yt_all = np.array([labels[c] for c in cids_all])
    random_aucs = [roc_auc_score(yt_all, rng.randn(len(yt_all))) for _ in range(100)]
    random_auc_mean = float(np.mean(random_aucs))
    random_auc_std  = float(np.std(random_aucs))
    print(f"  Random baseline AUC = {random_auc_mean:.4f} ± {random_auc_std:.4f} (n=100)")
    controls["random_AUC_mean"] = random_auc_mean
    controls["random_AUC_std"]  = random_auc_std
    # Backwards compat
    controls["random_AUC"] = random_auc_mean

    # Pairwise comparisons
    print("\n=== Protocol Comparisons ===")
    comparisons = {}
    protocol_pairs = [
        ("unidock_naive", "unidock_skill", "unidock_naive_vs_skill"),
        ("diffdock_naive", "diffdock_skill", "diffdock_naive_vs_skill"),
        ("unidock_skill", "diffdock_skill", "unidock_vs_diffdock_skill"),
        ("unidock_naive", "diffdock_naive", "unidock_vs_diffdock_naive"),
    ]
    for a, b, pair_name in protocol_pairs:
        if a in all_metrics and b in all_metrics:
            delta_auc    = all_metrics[b]["AUC"] - all_metrics[a]["AUC"]
            delta_bedroc = all_metrics[b]["BEDROC_a805"] - all_metrics[a]["BEDROC_a805"]
            delta_auprc  = all_metrics[b]["AUPRC"] - all_metrics[a]["AUPRC"]
            delta_ef1    = all_metrics[b]["EF1pct"] - all_metrics[a]["EF1pct"]
            delta_logauc = all_metrics[b]["LogAUC"] - all_metrics[a]["LogAUC"]
            comparisons[pair_name] = {
                "delta_AUC": delta_auc,
                "delta_BEDROC_a805": delta_bedroc,
                "delta_AUPRC": delta_auprc,
                "delta_EF1pct": delta_ef1,
                "delta_LogAUC": delta_logauc,
            }
            print(f"  {b} vs {a}:")
            print(f"    ΔAUC={delta_auc:+.4f}  ΔBEDROC={delta_bedroc:+.4f}  "
                  f"ΔEF1%={delta_ef1:+.2f}  ΔAUPRC={delta_auprc:+.4f}")

    # Save full summary
    summary = {
        "metrics": {k: {kk: vv for kk, vv in v.items()
                        if kk not in ("roc_fpr", "roc_tpr", "pr_precision", "pr_recall")}
                    for k, v in all_metrics.items()},
        "comparisons": comparisons,
        "controls": controls,
    }
    with open(OUTPUT_DIR / "summary_v2.json", "w") as f:
        json.dump(summary, f, indent=2)

    # Write CSV summary for easy review
    metric_keys = [
        "AUC", "AUC_SE", "AUC_95CI_low", "AUC_95CI_high",
        "BEDROC_a20", "BEDROC_a805", "BEDROC_a100", "RIE_a805",
        "EF05pct", "EF1pct", "EF2pct", "EF5pct", "EF10pct",
        "Recall_1pct", "Recall_5pct", "Recall_10pct",
        "LogAUC", "AUPRC",
        "pROC_AUC_1pct", "pROC_AUC_5pct", "pROC_AUC_10pct", "pROC_AUC_20pct",
        "Precision_top01pct", "Precision_top1pct", "MCC_optimal",
        "n_compounds", "n_actives", "n_decoys",
    ]
    with open(OUTPUT_DIR / "metrics_all.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["protocol"] + metric_keys)
        writer.writeheader()
        for name, m in all_metrics.items():
            row = {"protocol": name}
            for k in metric_keys:
                row[k] = m.get(k, "")
            writer.writerow(row)

    print(f"\nAll results saved to {OUTPUT_DIR}")
    print(f"Summary CSV: {OUTPUT_DIR / 'metrics_all.csv'}")


if __name__ == "__main__":
    main()
