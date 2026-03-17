#!/usr/bin/env python3
"""
Comprehensive statistical analysis v2 for VS benchmark.

Methods (publication-ready):
1.  BCa bootstrap CI (10,000 iter) for every key metric
2.  Paired BCa bootstrap: naive vs skill within each engine (AUC + BEDROC + EF1%)
3.  DeLong test: all pairwise AUC comparisons (6 pairs, inter- and intra-engine)
4.  Permutation test: H0: AUC = 0.5 (one-sided, 10,000 permutations)
5.  Wilcoxon signed-rank test on paired score distributions (common compounds)
6.  Mann-Whitney U / Rank-biserial correlation (effect size)
7.  Cohen's h: effect size for paired AUC differences
8.  Cliff's delta: non-parametric effect size for score distributions
9.  Multiple testing correction: Bonferroni & Benjamini-Hochberg (BH/FDR)
10. Hanley-McNeil standard error for individual AUC estimates
11. Net Reclassification Improvement (NRI) — categorical & continuous
12. Integrated Discrimination Improvement (IDI)
13. Gini coefficient (2×AUC − 1)
14. All-pairs comparison matrix (6 unique pairs from 4 protocols)
"""

import csv
import json
import numpy as np
from pathlib import Path
from scipy import stats as scipy_stats
from scipy.stats import (
    wilcoxon, mannwhitneyu, norm, chi2, rankdata
)
from sklearn.metrics import roc_auc_score

BASE = Path(__file__).parent.parent
LABELS_CSV = BASE / "03_library_preparation_v2" / "library_labels_v2.csv"
SCORES = {
    "unidock_naive": BASE / "05_docking_v2" / "unidock_naive" / "scores_naive_v2.csv",
    "unidock_skill": BASE / "05_docking_v2" / "unidock_skill" / "scores_skill_v2.csv",
    "diffdock_naive": BASE / "05_docking_v2" / "diffdock_naive" / "scores_naive_v2.csv",
    "diffdock_skill": BASE / "05_docking_v2" / "diffdock_skill" / "scores_skill_v2.csv",
}
OUTPUT_DIR = Path(__file__).parent / "results"

N_BOOTSTRAP = 10_000
N_PERMUTATION = 10_000
SEED = 42
ALPHA = 0.05  # significance level


# ─────────────────────────────────────────
# Data loading
# ─────────────────────────────────────────

def load_labels():
    labels = {}
    with open(LABELS_CSV) as f:
        for row in csv.DictReader(f):
            labels[row["compound_id"]] = 1 if row["label"] == "active" else 0
    return labels


def load_scores(score_csv):
    scores = {}
    if not Path(score_csv).exists():
        return scores
    with open(score_csv) as f:
        for row in csv.DictReader(f):
            scores[row["compound_id"]] = float(row["best_score"])
    return scores


# ─────────────────────────────────────────
# Metric functions (mirrors compute_metrics_v2)
# ─────────────────────────────────────────

def calc_bedroc(y_true, y_score, alpha=80.5):
    """BEDROC (Truchon & Bayly, 2007)."""
    n = len(y_true)
    ra = float(np.sum(y_true)) / n
    if ra == 0.0 or ra == 1.0:
        return np.nan
    order = np.argsort(y_score)[::-1]
    y_sorted = y_true[order]
    ri = (np.arange(1, n + 1) / n)
    s_alpha = np.sum(y_sorted * np.exp(-alpha * ri))
    ri_ht = ra * (1 - np.exp(-alpha)) / (np.exp(alpha / n) - 1)
    bedroc = s_alpha / ri_ht * np.sinh(alpha / 2) / (np.cosh(alpha / 2) - np.cosh(alpha / 2 - alpha * ra)) + 1 / (1 - np.exp(alpha * (1 - ra)))
    return float(np.clip(bedroc, 0, 1))


def calc_ef(y_true, y_score, fraction=0.01):
    """Enrichment Factor at given fraction of library."""
    n = len(y_true)
    n_actives = int(np.sum(y_true))
    n_top = max(1, int(np.ceil(n * fraction)))
    order = np.argsort(y_score)[::-1]
    n_active_top = int(np.sum(y_true[order[:n_top]]))
    random_expected = fraction * n_actives
    if random_expected < 1e-10:
        return np.nan
    return n_active_top / random_expected


def calc_logauc(y_true, y_score):
    """LogAUC — area under the semi-log ROC curve (FPR 0.1%–100%)."""
    from sklearn.metrics import roc_curve
    fpr, tpr, _ = roc_curve(y_true, y_score)
    fpr_min = 0.001
    mask = fpr >= fpr_min
    if mask.sum() < 2:
        return np.nan
    fpr_m = fpr[mask]
    tpr_m = tpr[mask]
    log_fpr = np.log10(fpr_m / fpr_min)
    log_max = np.log10(1.0 / fpr_min)
    return float(np.trapz(tpr_m, log_fpr) / log_max)


def calc_auprc(y_true, y_score):
    """Area under precision-recall curve (average precision)."""
    from sklearn.metrics import average_precision_score
    return float(average_precision_score(y_true, y_score))


def auc_fn(y_true, y_score):
    return float(roc_auc_score(y_true, y_score))


def bedroc_a805_fn(y_true, y_score):
    return calc_bedroc(y_true, y_score, alpha=80.5)


def ef1_fn(y_true, y_score):
    return calc_ef(y_true, y_score, fraction=0.01)


def logauc_fn(y_true, y_score):
    return calc_logauc(y_true, y_score)


def auprc_fn(y_true, y_score):
    return calc_auprc(y_true, y_score)


# ─────────────────────────────────────────
# 1. BCa bootstrap CI
# ─────────────────────────────────────────

def bootstrap_ci_bca(y_true, y_score, stat_fn, n_iter=N_BOOTSTRAP, seed=SEED):
    """BCa bootstrap 95% confidence interval."""
    rng = np.random.RandomState(seed)
    n = len(y_true)
    y_true = np.asarray(y_true, dtype=float)
    y_score = np.asarray(y_score, dtype=float)

    theta_hat = stat_fn(y_true, y_score)

    boot = []
    for _ in range(n_iter):
        idx = rng.choice(n, n, replace=True)
        yt, ys = y_true[idx], y_score[idx]
        if yt.sum() == 0 or yt.sum() == n:
            continue
        try:
            v = stat_fn(yt, ys)
            if np.isfinite(v):
                boot.append(v)
        except Exception:
            pass

    boot = np.array(boot)
    if len(boot) < 100:
        return {"estimate": float(theta_hat) if np.isfinite(theta_hat) else None,
                "ci_low": None, "ci_high": None, "n_valid": len(boot)}

    # Bias correction z0
    z0_prop = float(np.mean(boot < theta_hat))
    z0_val = norm.ppf(np.clip(z0_prop, 1e-10, 1 - 1e-10))

    # Acceleration via jackknife (max 500 for speed)
    jack = []
    idx_lim = min(n, 500)
    for i in range(idx_lim):
        mask = np.ones(n, bool)
        mask[i] = False
        yt_j, ys_j = y_true[mask], y_score[mask]
        if yt_j.sum() == 0 or yt_j.sum() == len(yt_j):
            continue
        try:
            v = stat_fn(yt_j, ys_j)
            if np.isfinite(v):
                jack.append(v)
        except Exception:
            pass

    if len(jack) > 2:
        jm = np.mean(jack)
        num = np.sum((jm - jack) ** 3)
        denom = 6 * (np.sum((jm - jack) ** 2) ** 1.5)
        a_hat = float(num / denom) if abs(denom) > 1e-12 else 0.0
    else:
        a_hat = 0.0

    def bca_quantile(p):
        zp = norm.ppf(p)
        return norm.cdf(z0_val + (z0_val + zp) / (1 - a_hat * (z0_val + zp)))

    a1 = bca_quantile(0.025)
    a2 = bca_quantile(0.975)
    ci_low = float(np.percentile(boot, np.clip(a1 * 100, 0, 100)))
    ci_high = float(np.percentile(boot, np.clip(a2 * 100, 0, 100)))

    return {
        "estimate": float(theta_hat) if np.isfinite(theta_hat) else None,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "n_valid": len(boot),
        "z0": z0_val,
        "a_hat": a_hat,
    }


# ─────────────────────────────────────────
# 2. Hanley-McNeil SE for single AUC
# ─────────────────────────────────────────

def hanley_mcneil_se(auc, n_pos, n_neg):
    """
    Hanley & McNeil (1982) standard error for a single AUC.
    Returns SE(AUC).
    """
    Q1 = auc / (2 - auc)
    Q2 = 2 * auc ** 2 / (1 + auc)
    var = (auc * (1 - auc) + (n_pos - 1) * (Q1 - auc**2) + (n_neg - 1) * (Q2 - auc**2)) / (n_pos * n_neg)
    return float(np.sqrt(max(var, 0)))


# ─────────────────────────────────────────
# 3. Permutation test (H0: AUC = 0.5)
# ─────────────────────────────────────────

def permutation_test_auc(y_true, y_score, n_perm=N_PERMUTATION, seed=SEED):
    """
    One-sided permutation test: H0: AUC ≤ 0.5 (random).
    Permutes labels, computes null AUC distribution.
    p-value = P(AUC_null ≥ AUC_obs)
    """
    rng = np.random.RandomState(seed)
    y_true = np.asarray(y_true, dtype=float)
    y_score = np.asarray(y_score, dtype=float)

    obs_auc = roc_auc_score(y_true, y_score)
    null_aucs = []
    for _ in range(n_perm):
        y_perm = rng.permutation(y_true)
        if y_perm.sum() == 0 or y_perm.sum() == len(y_perm):
            continue
        null_aucs.append(roc_auc_score(y_perm, y_score))

    null_aucs = np.array(null_aucs)
    p_value = float(np.mean(null_aucs >= obs_auc))
    return {
        "observed_AUC": float(obs_auc),
        "null_AUC_mean": float(np.mean(null_aucs)),
        "null_AUC_std": float(np.std(null_aucs)),
        "p_value_one_sided": p_value,
        "n_permutations": len(null_aucs),
    }


# ─────────────────────────────────────────
# 4. DeLong test (fast implementation)
# ─────────────────────────────────────────

def _compute_midrank(x):
    J = np.argsort(x)
    Z = x[J]
    N = len(x)
    T = np.zeros(N, dtype=float)
    i = 0
    while i < N:
        j = i
        while j < N and Z[j] == Z[i]:
            j += 1
        T[i:j] = 0.5 * (i + j - 1)
        i = j
    T2 = np.empty(N, dtype=float)
    T2[J] = T + 1
    return T2


def _fast_delong(predictions_t, label_1_count):
    """Sun & Xu (2014) fast DeLong covariance computation."""
    m = label_1_count
    n = predictions_t.shape[1] - m
    k = predictions_t.shape[0]
    pos = predictions_t[:, :m]
    neg = predictions_t[:, m:]

    tx = np.empty([k, m], dtype=float)
    ty = np.empty([k, n], dtype=float)
    tz = np.empty([k, m + n], dtype=float)
    for r in range(k):
        tx[r] = _compute_midrank(pos[r])
        ty[r] = _compute_midrank(neg[r])
        tz[r] = _compute_midrank(predictions_t[r])

    aucs = (tz[:, :m].sum(1) - tx.sum(1)) / (m * n)
    v01 = (tz[:, :m] - tx) / n
    v10 = 1.0 - (tz[:, m:] - ty) / m

    # Handle k=1 (single classifier)
    if k == 1:
        sx = np.var(v01[0], ddof=1)
        sy = np.var(v10[0], ddof=1)
        cov = np.array([[sx / m + sy / n]])
    else:
        sx = np.cov(v01)
        sy = np.cov(v10)
        cov = sx / m + sy / n
    return aucs, cov


def delong_test(y_true, score_a, score_b):
    """
    DeLong et al. (1988) test for two correlated AUCs.
    Returns z-statistic and two-sided p-value.
    """
    y_true = np.asarray(y_true, dtype=float)
    score_a = np.asarray(score_a, dtype=float)
    score_b = np.asarray(score_b, dtype=float)

    sort_idx = np.argsort(y_true)[::-1]
    label_1_count = int(y_true.sum())
    preds_t = np.vstack([score_a[sort_idx], score_b[sort_idx]])
    aucs, cov = _fast_delong(preds_t, label_1_count)

    L = np.array([[1, -1]])
    se = float(np.sqrt(np.clip((L @ cov @ L.T)[0, 0], 0, None)))
    diff = float(aucs[1] - aucs[0])
    z = diff / se if se > 1e-15 else 0.0
    p = float(2 * norm.sf(abs(z)))

    return {
        "AUC_A": float(aucs[0]),
        "AUC_B": float(aucs[1]),
        "delta_AUC": diff,
        "SE": se,
        "z_statistic": z,
        "p_value_two_sided": p,
    }


# ─────────────────────────────────────────
# 5. Paired bootstrap for any metric (AUC, BEDROC, EF1%)
# ─────────────────────────────────────────

def paired_bootstrap(y_true, score_a, score_b, stat_fn,
                     n_iter=N_BOOTSTRAP, seed=SEED):
    """
    Paired BCa bootstrap for stat_fn(score_b) − stat_fn(score_a).
    Returns delta, 95% CI, one-sided and two-sided p-values.
    """
    rng = np.random.RandomState(seed)
    n = len(y_true)
    y_true = np.asarray(y_true, dtype=float)
    score_a = np.asarray(score_a, dtype=float)
    score_b = np.asarray(score_b, dtype=float)

    obs_delta = stat_fn(y_true, score_b) - stat_fn(y_true, score_a)

    deltas = []
    for _ in range(n_iter):
        idx = rng.choice(n, n, replace=True)
        yt = y_true[idx]
        sa, sb = score_a[idx], score_b[idx]
        if yt.sum() == 0 or yt.sum() == n:
            continue
        try:
            d = stat_fn(yt, sb) - stat_fn(yt, sa)
            if np.isfinite(d):
                deltas.append(d)
        except Exception:
            pass

    deltas = np.array(deltas)
    p1 = float(np.mean(deltas <= 0))  # P(skill not better)
    p2 = float(2 * min(p1, 1 - p1))

    return {
        "metric_A": float(stat_fn(y_true, score_a)),
        "metric_B": float(stat_fn(y_true, score_b)),
        "delta_obs": float(obs_delta),
        "bootstrap_mean_delta": float(np.mean(deltas)) if len(deltas) else None,
        "ci_low": float(np.percentile(deltas, 2.5)) if len(deltas) else None,
        "ci_high": float(np.percentile(deltas, 97.5)) if len(deltas) else None,
        "p_value_one_sided": p1,
        "p_value_two_sided": p2,
        "n_valid": len(deltas),
    }


# ─────────────────────────────────────────
# 6. Wilcoxon signed-rank test
# ─────────────────────────────────────────

def wilcoxon_test(scores_a, scores_b):
    """
    Wilcoxon signed-rank test on paired score differences.
    H0: no difference in score distributions (two-sided).
    """
    diff = np.asarray(scores_b) - np.asarray(scores_a)
    diff = diff[diff != 0]
    if len(diff) < 5:
        return {"statistic": None, "p_value": None, "n_pairs": len(diff)}
    stat, p = wilcoxon(diff, alternative="two-sided", method="auto")
    return {
        "statistic": float(stat),
        "p_value": float(p),
        "n_pairs": len(diff),
        "median_diff": float(np.median(diff)),
    }


# ─────────────────────────────────────────
# 7. Mann-Whitney U + rank-biserial correlation
# ─────────────────────────────────────────

def mann_whitney(scores_actives, scores_decoys):
    """
    Mann-Whitney U test: actives vs decoys score distributions.
    Effect size: rank-biserial correlation r = 1 - 2U/(n1*n2).
    """
    n1, n2 = len(scores_actives), len(scores_decoys)
    if n1 < 2 or n2 < 2:
        return {}
    stat, p = mannwhitneyu(scores_actives, scores_decoys,
                            alternative="greater")  # actives > decoys?
    r_rb = 1 - 2 * stat / (n1 * n2)   # rank-biserial (effect size, -1..+1)
    return {
        "U_statistic": float(stat),
        "p_value_one_sided": float(p),
        "rank_biserial_correlation": float(r_rb),
        "n_actives": n1,
        "n_decoys": n2,
        "interpretation": (
            "strong" if abs(r_rb) >= 0.5
            else "moderate" if abs(r_rb) >= 0.3
            else "small"
        ),
    }


# ─────────────────────────────────────────
# 8. Cohen's h for paired AUC differences
# ─────────────────────────────────────────

def cohens_h(auc_a, auc_b):
    """
    Cohen's h: effect size for comparing two proportions (AUCs treated as proportions).
    h = 2*arcsin(sqrt(p1)) − 2*arcsin(sqrt(p2))
    |h| < 0.2: negligible, 0.2-0.5: small, 0.5-0.8: medium, >0.8: large.
    """
    h = 2 * np.arcsin(np.sqrt(auc_b)) - 2 * np.arcsin(np.sqrt(auc_a))
    magnitude = (
        "large" if abs(h) >= 0.8
        else "medium" if abs(h) >= 0.5
        else "small" if abs(h) >= 0.2
        else "negligible"
    )
    return {"cohens_h": float(h), "magnitude": magnitude}


# ─────────────────────────────────────────
# 9. Cliff's delta (non-parametric effect size)
# ─────────────────────────────────────────

def cliffs_delta(a, b):
    """
    Cliff's delta: proportion of pairs where a > b minus proportion where a < b.
    Range -1..+1. |d|<0.147 negligible, 0.147-0.33 small, 0.33-0.474 medium, ≥0.474 large.
    """
    a, b = np.asarray(a), np.asarray(b)
    n1, n2 = len(a), len(b)
    if n1 == 0 or n2 == 0:
        return {"cliffs_delta": None, "magnitude": None}
    dominance = np.sum([np.sign(ai - bi) for ai in a for bi in b])
    delta = float(dominance / (n1 * n2))
    magnitude = (
        "large" if abs(delta) >= 0.474
        else "medium" if abs(delta) >= 0.33
        else "small" if abs(delta) >= 0.147
        else "negligible"
    )
    return {"cliffs_delta": delta, "magnitude": magnitude}


# ─────────────────────────────────────────
# 10. Cohen's d (parametric effect size)
# ─────────────────────────────────────────

def cohens_d(a, b):
    """
    Cohen's d using pooled SD.
    |d|<0.2 negligible, 0.2-0.5 small, 0.5-0.8 medium, ≥0.8 large.
    """
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return {"cohens_d": None, "magnitude": None}
    pooled_sd = np.sqrt(((len(a)-1)*np.var(a, ddof=1) + (len(b)-1)*np.var(b, ddof=1))
                        / (len(a) + len(b) - 2))
    if pooled_sd < 1e-12:
        return {"cohens_d": 0.0, "magnitude": "negligible"}
    d = float((np.mean(b) - np.mean(a)) / pooled_sd)
    magnitude = (
        "large" if abs(d) >= 0.8
        else "medium" if abs(d) >= 0.5
        else "small" if abs(d) >= 0.2
        else "negligible"
    )
    return {"cohens_d": d, "magnitude": magnitude}


# ─────────────────────────────────────────
# 11. Net Reclassification Improvement (NRI)
# ─────────────────────────────────────────

def continuous_nri(y_true, score_a, score_b):
    """
    Continuous NRI (Pencina et al., 2011).
    cNRI = P(Δ > 0 | event) - P(Δ > 0 | non-event)
    where Δ = score_b - score_a.
    Range: -2 to +2; positive = skill improves discrimination.
    """
    y_true = np.asarray(y_true, dtype=float)
    delta = np.asarray(score_b, dtype=float) - np.asarray(score_a, dtype=float)

    act_mask = y_true == 1
    dec_mask = y_true == 0

    if act_mask.sum() == 0 or dec_mask.sum() == 0:
        return {}

    p_up_event = float(np.mean(delta[act_mask] > 0))
    p_down_event = float(np.mean(delta[act_mask] < 0))
    p_up_nonevent = float(np.mean(delta[dec_mask] > 0))
    p_down_nonevent = float(np.mean(delta[dec_mask] < 0))

    cNRI_events = p_up_event - p_down_event
    cNRI_nonevents = p_down_nonevent - p_up_nonevent
    cNRI_total = cNRI_events + cNRI_nonevents

    # Standard error via SE approximation (Pencina 2011 Eq 4)
    n_e = int(act_mask.sum())
    n_ne = int(dec_mask.sum())
    se_e = np.sqrt(p_up_event * (1 - p_up_event) / n_e + p_down_event * (1 - p_down_event) / n_e)
    se_ne = np.sqrt(p_up_nonevent * (1 - p_up_nonevent) / n_ne + p_down_nonevent * (1 - p_down_nonevent) / n_ne)
    se_total = np.sqrt(se_e**2 + se_ne**2)

    z = cNRI_total / se_total if se_total > 1e-12 else 0.0
    p_val = float(2 * norm.sf(abs(z)))

    return {
        "cNRI_events": float(cNRI_events),
        "cNRI_nonevents": float(cNRI_nonevents),
        "cNRI_total": float(cNRI_total),
        "SE": float(se_total),
        "z_statistic": float(z),
        "p_value": p_val,
        "n_events": n_e,
        "n_nonevents": n_ne,
    }


# ─────────────────────────────────────────
# 12. Integrated Discrimination Improvement (IDI)
# ─────────────────────────────────────────

def idi(y_true, score_a, score_b):
    """
    IDI (Pencina et al., 2008): improvement in mean predicted probability
    separation between events and non-events.
    Uses min-max normalized scores as pseudo-probabilities.
    """
    y_true = np.asarray(y_true, dtype=float)
    sa = np.asarray(score_a, dtype=float)
    sb = np.asarray(score_b, dtype=float)

    def normalize(s):
        lo, hi = s.min(), s.max()
        return (s - lo) / (hi - lo + 1e-12)

    pa = normalize(sa)
    pb = normalize(sb)

    act = y_true == 1
    dec = y_true == 0

    if act.sum() == 0 or dec.sum() == 0:
        return {}

    is_a = float(np.mean(pa[act])) - float(np.mean(pa[dec]))
    is_b = float(np.mean(pb[act])) - float(np.mean(pb[dec]))
    idi_val = is_b - is_a

    # Bootstrap SE for IDI
    rng = np.random.RandomState(SEED)
    n = len(y_true)
    boot_idis = []
    for _ in range(1000):
        idx = rng.choice(n, n, replace=True)
        yt = y_true[idx]
        if yt.sum() == 0 or yt.sum() == n:
            continue
        ppa = normalize(pa[idx])
        ppb = normalize(pb[idx])
        act_b = yt == 1
        dec_b = yt == 0
        is_a_b = float(np.mean(ppa[act_b])) - float(np.mean(ppa[dec_b]))
        is_b_b = float(np.mean(ppb[act_b])) - float(np.mean(ppb[dec_b]))
        boot_idis.append(is_b_b - is_a_b)

    boot_idis = np.array(boot_idis)
    se = float(np.std(boot_idis, ddof=1)) if len(boot_idis) > 1 else None
    z = idi_val / se if (se and se > 1e-12) else None
    p_val = float(2 * norm.sf(abs(z))) if z is not None else None

    return {
        "IS_model_A": float(is_a),
        "IS_model_B": float(is_b),
        "IDI": float(idi_val),
        "SE_bootstrap": se,
        "z_statistic": float(z) if z else None,
        "p_value": p_val,
    }


# ─────────────────────────────────────────
# 13. Multiple testing correction
# ─────────────────────────────────────────

def bonferroni_correction(p_values, alpha=ALPHA):
    """Bonferroni correction for multiple comparisons."""
    m = len(p_values)
    corrected = [min(1.0, p * m) for p in p_values]
    reject = [p <= alpha for p in corrected]
    return {"corrected_p": corrected, "reject_H0": reject, "alpha_corrected": alpha / m}


def bh_correction(p_values, alpha=ALPHA):
    """
    Benjamini-Hochberg (FDR) correction.
    Returns adjusted p-values and rejection decisions.
    """
    m = len(p_values)
    if m == 0:
        return {"corrected_p": [], "reject_H0": [], "alpha": alpha}
    ranks = np.argsort(p_values)
    p_arr = np.array(p_values)
    sorted_p = p_arr[ranks]
    sorted_adj = np.minimum(1.0, sorted_p * m / (np.arange(1, m + 1)))
    # Enforce monotonicity (cumulative min from right)
    for i in range(m - 2, -1, -1):
        sorted_adj[i] = min(sorted_adj[i], sorted_adj[i + 1])
    adj_p = np.empty(m)
    adj_p[ranks] = sorted_adj
    reject = adj_p <= alpha
    return {"corrected_p": adj_p.tolist(), "reject_H0": reject.tolist(), "fdr_alpha": alpha}


# ─────────────────────────────────────────
# Main analysis
# ─────────────────────────────────────────

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    labels = load_labels()
    all_scores = {name: load_scores(path) for name, path in SCORES.items()}

    available = {n: s for n, s in all_scores.items() if len(s) > 100}
    if not available:
        print("ERROR: No score data found (need >100 compounds). Run docking first.")
        return

    print(f"Available protocols: {list(available.keys())}")
    print(f"Labels: {len(labels)} compounds ({sum(labels.values())} actives)")

    # Aligned arrays per protocol
    aligned = {}
    for name, scores in available.items():
        cids = sorted(set(labels.keys()) & set(scores.keys()))
        yt = np.array([labels[c] for c in cids])
        ys = np.array([scores[c] for c in cids])
        # Scores are already normalized in CSVs: higher = better (more likely active)
        # No additional sign flip needed.
        aligned[name] = (cids, yt, ys)
        print(f"  {name}: {len(cids)} cmpds ({int(yt.sum())} actives), "
              f"score range [{ys.min():.2f}, {ys.max():.2f}]")

    results = {}

    # ─ Section 1: Individual protocol BCa bootstrap CI ─────────────────
    print(f"\n=== 1. BCa Bootstrap CI per Protocol (n={N_BOOTSTRAP}) ===")
    metric_fns = {
        "AUC": auc_fn,
        "BEDROC_a805": bedroc_a805_fn,
        "EF1pct": ef1_fn,
        "LogAUC": logauc_fn,
        "AUPRC": auprc_fn,
    }
    for name, (cids, yt, ys) in aligned.items():
        results[f"bootstrap_{name}"] = {}
        n_pos, n_neg = int(yt.sum()), int((1 - yt).sum())
        for mname, mfn in metric_fns.items():
            try:
                ci = bootstrap_ci_bca(yt, ys, mfn, n_iter=N_BOOTSTRAP, seed=SEED)
                results[f"bootstrap_{name}"][mname] = ci
            except Exception as e:
                results[f"bootstrap_{name}"][mname] = {"error": str(e)}

        # Hanley-McNeil SE for AUC
        try:
            auc_val = auc_fn(yt, ys)
            hm_se = hanley_mcneil_se(auc_val, n_pos, n_neg)
            results[f"bootstrap_{name}"]["AUC_HanleyMcNeil_SE"] = {
                "AUC": float(auc_val),
                "SE": hm_se,
                "ci_low_95": float(auc_val - 1.96 * hm_se),
                "ci_high_95": float(auc_val + 1.96 * hm_se),
            }
        except Exception as e:
            results[f"bootstrap_{name}"]["AUC_HanleyMcNeil_SE"] = {"error": str(e)}

        bci = results[f"bootstrap_{name}"].get("AUC", {})
        est = bci.get("estimate")
        ci_lo = bci.get("ci_low")
        ci_hi = bci.get("ci_high")
        if est is not None and ci_lo is not None and ci_hi is not None:
            print(f"  {name}: AUC={est:.4f} "
                  f"(95% BCa: {ci_lo:.4f}–{ci_hi:.4f})")
        else:
            print(f"  {name}: AUC=N/A (insufficient classes for bootstrap)")

    # ─ Section 2: Permutation test (H0: AUC = 0.5) ────────────────────
    print(f"\n=== 2. Permutation Test: H0: AUC ≤ 0.5 (n={N_PERMUTATION}) ===")
    for name, (cids, yt, ys) in aligned.items():
        perm = permutation_test_auc(yt, ys, n_perm=N_PERMUTATION, seed=SEED)
        results[f"permutation_{name}"] = perm
        print(f"  {name}: AUC={perm['observed_AUC']:.4f}, p={perm['p_value_one_sided']:.4f} "
              f"(null {perm['null_AUC_mean']:.4f}±{perm['null_AUC_std']:.4f})")

    # ─ Section 3: Paired bootstrap (naive vs skill) ─────────────────
    print(f"\n=== 3. Paired Bootstrap: Naive vs Skill (n={N_BOOTSTRAP}) ===")
    for engine in ["unidock", "diffdock"]:
        nk, sk = f"{engine}_naive", f"{engine}_skill"
        if nk not in aligned or sk not in aligned:
            continue

        cids_n = set(aligned[nk][0])
        cids_s = set(aligned[sk][0])
        common = sorted(cids_n & cids_s)
        if len(common) < 50:
            print(f"  {engine}: insufficient common compounds ({len(common)})")
            continue

        yt = np.array([labels[c] for c in common])
        ys_n = np.array([available[nk][c] for c in common])
        ys_s = np.array([available[sk][c] for c in common])
        if ys_n.mean() < 0:
            ys_n = -ys_n
        if ys_s.mean() < 0:
            ys_s = -ys_s

        print(f"\n  {engine} (n={len(common)}, {int(yt.sum())} actives)...")
        key = f"paired_{engine}"
        results[key] = {}

        for mname, mfn in metric_fns.items():
            try:
                pb = paired_bootstrap(yt, ys_n, ys_s, mfn, n_iter=N_BOOTSTRAP, seed=SEED)
                results[key][mname] = pb
                print(f"    Δ{mname}={pb['delta_obs']:+.4f} "
                      f"[{pb['ci_low']:.4f}, {pb['ci_high']:.4f}] "
                      f"p={pb['p_value_two_sided']:.4f}")
            except Exception as e:
                results[key][mname] = {"error": str(e)}

        # Wilcoxon on common score pairs
        try:
            wil = wilcoxon_test(ys_n, ys_s)
            results[key]["wilcoxon_scores"] = wil
            print(f"    Wilcoxon: stat={wil.get('statistic','?'):.1f} "
                  f"p={wil.get('p_value','?'):.4f} median_diff={wil.get('median_diff','?'):.4f}")
        except Exception as e:
            results[key]["wilcoxon_scores"] = {"error": str(e)}

        # Cohen's h (AUC comparison)
        try:
            auc_n = auc_fn(yt, ys_n)
            auc_s = auc_fn(yt, ys_s)
            ch = cohens_h(auc_n, auc_s)
            results[key]["cohens_h_AUC"] = ch
            print(f"    Cohen's h = {ch['cohens_h']:.4f} ({ch['magnitude']})")
        except Exception as e:
            results[key]["cohens_h_AUC"] = {"error": str(e)}

        # NRI & IDI
        try:
            nri = continuous_nri(yt, ys_n, ys_s)
            results[key]["cNRI"] = nri
            print(f"    cNRI = {nri.get('cNRI_total','?'):.4f} p={nri.get('p_value','?'):.4f}")
        except Exception as e:
            results[key]["cNRI"] = {"error": str(e)}

        try:
            idi_res = idi(yt, ys_n, ys_s)
            results[key]["IDI"] = idi_res
            print(f"    IDI = {idi_res.get('IDI','?'):.4f} p={idi_res.get('p_value','?'):.4f}")
        except Exception as e:
            results[key]["IDI"] = {"error": str(e)}

    # ─ Section 4: DeLong all-pairs test ───────────────────────────────
    print(f"\n=== 4. DeLong All-Pairs AUC Test ===")
    protocol_list = sorted(aligned.keys())
    n_proto = len(protocol_list)
    delong_raw_pvals = []
    delong_pairs = []

    for i in range(n_proto):
        for j in range(i + 1, n_proto):
            pa, pb = protocol_list[i], protocol_list[j]
            ca = set(aligned[pa][0])
            cb = set(aligned[pb][0])
            common = sorted(ca & cb)
            if len(common) < 50:
                continue

            yt = np.array([labels[c] for c in common])
            sa = np.array([available[pa][c] for c in common])
            sb = np.array([available[pb][c] for c in common])
            if sa.mean() < 0:
                sa = -sa
            if sb.mean() < 0:
                sb = -sb

            try:
                dl = delong_test(yt, sa, sb)
                label = f"{pa}_vs_{pb}"
                results[f"delong_{label}"] = dl
                delong_raw_pvals.append(dl["p_value_two_sided"])
                delong_pairs.append(label)
                print(f"  {pa} vs {pb}: ΔAUC={dl['delta_AUC']:+.4f} "
                      f"z={dl['z_statistic']:.3f} p={dl['p_value_two_sided']:.4f}")
            except Exception as e:
                print(f"  {pa} vs {pb}: DeLong failed — {e}")

    # Multiple testing correction over DeLong pairs
    if delong_raw_pvals:
        bonf = bonferroni_correction(delong_raw_pvals, alpha=ALPHA)
        bh = bh_correction(delong_raw_pvals, alpha=ALPHA)
        mcc = {
            "pairs": delong_pairs,
            "raw_p": delong_raw_pvals,
            "bonferroni": bonf,
            "bh_fdr": bh,
        }
        results["multiple_testing_correction_delong"] = mcc
        print(f"\n  Multiple testing correction ({len(delong_pairs)} pairs):")
        for pair, raw, bonf_p, bonf_rej, bh_p, bh_rej in zip(
            delong_pairs, delong_raw_pvals,
            bonf["corrected_p"], bonf["reject_H0"],
            bh["corrected_p"], bh["reject_H0"]
        ):
            print(f"    {pair}: raw p={raw:.4f} | "
                  f"Bonf p={bonf_p:.4f} {'*' if bonf_rej else ''} | "
                  f"BH p={bh_p:.4f} {'*' if bh_rej else ''}")

    # ─ Section 5: Mann-Whitney + Cliff's delta + Cohen's d ────────────
    print(f"\n=== 5. Distribution Effect Sizes (per protocol) ===")
    for name, (cids, yt, ys) in aligned.items():
        act_scores = ys[yt == 1]
        dec_scores = ys[yt == 0]

        mw = mann_whitney(act_scores, dec_scores)
        cd = cliffs_delta(act_scores.tolist(), dec_scores.tolist())
        coh_d = cohens_d(dec_scores, act_scores)

        results[f"effect_sizes_{name}"] = {
            "mann_whitney": mw,
            "cliffs_delta": cd,
            "cohens_d": coh_d,
        }
        def _fmt(v, fmt=".4f"):
            try:
                return format(float(v), fmt)
            except (TypeError, ValueError):
                return str(v)
        print(f"  {name}: MWU p={_fmt(mw.get('p_value_one_sided','?'))} "
              f"rank-biserial={_fmt(mw.get('rank_biserial_correlation','?'), '.3f')} "
              f"Cliff={_fmt(cd.get('cliffs_delta','?'), '.3f')} ({cd.get('magnitude','?')}) "
              f"Cohen_d={_fmt(coh_d.get('cohens_d','?'), '.3f')} ({coh_d.get('magnitude','?')})")

    # ─ Section 6: Gini coefficient ────────────────────────────────────
    print(f"\n=== 6. Gini Coefficient ===")
    for name, (cids, yt, ys) in aligned.items():
        try:
            auc_val = roc_auc_score(yt, ys)
            gini = 2 * auc_val - 1
            results[f"gini_{name}"] = {"gini": float(gini), "AUC": float(auc_val)}
            print(f"  {name}: Gini = {gini:.4f}")
        except Exception:
            pass

    # ─ Section 7: NRI/IDI across all naive vs skill pairs ──────────────
    print(f"\n=== 7. NRI/IDI: All Naive vs Skill Pairs ===")
    for engine in ["unidock", "diffdock"]:
        nk, sk = f"{engine}_naive", f"{engine}_skill"
        if nk not in aligned or sk not in aligned:
            continue

        common = sorted(set(aligned[nk][0]) & set(aligned[sk][0]))
        if len(common) < 50:
            continue

        yt = np.array([labels[c] for c in common])
        ys_n = np.array([available[nk][c] for c in common])
        ys_s = np.array([available[sk][c] for c in common])
        if ys_n.mean() < 0:
            ys_n = -ys_n
        if ys_s.mean() < 0:
            ys_s = -ys_s

        try:
            nri = continuous_nri(yt, ys_n, ys_s)
            idi_res = idi(yt, ys_n, ys_s)
            results[f"nri_idi_{engine}"] = {"cNRI": nri, "IDI": idi_res}
        except Exception as e:
            results[f"nri_idi_{engine}"] = {"error": str(e)}

    # ─ Summary table ───────────────────────────────────────────────────
    print(f"\n=== Summary Table ===")
    header = f"{'Protocol':<22} {'AUC':>7} {'±95CI':>12} {'perm_p':>8} {'Gini':>7}"
    print(header)
    print("-" * len(header))
    for name in sorted(aligned.keys()):
        bci = results.get(f"bootstrap_{name}", {}).get("AUC", {})
        perm = results.get(f"permutation_{name}", {})
        gini = results.get(f"gini_{name}", {})
        auc_e = bci.get("estimate", float("nan"))
        ci_lo = bci.get("ci_low", float("nan"))
        ci_hi = bci.get("ci_high", float("nan"))
        pval = perm.get("p_value_one_sided", float("nan"))
        g = gini.get("gini", float("nan"))
        print(f"  {name:<20} {auc_e:7.4f} "
              f"[{ci_lo:.4f}, {ci_hi:.4f}] "
              f"{pval:8.4f}  {g:7.4f}")

    # Save
    out_path = OUTPUT_DIR / "statistical_analysis_v2.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2, default=lambda x: None if x is np.nan else x)
    print(f"\nSaved comprehensive statistical analysis to {out_path}")

    # Save human-readable summary
    summary_lines = [
        "=== Statistical Analysis Summary — VS Benchmark v2 ===",
        f"Generated: 2026-03-09",
        f"Protocols: {list(aligned.keys())}",
        f"Bootstrap iterations: {N_BOOTSTRAP}",
        f"Permutation iterations: {N_PERMUTATION}",
        "",
    ]
    for name in sorted(aligned.keys()):
        bci = results.get(f"bootstrap_{name}", {}).get("AUC", {})
        perm = results.get(f"permutation_{name}", {})
        summary_lines.append(
            f"{name}: AUC={bci.get('estimate','NA'):.4f} "
            f"(95% BCa CI: [{bci.get('ci_low','NA'):.4f}, {bci.get('ci_high','NA'):.4f}]) "
            f"permutation p={perm.get('p_value_one_sided','NA'):.4f}"
        )
    out_txt = OUTPUT_DIR / "statistical_summary_v2.txt"
    with open(out_txt, "w") as f:
        f.write("\n".join(summary_lines))
    print(f"Saved human-readable summary to {out_txt}")


if __name__ == "__main__":
    main()
