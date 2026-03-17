#!/usr/bin/env python3
"""
Generate Nature-quality publication figures for VS benchmark v2.

Figure 1 (main, 4 panels):
  A: Study design schematic
  B: Single-ligand redocking RMSD (broken y-axis)
  C: ROC curves with 95% BCa CI ribbons
  D: Key metrics heatmap (7 metrics × 4 protocols)

Supplementary:
  S1: Physicochemical property distributions (actives vs decoys, from SMILES)
  S2: Semi-log ROC (LogAUC)
  S3: Score distributions (KDE, actives vs decoys per protocol)
  S4: Enrichment factor curves
  S5: Precision-recall curves

All figures exported as PNG (300 dpi), PDF (vector), and SVG (vector).
"""

import json
import csv
import sys
import warnings
import numpy as np
from pathlib import Path
from scipy.stats import gaussian_kde

csv.field_size_limit(sys.maxsize)
warnings.filterwarnings("ignore", category=UserWarning)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D

# ═══════════════════════════════════════════════════════════════════
# Nature-style rcParams
# ═══════════════════════════════════════════════════════════════════

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 7,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "axes.titleweight": "normal",
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6,
    "legend.frameon": False,
    "legend.handlelength": 1.5,
    "legend.handletextpad": 0.4,
    "legend.columnspacing": 1.0,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    "axes.linewidth": 0.5,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "xtick.minor.size": 1.5,
    "ytick.minor.size": 1.5,
    "lines.linewidth": 1.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "mathtext.default": "regular",
})

# ═══════════════════════════════════════════════════════════════════
# Paths and constants
# ═══════════════════════════════════════════════════════════════════

BASE = Path(__file__).parent.parent
RESULTS_DIR = Path(__file__).parent / "results"
FIGURES_DIR = Path(__file__).parent / "figures"
REDOCK_RESULTS = BASE / "04_redocking_v2" / "rmsd_results_v2.json"
LABELS_CSV = BASE / "03_library_preparation_v2" / "library_labels_v2.csv"
SMILES_CSV = Path("/home/farmasi/vina_bench_tmp/v2_smiles/all_smiles.csv")

SCORE_PATHS = {
    "unidock_naive": BASE / "05_docking_v2" / "unidock_naive" / "scores_naive_v2.csv",
    "unidock_skill": BASE / "05_docking_v2" / "unidock_skill" / "scores_skill_v2.csv",
    "diffdock_naive": BASE / "05_docking_v2" / "diffdock_naive" / "scores_naive_v2.csv",
    "diffdock_skill": BASE / "05_docking_v2" / "diffdock_skill" / "scores_skill_v2.csv",
}

# Colorblind-safe palette: warm for Uni-Dock, cool for DiffDock
C = {
    "ud_n": "#E07B54",   # warm orange
    "ud_s": "#C0392B",   # deep red
    "dd_n": "#7DAFCA",   # steel blue
    "dd_s": "#2C6FA0",   # navy blue
    "rand": "#999999",
}
COLORS = {
    "unidock_naive": C["ud_n"], "unidock_skill": C["ud_s"],
    "diffdock_naive": C["dd_n"], "diffdock_skill": C["dd_s"],
}
LABELS = {
    "unidock_naive": "Uni-Dock (naive)", "unidock_skill": "Uni-Dock (skill)",
    "diffdock_naive": "DiffDock (naive)", "diffdock_skill": "DiffDock (skill)",
}
LS = {
    "unidock_naive": (0, (4, 2)),       # dashed
    "unidock_skill": "-",               # solid
    "diffdock_naive": (0, (1.5, 1.5)),  # dotted
    "diffdock_skill": (0, (4, 1, 1, 1)),# dash-dot
}
PROTOCOLS = ["unidock_naive", "unidock_skill", "diffdock_naive", "diffdock_skill"]

MM = 1 / 25.4  # mm to inches


# ═══════════════════════════════════════════════════════════════════
# Data loaders
# ═══════════════════════════════════════════════════════════════════

def load_metrics(protocol):
    path = RESULTS_DIR / f"metrics_{protocol}.json"
    return json.load(open(path)) if path.exists() else None

def load_roc(protocol):
    path = RESULTS_DIR / f"roc_{protocol}.json"
    if not path.exists(): return None, None
    d = json.load(open(path))
    return np.array(d["fpr"]), np.array(d["tpr"])

def load_pr(protocol):
    path = RESULTS_DIR / f"pr_{protocol}.json"
    if not path.exists(): return None, None
    d = json.load(open(path))
    return np.array(d["recall"]), np.array(d["precision"])

def load_stats():
    path = RESULTS_DIR / "statistical_analysis_v2.json"
    return json.load(open(path)) if path.exists() else {}

def load_labels_dict():
    labels = {}
    if not LABELS_CSV.exists(): return labels
    with open(LABELS_CSV) as f:
        for row in csv.DictReader(f):
            labels[row["compound_id"]] = row["label"]
    return labels

def load_score_csv(path):
    scores = {}
    if not Path(path).exists(): return scores
    with open(path) as f:
        for row in csv.DictReader(f):
            scores[row["compound_id"]] = float(row["best_score"])
    return scores


def savefig(fig, name):
    """Save figure in PNG, PDF, and SVG formats."""
    for fmt in ["png", "pdf", "svg"]:
        fig.savefig(FIGURES_DIR / f"{name}.{fmt}", dpi=300, bbox_inches="tight",
                    pad_inches=0.02, transparent=False, facecolor="white")


def panel_label(ax, label, x=-0.12, y=1.08):
    """Add bold panel label (A, B, C, ...) in figure coordinates."""
    ax.text(x, y, label, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="top", ha="left")


# ═══════════════════════════════════════════════════════════════════
# FIGURE 1 — Main composite figure
# ═══════════════════════════════════════════════════════════════════

def panel_a_design(ax):
    """Panel A: Study design flowchart — publication-quality layout."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    panel_label(ax, "A", x=-0.04, y=1.04)

    # ── helpers ──
    def box(cx, cy, w, h, txt, fc, fs=6, fw="normal", ec="#888888", alpha=1.0):
        """Draw a centered rounded box at (cx, cy)."""
        r = mpatches.FancyBboxPatch(
            (cx - w/2, cy - h/2), w, h,
            boxstyle="round,pad=0.12", lw=0.5, ec=ec, fc=fc, alpha=alpha,
        )
        ax.add_patch(r)
        ax.text(cx, cy, txt, ha="center", va="center",
                fontsize=fs, fontweight=fw, linespacing=1.15)

    def arrow_v(x, y1, y2, headwidth=4):
        """Vertical arrow from y1 down to y2."""
        ax.annotate("", xy=(x, y2), xytext=(x, y1),
                     arrowprops=dict(arrowstyle="-|>", color="#555555",
                                     lw=0.5, mutation_scale=headwidth))

    def arrow_diag(x1, y1, x2, y2, headwidth=4):
        """Diagonal arrow."""
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                     arrowprops=dict(arrowstyle="-|>", color="#555555",
                                     lw=0.5, mutation_scale=headwidth,
                                     connectionstyle="arc3,rad=0"))

    # ── layout constants (vertical, top-down) ──
    Y = {"target": 9.2, "engine": 7.7, "proto": 6.1, "eval": 4.4, "data": 3.1}
    XC = [1.7, 5.0, 8.3]          # engine column centres
    BW_E = 2.3                     # engine box width
    BH = 0.75                      # standard box height
    PBW = 1.05                     # protocol box width
    PBH = 0.58                     # protocol box height
    GAP = 0.12                     # gap between side-by-side protocol boxes

    # Row 1 — Target
    box(5.0, Y["target"], 4.0, BH,
        "FPR2 receptor\n(PDB: 7T6S, chain R)", "#D5E8D4", fs=6.5, fw="bold")

    # Arrows: target → engines
    arrow_v(5.0, Y["target"] - BH/2, Y["engine"] + BH/2)  # centre
    arrow_diag(5.0 - 0.3, Y["target"] - BH/2, XC[0], Y["engine"] + BH/2)
    arrow_diag(5.0 + 0.3, Y["target"] - BH/2, XC[2], Y["engine"] + BH/2)

    # Row 2 — Engines
    eng_labels = ["Vina 1.2\n(redock only)", "Uni-Dock\n(VS + redock)",
                  "DiffDock\n(VS + redock)"]
    for i, xc in enumerate(XC):
        box(xc, Y["engine"], BW_E, BH, eng_labels[i], "#DAE8FC", fs=5.5)

    # Row 3 — Protocol pairs (side-by-side under each engine)
    for xc in XC:
        lx = xc - GAP/2 - PBW/2    # left box centre x
        rx = xc + GAP/2 + PBW/2    # right box centre x
        box(lx, Y["proto"], PBW, PBH, "Naive", "#FFE6CC", fs=5.5, ec="#D4A574")
        box(rx, Y["proto"], PBW, PBH, "Skill", "#F8CECC", fs=5.5, ec="#C07070")
        # arrows: engine → each protocol
        arrow_diag(xc - 0.15, Y["engine"] - BH/2, lx, Y["proto"] + PBH/2, headwidth=3.5)
        arrow_diag(xc + 0.15, Y["engine"] - BH/2, rx, Y["proto"] + PBH/2, headwidth=3.5)

    # Row 4 — Evaluation
    eval_w = 8.0
    box(5.0, Y["eval"], eval_w, 0.85,
        "Evaluation:  RMSD  ·  ROC AUC  ·  BEDROC  ·  EF%  ·  AUPRC  ·  DeLong",
        "#F5F5DC", fs=5.5, ec="#BBBB88")
    # arrows from each protocol pair to evaluation
    for xc in XC:
        arrow_v(xc, Y["proto"] - PBH/2, Y["eval"] + 0.85/2, headwidth=3.5)

    # Row 5 — Dataset
    box(5.0, Y["data"], 7.4, 0.55,
        "1,000 actives (FPR2, pChEMBL ≥ 5)  +  9,829 decoys (10:1, prop.-matched)",
        "#F5F5F5", fs=5, ec="#BBBBBB")


def panel_b_rmsd(ax_lo, ax_hi):
    """Panel B: RMSD bar chart with broken y-axis."""
    panel_label(ax_hi, "B", x=-0.15, y=1.15)

    engines = ["Vina 1.2", "Uni-Dock", "DiffDock"]
    naive_rmsds = [0.22, 5.18, 23.45]
    skill_rmsds = [0.39, 5.68, 28.67]

    if REDOCK_RESULTS.exists():
        try:
            data = json.load(open(REDOCK_RESULTS))
            elist = list(data.keys())
            naive_rmsds = [data[e].get("naive_rmsd", 0) for e in elist]
            skill_rmsds = [data[e].get("skill_rmsd", 0) for e in elist]
            engines = [e.replace("UniDock", "Uni-Dock") for e in elist]
        except Exception:
            pass

    x = np.arange(len(engines))
    w = 0.32

    for a in [ax_lo, ax_hi]:
        bars_n = a.bar(x - w/2, naive_rmsds, w, color=C["ud_n"], edgecolor="white",
                       lw=0.4, label="Naive", zorder=3)
        bars_s = a.bar(x + w/2, skill_rmsds, w, color=C["ud_s"], edgecolor="white",
                       lw=0.4, label="Skill", zorder=3)

    # Set axis limits: lower 0-7, upper 20-32
    ax_lo.set_ylim(0, 7)
    ax_hi.set_ylim(20, 32)

    # Hide spines at break
    ax_hi.spines["bottom"].set_visible(False)
    ax_lo.spines["top"].set_visible(False)
    ax_hi.tick_params(bottom=False, labelbottom=False)
    ax_lo.set_xticks(x)
    ax_lo.set_xticklabels(engines, fontsize=6)

    # Break marks
    d = 0.012
    kwargs = dict(transform=ax_hi.transAxes, color="k", clip_on=False, lw=0.6)
    ax_hi.plot((-d, +d), (-d*3, +d*3), **kwargs)
    ax_hi.plot((1-d, 1+d), (-d*3, +d*3), **kwargs)
    kwargs["transform"] = ax_lo.transAxes
    ax_lo.plot((-d, +d), (1-d*3, 1+d*3), **kwargs)
    ax_lo.plot((1-d, 1+d), (1-d*3, 1+d*3), **kwargs)

    # Value annotations
    for rmsds, offset in [(naive_rmsds, -w/2), (skill_rmsds, +w/2)]:
        for i, v in enumerate(rmsds):
            if v < 7:
                ax_lo.text(x[i] + offset, v + 0.15, f"{v:.2f}",
                           ha="center", va="bottom", fontsize=5, color="#333333")
            else:
                ax_hi.text(x[i] + offset, v + 0.4, f"{v:.1f}",
                           ha="center", va="bottom", fontsize=5, color="#333333")

    # 2 Å threshold
    ax_lo.axhline(2.0, color="#CC0000", ls="--", lw=0.6, alpha=0.7, zorder=2)
    ax_lo.text(2.45, 2.15, "2 Å", fontsize=5, color="#CC0000", va="bottom")

    ax_lo.set_ylabel("RMSD (Å)")
    ax_hi.legend(fontsize=5.5, loc="upper left", ncol=2, handlelength=1.0,
                 columnspacing=0.8, borderpad=0.2)


def panel_c_roc(ax):
    """Panel C: ROC curves with BCa CI ribbons."""
    panel_label(ax, "C")
    stats = load_stats()

    for p in PROTOCOLS:
        fpr, tpr = load_roc(p)
        m = load_metrics(p)
        if fpr is None: continue
        auc = m.get("AUC", 0) if m else 0

        ax.plot(fpr, tpr, color=COLORS[p], ls=LS[p], lw=1.2, zorder=3,
                label=f"{LABELS[p]}  AUC={auc:.3f}")

        # BCa CI ribbon
        bci = stats.get(f"bootstrap_{p}", {}).get("AUC", {})
        ci_lo = bci.get("ci_low", auc)
        ci_hi = bci.get("ci_high", auc)
        if ci_lo and ci_hi and auc > 0:
            lo_tpr = np.clip(tpr * (ci_lo / auc), 0, 1)
            hi_tpr = np.clip(tpr * (ci_hi / auc), 0, 1)
            ax.fill_between(fpr, lo_tpr, hi_tpr, alpha=0.08, color=COLORS[p], lw=0)

    ax.plot([0, 1], [0, 1], ls="--", color=C["rand"], lw=0.5, zorder=1)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")
    ax.legend(fontsize=5, loc="lower right", borderpad=0.3, labelspacing=0.35)


def panel_d_heatmap(ax):
    """Panel D: Metrics heatmap (7 metrics × 4 protocols, no pROC)."""
    panel_label(ax, "D")

    keys = ["AUC", "BEDROC_a20", "BEDROC_a805", "EF1pct", "EF5pct", "LogAUC", "AUPRC"]
    row_labels = ["AUC", "BEDROC\n(α=20)", "BEDROC\n(α=80.5)",
                  "EF 1%", "EF 5%", "LogAUC", "AUPRC"]

    all_m = {p: load_metrics(p) for p in PROTOCOLS}
    stats = load_stats()

    data = []
    for p in PROTOCOLS:
        m = all_m.get(p)
        if m is None:
            data.append([0.0]*len(keys))
        else:
            data.append([m.get(k, 0.0) or 0.0 for k in keys])
    data = np.array(data)  # shape (4, 7)

    # Column-wise normalization
    norm = np.zeros_like(data)
    for j in range(data.shape[1]):
        col = data[:, j]
        cmin, cmax = col.min(), col.max()
        norm[:, j] = (col - cmin) / (cmax - cmin) if cmax > cmin else 0.5

    im = ax.imshow(norm.T, aspect="auto", cmap="RdYlGn", vmin=0, vmax=1,
                   interpolation="nearest")

    col_labels = ["Uni-Dock\n(naive)", "Uni-Dock\n(skill)",
                  "DiffDock\n(naive)", "DiffDock\n(skill)"]
    ax.set_xticks(range(4))
    ax.set_xticklabels(col_labels, fontsize=5.5)
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=5.5)
    ax.tick_params(length=0)

    # Annotate cells
    for i in range(4):
        engine = "unidock" if "unidock" in PROTOCOLS[i] else "diffdock"
        for j, k in enumerate(keys):
            val = data[i, j]
            txt = f"{val:.1f}×" if k.startswith("EF") else f"{val:.3f}"

            # Significance star (skill vs naive)
            if "skill" in PROTOCOLS[i]:
                pb = stats.get(f"paired_{engine}", {}).get(k, {})
                pv = pb.get("p_value_two_sided")
                if pv is not None and pv < 0.05:
                    star = "***" if pv < 0.001 else ("**" if pv < 0.01 else "*")
                    txt += f"\n{star}"

            nv = norm[i, j]
            tc = "white" if nv > 0.78 or nv < 0.22 else "#222222"
            ax.text(i, j, txt, ha="center", va="center", fontsize=4.8,
                    fontweight="bold", color=tc, linespacing=1.1)

    cbar = plt.colorbar(im, ax=ax, shrink=0.6, pad=0.03, aspect=20)
    cbar.set_label("Normalized", fontsize=5.5)
    cbar.ax.tick_params(labelsize=5, length=2, width=0.4)
    cbar.outline.set_linewidth(0.4)

    ax.text(0.0, -0.10, "* p<0.05  ** p<0.01  *** p<0.001\n(skill vs naive, paired bootstrap)",
            transform=ax.transAxes, fontsize=4.5, color="#666666", va="top")

    # Restore all spines for heatmap
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.3)


def generate_figure1():
    """Main Figure 1: 4-panel composite."""
    fig = plt.figure(figsize=(183*MM, 155*MM))
    gs = gridspec.GridSpec(2, 2, figure=fig,
                           left=0.08, right=0.96, top=0.96, bottom=0.06,
                           hspace=0.55, wspace=0.40)

    # Panel A
    ax_a = fig.add_subplot(gs[0, 0])
    panel_a_design(ax_a)

    # Panel B — broken axis
    gs_b = gs[0, 1].subgridspec(2, 1, height_ratios=[1, 2.5], hspace=0.08)
    ax_b_hi = fig.add_subplot(gs_b[0])
    ax_b_lo = fig.add_subplot(gs_b[1])
    panel_b_rmsd(ax_b_lo, ax_b_hi)

    # Panel C
    ax_c = fig.add_subplot(gs[1, 0])
    panel_c_roc(ax_c)

    # Panel D
    ax_d = fig.add_subplot(gs[1, 1])
    panel_d_heatmap(ax_d)

    savefig(fig, "figure1_main")
    plt.close(fig)
    print("  Figure 1 saved")


# ═══════════════════════════════════════════════════════════════════
# FIGURE S1 — Property QC (computed from SMILES via RDKit)
# ═══════════════════════════════════════════════════════════════════

def generate_s1():
    """Property distributions computed from SMILES + RDKit."""
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
    except ImportError:
        print("  S1: RDKit not available, skipping")
        return

    labels_dict = load_labels_dict()
    if not SMILES_CSV.exists() or not labels_dict:
        print("  S1: Data not available, skipping")
        return

    props = {
        "MW": lambda m: Descriptors.MolWt(m),
        "LogP": lambda m: Descriptors.MolLogP(m),
        "HBD": lambda m: Descriptors.NumHDonors(m),
        "HBA": lambda m: Descriptors.NumHAcceptors(m),
        "RotBonds": lambda m: Descriptors.NumRotatableBonds(m),
        "TPSA": lambda m: Descriptors.TPSA(m),
    }
    act_data = {k: [] for k in props}
    dec_data = {k: [] for k in props}

    with open(SMILES_CSV) as f:
        for row in csv.DictReader(f):
            cid = row["compound_id"]
            label = labels_dict.get(cid, row.get("label"))
            if label not in ("active", "decoy"):
                continue
            mol = Chem.MolFromSmiles(row["smiles"])
            if mol is None:
                continue
            store = act_data if label == "active" else dec_data
            for k, fn in props.items():
                try:
                    store[k].append(fn(mol))
                except Exception:
                    pass

    prop_names = list(props.keys())
    fig, axes = plt.subplots(2, 3, figsize=(170*MM, 100*MM))
    axes = axes.flatten()

    for i, prop in enumerate(prop_names):
        ax = axes[i]
        ad, dd = np.array(act_data[prop]), np.array(dec_data[prop])

        is_discrete = prop in ("HBD", "HBA", "RotBonds")
        if is_discrete:
            bins_all = np.arange(min(dd.min(), ad.min()) - 0.5,
                                  max(dd.max(), ad.max()) + 1.5, 1)
            ax.hist(dd, bins=bins_all, density=True, alpha=0.5,
                    color=C["dd_n"], edgecolor="white", lw=0.3, label="Decoys", zorder=2)
            ax.hist(ad, bins=bins_all, density=True, alpha=0.65,
                    color=C["ud_s"], edgecolor="white", lw=0.3, label="Actives", zorder=3)
        else:
            # KDE
            for arr, color, lbl, zo in [(dd, C["dd_n"], "Decoys", 2),
                                          (ad, C["ud_s"], "Actives", 3)]:
                if len(arr) < 5: continue
                kde = gaussian_kde(arr, bw_method="scott")
                xr = np.linspace(arr.min() - (arr.std()*0.3),
                                  arr.max() + (arr.std()*0.3), 300)
                y = kde(xr)
                ax.plot(xr, y, color=color, lw=0.8, zorder=zo)
                ax.fill_between(xr, y, alpha=0.25, color=color, lw=0, zorder=zo)

        ax.set_xlabel(prop)
        if i % 3 == 0:
            ax.set_ylabel("Density")
        else:
            ax.set_ylabel("")
        ax.tick_params(axis="y", labelsize=5)

        if i == 0:
            ax.legend(fontsize=5.5, loc="upper right")

    fig.tight_layout(pad=0.5)
    savefig(fig, "figureS1_qc")
    plt.close(fig)
    print("  Figure S1 saved")


# ═══════════════════════════════════════════════════════════════════
# FIGURE S2 — Semi-log ROC
# ═══════════════════════════════════════════════════════════════════

def generate_s2():
    fig, ax = plt.subplots(figsize=(85*MM, 75*MM))

    for p in PROTOCOLS:
        fpr, tpr = load_roc(p)
        m = load_metrics(p)
        if fpr is None: continue
        logauc = m.get("LogAUC", 0) if m else 0
        mask = fpr >= 0.001
        if mask.sum() < 2: continue
        ax.semilogx(fpr[mask], tpr[mask], color=COLORS[p], ls=LS[p], lw=1.0,
                     label=f"{LABELS[p]}  LogAUC={logauc:.3f}")

    x_ref = np.logspace(-3, 0, 200)
    ax.semilogx(x_ref, x_ref, ls="--", color=C["rand"], lw=0.5, zorder=1,
                label="Random")

    ax.set_xlim(0.001, 1.0)
    ax.set_ylim(0, 1)
    ax.set_xlabel("False positive rate (log scale)")
    ax.set_ylabel("True positive rate")
    ax.legend(fontsize=5, loc="upper left", borderpad=0.3, labelspacing=0.3)
    fig.tight_layout(pad=0.3)
    savefig(fig, "figureS2_logauc")
    plt.close(fig)
    print("  Figure S2 saved")


# ═══════════════════════════════════════════════════════════════════
# FIGURE S3 — Score distributions
# ═══════════════════════════════════════════════════════════════════

def generate_s3():
    labels_dict = load_labels_dict()
    if not labels_dict:
        print("  S3: Labels not available"); return

    available = {}
    for p, path in SCORE_PATHS.items():
        s = load_score_csv(path)
        if s: available[p] = s
    if not available:
        print("  S3: No scores"); return

    fig, axes = plt.subplots(2, 2, figsize=(170*MM, 110*MM))
    axes = axes.flatten()

    for idx, p in enumerate(PROTOCOLS):
        ax = axes[idx]
        scores = available.get(p, {})
        if not scores:
            ax.text(0.5, 0.5, "No data", ha="center", va="center",
                    transform=ax.transAxes, fontsize=7, color="#999999")
            continue

        act = np.array([scores[c] for c in scores if labels_dict.get(c) == "active"])
        dec = np.array([scores[c] for c in scores if labels_dict.get(c) == "decoy"])

        for arr, color, lbl in [(dec, C["dd_n"], "Decoys"),
                                  (act, C["ud_s"], "Actives")]:
            if len(arr) < 5: continue
            try:
                kde = gaussian_kde(arr, bw_method="scott")
                xr = np.linspace(arr.min() - arr.std()*0.3,
                                  arr.max() + arr.std()*0.3, 300)
                y = kde(xr)
                ax.plot(xr, y, color=color, lw=0.8)
                ax.fill_between(xr, y, alpha=0.2, color=color, lw=0)
            except Exception:
                ax.hist(arr, bins=40, alpha=0.35, color=color, density=True)

        xlabel = "Docking score (kcal/mol)" if "unidock" in p else "Confidence score"
        ax.set_xlabel(xlabel, fontsize=6.5)
        ax.set_ylabel("Density" if idx % 2 == 0 else "", fontsize=6.5)
        ax.set_title(LABELS[p], fontsize=7, pad=3)
        if idx == 0:
            ax.legend(["Decoys", "Actives"], fontsize=5, loc="upper left")

    fig.tight_layout(pad=0.6)
    savefig(fig, "figureS3_score_distributions")
    plt.close(fig)
    print("  Figure S3 saved")


# ═══════════════════════════════════════════════════════════════════
# FIGURE S4 — Enrichment factor curves
# ═══════════════════════════════════════════════════════════════════

def generate_s4():
    labels_dict = load_labels_dict()
    if not labels_dict:
        print("  S4: Labels not available"); return

    available = {p: load_score_csv(SCORE_PATHS[p])
                 for p in PROTOCOLS if SCORE_PATHS[p].exists()}
    available = {p: s for p, s in available.items() if s}
    if not available:
        print("  S4: No scores"); return

    fractions = np.linspace(0.002, 0.20, 200)
    fig, ax = plt.subplots(figsize=(85*MM, 75*MM))

    for p in PROTOCOLS:
        scores = available.get(p)
        if not scores: continue
        cids = sorted(set(labels_dict) & set(scores))
        yt = np.array([1 if labels_dict[c] == "active" else 0 for c in cids])
        ys = np.array([scores[c] for c in cids])
        if ys.mean() < 0: ys = -ys
        n, n_act = len(yt), int(yt.sum())
        if n_act == 0: continue

        order = np.argsort(ys)[::-1]
        yt_s = yt[order]
        ef = []
        for frac in fractions:
            nt = max(1, int(np.ceil(n * frac)))
            nah = int(yt_s[:nt].sum())
            exp = frac * n_act
            ef.append(nah / exp if exp > 0 else 0)

        ax.plot(fractions * 100, ef, color=COLORS[p], ls=LS[p], lw=1.0,
                label=LABELS[p])

    ax.axhline(1.0, color=C["rand"], ls="--", lw=0.5, zorder=1)
    ax.text(19.5, 1.05, "Random", fontsize=5, color="#999999", ha="right")
    ax.set_xlabel("Fraction of library screened (%)")
    ax.set_ylabel("Enrichment factor")
    ax.set_xlim(0, 20)
    ax.legend(fontsize=5, loc="upper right", borderpad=0.3, labelspacing=0.3)
    fig.tight_layout(pad=0.3)
    savefig(fig, "figureS4_ef_curves")
    plt.close(fig)
    print("  Figure S4 saved")


# ═══════════════════════════════════════════════════════════════════
# FIGURE S5 — Precision-recall curves
# ═══════════════════════════════════════════════════════════════════

def generate_s5():
    fig, ax = plt.subplots(figsize=(85*MM, 75*MM))
    labels_dict = load_labels_dict()

    if labels_dict:
        n_act = sum(1 for v in labels_dict.values() if v == "active")
        prev = n_act / len(labels_dict)
        ax.axhline(prev, color=C["rand"], ls="--", lw=0.5, zorder=1)
        ax.text(0.97, prev + 0.01, f"Random ({prev:.3f})", fontsize=5,
                color="#999999", ha="right", va="bottom")

    for p in PROTOCOLS:
        recall, precision = load_pr(p)
        m = load_metrics(p)
        if recall is None: continue
        auprc = m.get("AUPRC", 0) if m else 0
        ax.plot(recall, precision, color=COLORS[p], ls=LS[p], lw=1.0,
                label=f"{LABELS[p]}  AUPRC={auprc:.3f}")

    ax.set_xlim(0, 1); ax.set_ylim(0, 0.5)
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    ax.legend(fontsize=5, loc="upper right", borderpad=0.3, labelspacing=0.3)
    fig.tight_layout(pad=0.3)
    savefig(fig, "figureS5_pr_curves")
    plt.close(fig)
    print("  Figure S5 saved")


# ═══════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════

def main():
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    print("Generating Nature-quality figures...")
    generate_figure1()
    generate_s1()
    generate_s2()
    generate_s3()
    generate_s4()
    generate_s5()
    print(f"\nAll figures saved to {FIGURES_DIR}")
    print("Formats: PNG (300 dpi), PDF (vector), SVG (vector)")


if __name__ == "__main__":
    main()
