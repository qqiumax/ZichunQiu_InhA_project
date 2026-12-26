#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Draw the threshold-calibration audit figure from archived analysis tables."""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = HERE / "generated_threshold_audit"
SRC = REPO / "data" / "calibration_robustness"
OUT.mkdir(exist_ok=True)

plt.rcParams.update(
    {
        "font.size": 9.5,
        "axes.titlesize": 10.3,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "savefig.dpi": 300,
    }
)

BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
GRAY = "#8C8C8C"


def main():
    splits = pd.read_csv(SRC / "split_metrics.csv")
    approved = pd.read_csv(SRC / "approved_stability.csv")
    thresh = pd.read_csv(SRC / "threshold_sensitivity.csv")
    baseline = pd.read_csv(SRC / "baseline_comparison.csv")

    fig, axes = plt.subplots(2, 2, figsize=(10.6, 8.2))

    # (a) AUC distribution across resamplings.
    ax = axes[0, 0]
    auc = splits["auc_best"].to_numpy(float)
    med = float(np.median(auc))
    lo, hi = np.quantile(auc, [0.025, 0.975])
    ax.hist(auc, bins=np.linspace(0.57, 0.80, 30), color=BLUE, edgecolor="white", linewidth=0.45)
    ax.axvline(med, color="#163B56", lw=1.5)
    ax.axvline(lo, color="#163B56", lw=1.0, ls="--")
    ax.axvline(hi, color="#163B56", lw=1.0, ls="--")
    ax.set_xlim(0.57, 0.80)
    ax.set_xlabel("Held-out-decoy AUC, best of two receptors")
    ax.set_ylabel("Number of 80/20 splits")
    ax.set_title("a  Average ranking signal is reproducible", loc="left")
    ax.text(0.03, 0.96, f"Median = {med:.3f}\n95% interval = {lo:.3f}–{hi:.3f}\n1,000 splits", transform=ax.transAxes, va="top", fontsize=8.3, bbox=dict(facecolor="white", edgecolor="#D0D0D0", boxstyle="round,pad=0.3"))
    ax.grid(axis="y", alpha=0.16, lw=0.6)

    # (b) Stability categories.
    ax = axes[0, 1]
    counts = approved["tier"].value_counts()
    cats = [("stable_top", "Stable top", 0), ("boundary_top", "Boundary top", 1), ("stable_middle", "Stable middle", 2), ("boundary_middle", "Boundary middle", 3), ("abstain", "No stable band", 4)]
    ys = np.arange(len(cats))
    vals = [int(counts.get(k, 0)) for k, _, _ in cats]
    cols = [GREEN, ORANGE, BLUE, "#56B4E9", GRAY]
    # Render nonzero counts on a log axis; put zero as a labelled marker at the left.
    ax.set_xscale("log")
    for y, v, c in zip(ys, vals, cols):
        if v > 0:
            ax.barh(y, v, color=c, height=0.63)
        ax.text(max(v, 1) * 1.18 if v > 0 else 1.0, y, str(v), va="center", fontsize=8.3)
    ax.set_yticks(ys)
    ax.set_yticklabels([lab for _, lab, _ in cats])
    ax.invert_yaxis()
    ax.set_xlim(0.8, 6000)
    ax.set_xlabel("Approved molecules (log scale)")
    ax.set_title("b  No molecule is a stable top-band member", loc="left")
    ax.grid(axis="x", which="major", alpha=0.16, lw=0.6)

    # (c) Shortlist size as a function of cutoff percentile.
    ax = axes[1, 0]
    labels = [f"p{x:g}" for x in thresh["percentile"]]
    x = np.arange(len(labels))
    vals = thresh["n_selected"].to_numpy(int)
    bars = ax.bar(x, vals, color="#CC79A7", width=0.68)
    for xi, v in zip(x, vals):
        ax.text(xi, v + max(vals) * 0.018, str(v), ha="center", va="bottom", fontsize=8.3)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, max(vals) * 1.14)
    ax.set_xlabel("Decoy percentile used as threshold")
    ax.set_ylabel("Approved molecules selected by both receptors")
    ax.set_title("c  The shortlist is a threshold choice", loc="left")
    ax.text(0.03, 0.96, "Jaccard overlap of p1 and p5 lists = 0.071\np1 vs p10 = 0.022", transform=ax.transAxes, va="top", fontsize=8.3, bbox=dict(facecolor="white", edgecolor="#D0D0D0", boxstyle="round,pad=0.3"))
    ax.grid(axis="y", alpha=0.16, lw=0.6)

    # (d) Calibrated vs raw-score active purity at matched shortlist size.
    ax = axes[1, 1]
    levels = ["top", "middle"]
    better, tie, worse = [], [], []
    for lev in levels:
        d = baseline[baseline["level"] == lev]
        diff = d["cal_active_frac"] - d["raw_active_frac"]
        better.append(int((diff > 1e-12).sum()))
        tie.append(int((diff.abs() <= 1e-12).sum()))
        worse.append(int((diff < -1e-12).sum()))
    yy = np.array([1, 0])
    labels2 = ["Top band", "Middle band"]
    left = np.zeros(2)
    for arr, col, lab in [(better, GREEN, "Calibrated higher"), (tie, GRAY, "Tie"), (worse, ORANGE, "Raw score higher")]:
        arr = np.array(arr)
        ax.barh(yy, arr, left=left, color=col, height=0.48, label=lab)
        for y, v, l in zip(yy, arr, left):
            if v > 8:
                ax.text(l + v / 2, y, str(int(v)), ha="center", va="center", fontsize=8.2, color="white" if col != GRAY else "#222222")
        left += arr
    ax.set_yticks(yy)
    ax.set_yticklabels(labels2)
    ax.set_xlim(0, 210)
    ax.set_xlabel("Number of 80/20 splits (200 per band)")
    ax.set_title("d  Calibrated cutoffs do not beat raw scores", loc="left")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.39), ncol=3, fontsize=7.9)
    ax.grid(axis="x", alpha=0.16, lw=0.6)

    fig.suptitle("Stability audit of decoy-calibrated approved-drug priority bands", fontsize=12.2, fontweight="bold", y=1.01)
    fig.text(0.5, -0.015, "Panels a to c use 1,000 random 80/20 splits of the 337 decoys. Actives and approved drugs do not enter threshold fitting. Panel d compares active purity at equal selected-set size. These resampling analyses are exploratory additions to the original retrospective calibration.", ha="center", fontsize=7.7, color="#444444")
    fig.tight_layout()
    fig.savefig(OUT / "fig4_threshold_audit.png", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / "fig4_threshold_audit.pdf", bbox_inches="tight", facecolor="white")
    print("Wrote fig4_threshold_audit.pdf/png")


if __name__ == "__main__":
    main()
