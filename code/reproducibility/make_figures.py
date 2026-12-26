#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Draw diagnostic figures from the tables produced by run_diagnostics.py."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


CODE = Path(__file__).resolve().parent
REPO = CODE.parents[1]
DATA = REPO / "data" / "md_diagnostics"
OUT = CODE / "generated_md_diagnostics"
OUT.mkdir(exist_ok=True)

plt.rcParams.update(
    {
        "font.size": 9.5,
        "axes.titlesize": 10.5,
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

COL = {
    "entrectinib_s42": "#0072B2",
    "entrectinib_s43": "#0072B2",
    "entrectinib_s44": "#D55E00",
    "entrectinib_s45": "#009E73",
    "entrectinib_s46": "#CC79A7",
    "entrectinib_s47": "#E69F00",
    "decoy_s42": "#56B4E9",
    "decoy_s43": "#333333",
    "decoy_s44": "#7A7A7A",
}


def save(fig, stem):
    fig.savefig(OUT / f"{stem}.png", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def running_figure(run):
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 6.8), sharex="col")
    metrics = [("dG_MMGBSA_running", "dG MM/GBSA (kcal/mol)"), ("IE_running", "IE correction (kcal/mol)"), ("dG_eff_running", r"$\Delta G_{\mathrm{eff}}$ (kcal/mol)")]
    for row, (names, label_prefix, ls) in enumerate(
        [
            ([f"entrectinib_s{s}" for s in range(43, 48)], "Entrectinib", "-"),
            (["decoy_s42", "decoy_s43", "decoy_s44"], "Decoy", "--"),
        ]
    ):
        for col, (metric, ylab) in enumerate(metrics):
            ax = axes[row, col]
            for name in names:
                g = run[run.system == name]
                g = g[g.n_prefix >= 10]
                seed = int(g.seed.iloc[0])
                ax.plot(g.time_ns, g[metric], color=COL[name], lw=1.55, ls=ls, label=f"seed {seed}")
            ax.set_xlim(5, 20)
            ax.set_xlabel("Simulation time (ns)")
            if col == 0:
                ax.set_ylabel(ylab)
            else:
                ax.set_ylabel(ylab)
            ax.grid(alpha=0.18, lw=0.6)
            if col == 0:
                ax.legend(loc="best", handlelength=2.0)
            ax.set_title(f"{label_prefix} {['MM/GBSA', 'IE', 'effective'][col]}", loc="left")
            if row == 0 and col == 2:
                ax.set_title("Entrectinib effective estimate", loc="left")
    fig.suptitle("Running MM/GBSA+IE estimates from prefixes of each 5–20 ns analysis window", fontsize=12, fontweight="bold", y=1.01)
    fig.text(0.5, -0.01, "Each point is the estimate obtained if the trajectory had ended at that frame. Curves begin after the first 10 frames (~1.8 ns) to avoid unstable one-frame IE estimates. Solid lines show entrectinib seeds 43–47. Dashed lines show decoy seeds 42–44.", ha="center", fontsize=8.3, color="#444444")
    fig.tight_layout()
    save(fig, "fig1_running_estimates")


def block_figure(blockdf):
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    for ax, (metric, ylab, title) in zip(
        axes,
        [("dG_MMGBSA", "dG MM/GBSA (kcal/mol)", "MM/GBSA term"), ("dG_eff", r"$\Delta G_{\mathrm{eff}}$ (kcal/mol)", "Effective estimate")],
    ):
        for name in [f"entrectinib_s{s}" for s in range(43, 48)] + ["decoy_s42", "decoy_s43", "decoy_s44"]:
            g = blockdf[blockdf.system == name].sort_values("block")
            if g.empty:
                continue
            x = np.arange(1, len(g) + 1)
            is_lead = name.startswith("entrectinib")
            ax.plot(
                x,
                g[metric],
                color=COL[name],
                marker="o" if is_lead else "s",
                ms=4.2 if is_lead else 3.8,
                lw=1.6 if is_lead else 1.3,
                ls="-" if is_lead else "--",
                label=("Entrectinib " if is_lead else "Decoy ") + f"s{int(g.seed.iloc[0])}",
            )
        ax.set_xticks([1, 2, 3, 4, 5])
        ax.set_xticklabels(["5–8", "8–11", "11–14", "14–17", "17–20"], rotation=0)
        ax.set_xlabel("Consecutive ~3 ns block of the 5–20 ns window")
        ax.set_ylabel(ylab)
        ax.set_title(title, loc="left")
        ax.grid(alpha=0.18, lw=0.6)
        ax.axhline(0, color="None")
        handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.105), fontsize=8)
    fig.suptitle("Block means. Late-window drift in some seeds, not in others", fontsize=12, fontweight="bold", y=1.02)
    fig.tight_layout()
    save(fig, "fig2_block_means")


def variance_figure(sumdf, summary):
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8), gridspec_kw={"width_ratios": [1.35, 1]})
    ax = axes[0]
    ordered = [f"entrectinib_s{s}" for s in range(43, 48)] + ["decoy_s42", "decoy_s43", "decoy_s44"]
    sub = sumdf.set_index("system").loc[ordered]
    y = np.arange(len(ordered))[::-1]
    for yi, (name, r) in zip(y, sub.iterrows()):
        is_lead = name.startswith("entrectinib")
        final = r.dG_eff
        lo = final - r.boot_ci95_lo_eff_L5
        hi = r.boot_ci95_hi_eff_L5 - final
        ax.errorbar(final, yi, xerr=[[lo], [hi]], fmt="o" if is_lead else "s", color=COL[name], ecolor="#555555", elinewidth=1.15, capsize=2.5, ms=6.0, zorder=3)
        ax.text(final + (0.25 if is_lead else 0.25), yi + 0.17, f"{final:.2f}", fontsize=7.8, color="#222222")
    ax.set_yticks(y)
    ax.set_yticklabels([f"Entrectinib s{int(sub.loc[n].seed)}" if n.startswith("entrectinib") else f"Decoy s{int(sub.loc[n].seed)}" for n in ordered])
    lead_mean = sub.loc[[n for n in ordered if n.startswith("entrectinib")], "dG_eff"].mean()
    decoy_mean = sub.loc[[n for n in ordered if n.startswith("decoy")], "dG_eff"].mean()
    ax.axvline(lead_mean, color="#004D73", lw=1, ls=":", label=f"Lead mean = {lead_mean:.2f}")
    ax.axvline(decoy_mean, color="#555555", lw=1, ls=":", label=f"Decoy mean = {decoy_mean:.2f}")
    ax.set_xlabel(r"Final $\Delta G_{\mathrm{eff}}$ (kcal/mol), where more negative is more favorable")
    ax.set_title("Seed-end estimates with within-run uncertainty", loc="left")
    ax.legend(loc="lower right", fontsize=7.8)
    ax.grid(axis="x", alpha=0.18, lw=0.6)
    ax.set_xlim(min(sub.dG_eff - (sub.dG_eff - sub.boot_ci95_lo_eff_L5)) - 2.2, max(sub.dG_eff + (sub.boot_ci95_hi_eff_L5 - sub.dG_eff)) + 2.4)

    ax = axes[1]
    metrics = ["dG_MMGBSA", "dG_eff"]
    x = np.arange(len(metrics))
    width = 0.25
    between = [summary["variance_reproduction_lead_replicates"][m]["between_seed_sd"] for m in metrics]
    within5 = [summary["variance_reproduction_lead_replicates"][m]["within_run_bootstrap_se_L5_median"] for m in metrics]
    within10 = [summary["variance_reproduction_lead_replicates"][m]["within_run_bootstrap_se_L10_median"] for m in metrics]
    bars = [
        ax.bar(x - width, between, width, color="#1F4E79", label="Between-seed SD"),
        ax.bar(x, within5, width, color="#D55E00", label="Median within-run SE, 1 ns blocks"),
        ax.bar(x + width, within10, width, color="#F0B27A", label="Median within-run SE, 2 ns blocks"),
    ]
    for group in bars:
        for patch in group:
            h = patch.get_height()
            ax.text(patch.get_x() + patch.get_width() / 2, h + 0.15, f"{h:.2f}", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x)
    ax.set_xticklabels(["MM/GBSA term", r"$\Delta G_{\mathrm{eff}}$"])
    ax.set_ylabel("Spread (kcal/mol)")
    ax.set_title("Typical between-seed spread vs within-run SE", loc="left")
    ax.legend(loc="upper left", fontsize=7.2)
    ax.set_ylim(0, max(between) * 1.32)
    ax.grid(axis="y", alpha=0.18, lw=0.6)
    fig.suptitle("Between-seed dispersion exceeds typical within-run uncertainty, but per-seed error bars are wide", fontsize=11.6, fontweight="bold", y=1.03)
    fig.text(0.5, -0.025, "Panel a error bars are 95% moving-block bootstrap CIs (1 ns blocks) from one trajectory and measure within-run precision only. Panel b is descriptive. A random-effects variance component was not reliably estimable from five seeds.", ha="center", fontsize=7.8, color="#444444")
    fig.tight_layout()
    save(fig, "fig3_within_vs_between")


def seed42_figure(extrun, shortrun, win, rmsdwin):
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.85), gridspec_kw={"width_ratios": [1.45, 1, 1.05]})
    ax = axes[0]
    ax.axvspan(5, 20, color="#E8F3FA", zorder=0)
    ax.plot(extrun.time_ns, extrun.dG_eff_running, color="#D55E00", lw=1.4, label="Sparse 1 ns grid, to 102 ns")
    s = shortrun[shortrun.system == "entrectinib_s42"]
    ax.plot(s.time_ns, s.dG_eff_running, color="#0072B2", lw=1.8, label="Dense 0.2 ns grid, to 20 ns")
    ax.scatter([20, 102], [s.dG_eff_running.iloc[-1], extrun.dG_eff_running.iloc[-1]], color=["#0072B2", "#D55E00"], s=24, zorder=4)
    ax.annotate(f"−43.48", (20, s.dG_eff_running.iloc[-1]), xytext=(-8, 9), textcoords="offset points", ha="right", fontsize=8, color="#0072B2")
    ax.annotate(f"−42.44", (102, extrun.dG_eff_running.iloc[-1]), xytext=(-32, -15), textcoords="offset points", fontsize=8, color="#D55E00")
    ax.set_xlim(5, 104)
    ax.set_xlabel("Simulation time included (ns)")
    ax.set_ylabel(r"Running $\Delta G_{\mathrm{eff}}$ (kcal/mol)")
    ax.set_title("Seed 42 extended sparse MM/GBSA series", loc="left")
    ax.legend(loc="lower right", fontsize=7.3)
    ax.grid(alpha=0.18, lw=0.6)

    ax = axes[1]
    yy = np.arange(len(win))[::-1]
    ax.barh(yy, win.dG_eff, color="#CC79A7", height=0.65)
    for yi, v in zip(yy, win.dG_eff):
        ax.text(v - 0.25, yi, f"{v:.2f}", va="center", ha="right", fontsize=8, color="#222222")
    ax.set_yticks(yy)
    ax.set_yticklabels(win.window + " ns")
    ax.set_xlim(min(win.dG_eff) - 3.5, max(win.dG_eff) + 1)
    ax.set_xlabel(r"$\Delta G_{\mathrm{eff}}$ (kcal/mol)")
    ax.set_title("Same run, 15-ns window estimates", loc="left")
    ax.grid(axis="x", alpha=0.18, lw=0.6)

    ax = axes[2]
    x = np.arange(len(rmsdwin))
    ax.errorbar(x, rmsdwin.mean_A, yerr=rmsdwin.sd_A, color="#009E73", marker="o", ms=4.5, lw=1.4, capsize=2.5, label="Mean ± SD")
    ax.set_xticks(x)
    ax.set_xticklabels([w.split("-")[0] for w in rmsdwin.window], rotation=0, fontsize=7.5)
    ax.set_xlabel("20 ns window start (ns)")
    ax.set_ylabel("Ligand RMSD after Cα alignment (Å)")
    ax.set_title("Seed 42 processed RMSD series", loc="left")
    ax.grid(alpha=0.18, lw=0.6)
    ax.legend(loc="lower right")
    fig.suptitle("The long seed-42 trajectory looks fairly settled but does not prove free-energy convergence", fontsize=11.4, fontweight="bold", y=1.03)
    fig.text(0.5, -0.045, "The seed 42 extended series uses 1 ns-spaced frames (n=98). The short dense series uses 0.2 ns spacing (n=76). Frame-grid sensitivity and length are confounded here. Five-window estimates each use only 15 frames.", ha="center", fontsize=7.8, color="#444444")
    fig.tight_layout()
    save(fig, "fig4_seed42_extended")


def pose_figure(posedf, sumdf):
    d = posedf.merge(sumdf[["system", "dG_eff"]], on="system", how="left")
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.05))
    for ax, (ycol, ylab, title) in zip(
        axes,
        [
            ("rmsd_last2ns_mean_A", "Ligand RMSD, last 2 ns (Å)", "Ligand rearrangement vs final estimate"),
            ("mean_key_contacts_allatom", "Mean key-residue contacts per frame (of 5)", "Key contacts vs final estimate"),
        ],
    ):
        for _, r in d.iterrows():
            is_lead = r.system.startswith("entrectinib")
            ax.scatter(r.dG_eff, r[ycol], s=60 if is_lead else 48, marker="o" if is_lead else "s", color=COL[r.system], edgecolor="white", linewidth=0.6, zorder=3)
            label = f"s{int(r.seed)}"
            ax.annotate(label, (r.dG_eff, r[ycol]), xytext=(5, 4), textcoords="offset points", fontsize=8)
        ax.set_xlabel(r"Final $\Delta G_{\mathrm{eff}}$ (kcal/mol), where more negative is more favorable")
        ax.set_ylabel(ylab)
        ax.set_title(title, loc="left")
        ax.grid(alpha=0.18, lw=0.6)
    # Annotations computed from the displayed rows.
    rho1, p1 = stats.spearmanr(d.dG_eff, d.rmsd_last2ns_mean_A)
    l = d[d.system.str.startswith("entrectinib")]
    rho2, p2 = stats.spearmanr(l.dG_eff, l.mean_key_contacts_allatom)
    from matplotlib.lines import Line2D

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#555555", markersize=7, label="Entrectinib replicate"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#555555", markersize=6.5, label="Decoy replicate"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.035), ncol=2, fontsize=8)
    fig.suptitle("Pose diagnostics across independent seeds are exploratory (n = 7)", fontsize=11.5, fontweight="bold", y=1.02)
    fig.text(
        0.5,
        -0.075,
        f"Left panel, all 7 runs, Spearman ρ = {rho1:.2f}, p = {p1:.3f}. Mixed ligands, not causal. Right panel, entrectinib only (n = 5), ρ = {rho2:.2f}, p = {p2:.3f}. Entrectinib 3.95–5.00 contacts, decoys 2.36–2.51.",
        ha="center",
        fontsize=7.8,
        color="#444444",
    )
    fig.tight_layout()
    save(fig, "fig5_pose_energy")


def main():
    run = pd.read_csv(DATA / "energy_running_estimates.csv")
    blockdf = pd.read_csv(DATA / "energy_block_means.csv")
    sumdf = pd.read_csv(DATA / "energy_seed_summary.csv")
    posedf = pd.read_csv(DATA / "pose_seed_summary.csv")
    extrun = pd.read_csv(DATA / "seed42_extended_running_estimates.csv")
    win = pd.read_csv(DATA / "seed42_sparse_windows.csv")
    rmsdwin = pd.read_csv(DATA / "seed42_rmsd_by_20ns.csv")
    import json

    summary = json.loads((DATA / "diagnostics_summary.json").read_text(encoding="utf-8"))
    running_figure(run)
    block_figure(blockdf)
    variance_figure(sumdf, summary)
    seed42_figure(extrun, run[run.system == "entrectinib_s42"], win, rmsdwin)
    pose_figure(posedf, sumdf)
    print("Wrote figures to", OUT)


if __name__ == "__main__":
    main()
