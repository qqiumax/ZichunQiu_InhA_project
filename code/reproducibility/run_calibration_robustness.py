# -*- coding: utf-8 -*-
"""Package 1: decoy-resampling calibration robustness for InhA docking.

Uses existing Vina scores only. Outputs:
- split_metrics.csv
- threshold_summary.csv
- approved_stability.csv
- threshold_sensitivity.csv
- baseline_comparison.csv
- summary.json
- figures/*.pdf/png
"""
import os, json, math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score

BASE = r"D:\workspace\research\protein-drug\04-data\derived\docking"
OUT = r"D:\workspace\research\protein-drug\05-analysis\calibration_robustness"
FIG = os.path.join(OUT, "figures")
os.makedirs(FIG, exist_ok=True)
RNG = np.random.default_rng(20261209)
N_SPLITS = 1000
CAL_FRAC = 0.8
RECEPTORS = ["4DRE", "4DTI"]

# ---------- load ----------
def load_scores(fn):
    df = pd.read_csv(os.path.join(BASE, fn), encoding="utf-8-sig")
    df = df[df.status == "ok"].copy()
    df["lig_id"] = df.lig_id.astype(str)
    return df

all_df = {}
for rec in ["4DRE", "4DTI", "4U0J"]:
    all_df[rec] = load_scores(f"dock_{rec}_all.csv")

actives = sorted(set.intersection(*[
    set(all_df[r].loc[all_df[r].group == "active", "lig_id"]) for r in all_df]))
decoys = sorted(set.intersection(*[
    set(all_df[r].loc[all_df[r].group == "decoy", "lig_id"]) for r in all_df]))
assert len(actives) == 337, len(actives)
assert len(decoys) == 337, len(decoys)

def score_map(df):
    return dict(zip(df.lig_id, df.score.astype(float)))

S = {r: score_map(all_df[r]) for r in all_df}
approved = {}
for rec in RECEPTORS:
    d = load_scores(f"dock_{rec}_approved.csv")
    approved[rec] = score_map(d)
app_ids = sorted(set(approved["4DRE"]) & set(approved["4DTI"]))

# ---------- helpers ----------
def thresholds(cal_ids, rec, p):
    vals = np.array([S[rec][x] for x in cal_ids], dtype=float)
    return float(np.percentile(vals, p, method="lower"))

def auc_best(ids_pos, ids_neg):
    y = np.array([1] * len(ids_pos) + [0] * len(ids_neg))
    s = np.array([min(S[r][x] for r in RECEPTORS) for x in ids_pos] +
                 [min(S[r][x] for r in RECEPTORS) for x in ids_neg])
    return float(roc_auc_score(y, -s))

def ef_at(ids_pos, ids_neg, frac=0.05):
    all_ids = list(ids_pos) + list(ids_neg)
    y = np.array([1] * len(ids_pos) + [0] * len(ids_neg))
    s = np.array([min(S[r][x] for r in RECEPTORS) for x in all_ids])
    n_top = max(1, int(math.ceil(frac * len(all_ids))))
    top = np.argsort(s)[:n_top]
    return float((y[top].sum() / len(ids_pos)) / (n_top / len(all_ids)))

# ---------- resampling ----------
rows = []
approved_counts_top = {i: 0 for i in app_ids}
approved_counts_mid = {i: 0 for i in app_ids}
approved_counts_low = {i: 0 for i in app_ids}

for b in range(N_SPLITS):
    idx = RNG.permutation(len(decoys))
    n_cal = int(round(CAL_FRAC * len(decoys)))
    cal = [decoys[i] for i in idx[:n_cal]]
    test = [decoys[i] for i in idx[n_cal:]]

    tau = {}
    for rec in RECEPTORS:
        tau[rec] = {
            "p1": thresholds(cal, rec, 1),
            "p5": thresholds(cal, rec, 5),
            "p10": thresholds(cal, rec, 10),
        }

    pos_top = sum(all(S[r][x] <= tau[r]["p1"] for r in RECEPTORS) for x in actives)
    neg_top = sum(all(S[r][x] <= tau[r]["p1"] for r in RECEPTORS) for x in test)
    pos_mid = sum(all(S[r][x] <= tau[r]["p5"] for r in RECEPTORS) for x in actives)
    neg_mid = sum(all(S[r][x] <= tau[r]["p5"] for r in RECEPTORS) for x in test)

    # approved stability
    for x in app_ids:
        if all(approved[r][x] <= tau[r]["p1"] for r in RECEPTORS):
            approved_counts_top[x] += 1
        if all(approved[r][x] <= tau[r]["p5"] for r in RECEPTORS):
            approved_counts_mid[x] += 1
        if all(approved[r][x] <= tau[r]["p10"] for r in RECEPTORS):
            approved_counts_low[x] += 1

    rows.append({
        "split": b,
        **{f"tau_{r}_p1": tau[r]["p1"] for r in RECEPTORS},
        **{f"tau_{r}_p5": tau[r]["p5"] for r in RECEPTORS},
        "auc_best": auc_best(actives, test),
        "active_top": pos_top, "decoy_top": neg_top,
        "active_mid": pos_mid, "decoy_mid": neg_mid,
        "n_test_decoy": len(test),
    })

split_df = pd.DataFrame(rows)
split_df.to_csv(os.path.join(OUT, "split_metrics.csv"), index=False, encoding="utf-8-sig")

# summary
def ci(v):
    v = np.asarray(v, dtype=float)
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]

summary = {}
for col in ["auc_best", "active_top", "decoy_top", "active_mid", "decoy_mid"]:
    summary[col] = {"median": float(split_df[col].median()), "ci95": ci(split_df[col])}
for rec in RECEPTORS:
    for p in ["p1", "p5"]:
        c = f"tau_{rec}_{p}"
        summary[c] = {"median": float(split_df[c].median()), "ci95": ci(split_df[c])}
summary["n_splits"] = N_SPLITS
summary["cal_frac"] = CAL_FRAC
summary["n_actives"] = len(actives)
summary["n_decoys"] = len(decoys)
summary["n_approved_scored"] = len(app_ids)
with open(os.path.join(OUT, "summary.json"), "w", encoding="utf-8") as fh:
    json.dump(summary, fh, ensure_ascii=False, indent=2)

# approved stability
rows2 = []
for x in app_ids:
    top = approved_counts_top[x] / N_SPLITS
    mid = approved_counts_mid[x] / N_SPLITS
    low = approved_counts_low[x] / N_SPLITS
    if top >= 0.8:
        tier = "stable_top"
    elif top >= 0.2:
        tier = "boundary_top"
    elif mid >= 0.8:
        tier = "stable_middle"
    elif mid >= 0.2:
        tier = "boundary_middle"
    else:
        tier = "abstain"
    rows2.append({
        "lig_id": x,
        "score_4DRE": approved["4DRE"][x],
        "score_4DTI": approved["4DTI"][x],
        "best_score": min(approved["4DRE"][x], approved["4DTI"][x]),
        "top_freq": top,
        "middle_freq": mid,
        "p10_freq": low,
        "tier": tier,
    })
stab = pd.DataFrame(rows2).sort_values(["top_freq", "middle_freq"], ascending=False)
stab.to_csv(os.path.join(OUT, "approved_stability.csv"), index=False, encoding="utf-8-sig")

# ---------- threshold sensitivity on full decoys ----------
ps = [0.5, 1, 2, 5, 10, 50]
tau_full = {p: {r: thresholds(decoys, r, p) for r in RECEPTORS} for p in ps}
sel = {}
for p in ps:
    sel[p] = [x for x in app_ids if all(approved[r][x] <= tau_full[p][r] for r in RECEPTORS)]
rows3 = []
for p in ps:
    rows3.append({
        "percentile": p,
        "tau_4DRE": tau_full[p]["4DRE"],
        "tau_4DTI": tau_full[p]["4DTI"],
        "n_selected": len(sel[p]),
    })
pd.DataFrame(rows3).to_csv(os.path.join(OUT, "threshold_sensitivity.csv"), index=False, encoding="utf-8-sig")

# Jaccard matrix
J = np.zeros((len(ps), len(ps)))
for i, a in enumerate(ps):
    for j, b in enumerate(ps):
        A, B = set(sel[a]), set(sel[b])
        J[i, j] = len(A & B) / len(A | B) if (A | B) else 1.0
pd.DataFrame(J, index=[f"p{p}" for p in ps], columns=[f"p{p}" for p in ps]).to_csv(
    os.path.join(OUT, "threshold_jaccard.csv"), encoding="utf-8-sig")

# ---------- baseline comparison ----------
# raw best score top 1%/5% vs calibrated p1/p5, same test decoys
base_rows = []
for b in range(min(200, N_SPLITS)):
    idx = RNG.permutation(len(decoys))
    n_cal = int(round(CAL_FRAC * len(decoys)))
    test = [decoys[i] for i in idx[n_cal:]]
    tau = {r: {"p1": thresholds([decoys[i] for i in idx[:n_cal]], r, 1),
               "p5": thresholds([decoys[i] for i in idx[:n_cal]], r, 5)} for r in RECEPTORS}
    # calibrated
    cal_top = {x for x in actives + test if all(S[r][x] <= tau[r]["p1"] for r in RECEPTORS)}
    cal_mid = {x for x in actives + test if all(S[r][x] <= tau[r]["p5"] for r in RECEPTORS)}
    # raw top same N as calibrated, by best score
    universe = actives + test
    best = {x: min(S[r][x] for r in RECEPTORS) for x in universe}
    for label, cset in [("top", cal_top), ("middle", cal_mid)]:
        n = len(cset)
        raw = set(sorted(universe, key=lambda x: best[x])[:n]) if n else set()
        def active_frac(s):
            return sum(1 for x in s if x in actives) / max(1, len(s))
        base_rows.append({
            "split": b, "level": label, "n": n,
            "cal_active_frac": active_frac(cset),
            "raw_active_frac": active_frac(raw),
            "jaccard": len(cset & raw) / len(cset | raw) if (cset | raw) else 1.0,
        })
base = pd.DataFrame(base_rows)
base.to_csv(os.path.join(OUT, "baseline_comparison.csv"), index=False, encoding="utf-8-sig")

# ---------- figures ----------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})
# threshold distributions
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), layout="constrained")
for ax, rec in zip(axes, RECEPTORS):
    ax.hist(split_df[f"tau_{rec}_p1"], bins=30, color="#0072B2", alpha=.8, label="p1")
    ax.hist(split_df[f"tau_{rec}_p5"], bins=30, color="#D55E00", alpha=.5, label="p5")
    ax.set_title(rec); ax.set_xlabel("Vina threshold (kcal/mol)"); ax.set_ylabel("splits")
    ax.legend(frameon=False)
fig.savefig(os.path.join(FIG, "fig_threshold_distribution.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig_threshold_distribution.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# auc/ef distributions
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), layout="constrained")
axes[0].hist(split_df["auc_best"], bins=30, color="#009E73")
axes[0].axvline(.5, color="k", ls=":", lw=1); axes[0].set_title("AUC (test decoys)")
axes[1].hist(split_df["active_top"], bins=30, color="#CC79A7")
axes[1].axvline(1, color="k", ls=":", lw=1); axes[1].set_title("Active top-band hits")
for ax in axes: ax.set_ylabel("splits")
fig.savefig(os.path.join(FIG, "fig_enrichment_distribution.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig_enrichment_distribution.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# stability
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), layout="constrained")
axes[0].hist(stab["top_freq"], bins=30, color="#0072B2")
axes[0].set_xlabel("fraction of splits in top band"); axes[0].set_ylabel("approved drugs")
axes[0].set_title("Top-band stability")
c = np.sort(stab["top_freq"].values)[::-1]
axes[1].plot(np.arange(1, len(c)+1), c, color="#D55E00")
axes[1].set_xlabel("rank"); axes[1].set_ylabel("top-band frequency"); axes[1].set_ylim(0,1.02)
axes[1].set_title("Stability decay")
fig.savefig(os.path.join(FIG, "fig_stability.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig_stability.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# Jaccard heatmap
fig, ax = plt.subplots(figsize=(3.8, 3.4), layout="constrained")
im = ax.imshow(J, vmin=0, vmax=1, cmap="viridis")
ax.set_xticks(range(len(ps))); ax.set_xticklabels([f"p{p}" for p in ps])
ax.set_yticks(range(len(ps))); ax.set_yticklabels([f"p{p}" for p in ps])
ax.set_title("Shortlist Jaccard")
fig.colorbar(im, ax=ax, shrink=.8)
fig.savefig(os.path.join(FIG, "fig_threshold_jaccard.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig_threshold_jaccard.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# baseline
fig, ax = plt.subplots(figsize=(4.2, 2.6), layout="constrained")
for level, color in [("top", "#0072B2"), ("middle", "#D55E00")]:
    d = base[base.level == level]
    ax.scatter(d["cal_active_frac"], d["raw_active_frac"], s=8, alpha=.35, color=color, label=level)
ax.plot([0,1], [0,1], color="k", ls=":", lw=1)
ax.set_xlabel("calibrated active fraction"); ax.set_ylabel("raw top-N active fraction")
ax.legend(frameon=False)
fig.savefig(os.path.join(FIG, "fig_baseline.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(FIG, "fig_baseline.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# markdown summary
def fmt(k):
    s = summary[k]
    return f"{s['median']:.3f} [{s['ci95'][0]:.3f}, {s['ci95'][1]:.3f}]"

md = f"""# Calibration robustness — package 1

## Design
- {N_SPLITS} random decoy splits; {int(CAL_FRAC*100)}% calibration / {int((1-CAL_FRAC)*100)}% test.
- 337 actives, 337 decoys, {len(app_ids)} approved drugs with both receptor scores.
- Thresholds: 1st and 5th percentile of calibration decoys.
- Best-of-two receptor score for AUC/EF; top/middle bands require both receptors.

## Split-level results (median [95% CI])
- AUC: {fmt('auc_best')}
- EF5: not estimated (20% held-out decoy test set is too small; top-5% can be all actives).
- Active top-band count: {fmt('active_top')} / 337
- Decoy top-band count: {fmt('decoy_top')} / 67 (test decoys)
- Active middle-band count: {fmt('active_mid')} / 337
- Decoy middle-band count: {fmt('decoy_mid')} / 67

## Thresholds (median [95% CI])
"""
for rec in RECEPTORS:
    md += f"- {rec} p1: {fmt(f'tau_{rec}_p1')}; p5: {fmt(f'tau_{rec}_p5')}\n"
md += f"""
## Approved-drug stability
- stable_top (top-band frequency >= 0.8): {(stab.tier=='stable_top').sum()}
- boundary_top (0.2-0.8): {(stab.tier=='boundary_top').sum()}
- stable_middle: {(stab.tier=='stable_middle').sum()}
- boundary_middle: {(stab.tier=='boundary_middle').sum()}
- abstain: {(stab.tier=='abstain').sum()}

Top 10 by top-band frequency:
"""
for _, r in stab.head(10).iterrows():
    md += f"- {r.lig_id}: top={r.top_freq:.2f}, middle={r.middle_freq:.2f}, best={r.best_score:.2f}\n"
md += """
## Threshold sensitivity
"""
for _, r in pd.DataFrame(rows3).iterrows():
    md += f"- p{r.percentile}: {r.n_selected} selected; 4DRE {r.tau_4DRE:.2f}, 4DTI {r.tau_4DTI:.2f}\n"
md += """
## Baseline
- Compare calibrated top/middle set with raw best-score top-N of the same size.
- See `baseline_comparison.csv` and `figures/fig_baseline.pdf`.

## Files
- `split_metrics.csv`
- `approved_stability.csv`
- `threshold_sensitivity.csv`
- `threshold_jaccard.csv`
- `baseline_comparison.csv`
- `summary.json`
- `figures/`
"""
with open(os.path.join(OUT, "SUMMARY.md"), "w", encoding="utf-8") as fh:
    fh.write(md)

print("done", OUT)
