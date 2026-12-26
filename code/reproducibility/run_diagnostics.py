#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Diagnose within-run convergence and between-seed reproducibility of the
entrectinib/4DRE and property-matched-decoy MM/GBSA+IE replicates.

This script is read-only with respect to the source trajectories and tables.
All outputs are written beside this file. Trajectory copies needed to patch the
DCD header are made in a temporary subdirectory here and removed afterwards.
"""
from __future__ import annotations

import csv
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ARCHIVE = Path(r"D:\scratch\protein-drug\md\archive\replicates-2026-11-22")
ANALYSIS = ARCHIVE / "analysis"
RAW_PDB = PROJECT / "04-data" / "raw" / "pdb" / "4DRE.pdb"
KB = 0.0019872041 * 300.0  # kcal/mol, matching mmgbsa_ie_generic.py
DT_NS = 0.2
N_BOOT = 4000
BOOT_SEED = 20261226


SYSTEMS = {
    "entrectinib_s42": dict(
        group="lead_primary",
        ligand="entrectinib",
        seed=42,
        terms=Path(r"D:\scratch\mmgbsa_entrectinib_s2\mmgbsa_terms.csv"),
        meta=Path(r"D:\scratch\mmgbsa_entrectinib_s2\mmgbsa_ie.json"),
        md_dir=Path(r"D:\scratch\protein-drug\md\entrectinib_4DRE"),
    ),
    **{
        f"entrectinib_s{s}": dict(
            group="lead_replicate",
            ligand="entrectinib",
            seed=s,
            terms=ANALYSIS / f"mmgbsa_seed{s}" / "mmgbsa_terms.csv",
            meta=ANALYSIS / f"mmgbsa_seed{s}" / "mmgbsa_ie.json",
            md_dir=ARCHIVE / f"entrectinib_4DRE_seed{s}",
        )
        for s in range(43, 48)
    },
    "decoy_s42": dict(
        group="decoy_primary",
        ligand="decoy",
        seed=42,
        terms=Path(r"D:\scratch\mmgbsa_decoy_final\mmgbsa_terms.csv"),
        meta=Path(r"D:\scratch\mmgbsa_decoy_final\mmgbsa_ie.json"),
        md_dir=Path(r"D:\scratch\protein-drug\md\decoyPQDR_4DRE"),
    ),
    **{
        f"decoy_s{s}": dict(
            group="decoy_replicate",
            ligand="decoy",
            seed=s,
            terms=ANALYSIS / f"mmgbsa_decoy_seed{s}" / "mmgbsa_terms.csv",
            meta=ANALYSIS / f"mmgbsa_decoy_seed{s}" / "mmgbsa_ie.json",
            md_dir=ARCHIVE / f"decoyPQDR_4DRE_seed{s}",
        )
        for s in (43, 44)
    },
}

EXTENDED_SEED42 = Path(r"D:\scratch\mmgbsa_entrectinib_5_20\mmgbsa_terms.csv")
PRIMARY_RMSD = PROJECT / "06-figures" / "data" / "md_rmsd.csv"

LEAD_REPS = [f"entrectinib_s{s}" for s in range(43, 48)]
LEAD_ALL = ["entrectinib_s42"] + LEAD_REPS
DECOY_ALL = ["decoy_s42", "decoy_s43", "decoy_s44"]


def ie_from_energy(e: np.ndarray) -> float:
    """Interaction-entropy correction used by mmgbsa_ie_generic.py."""
    e = np.asarray(e, dtype=float)
    c = e - e.mean()
    z = c / KB
    m = float(z.max())
    return float(KB * (m + math.log(float(np.mean(np.exp(z - m))))))


def mean_effective(d_total: np.ndarray, e_nonbonded: np.ndarray) -> float:
    return float(np.mean(d_total) + ie_from_energy(e_nonbonded))


def sample_sd(x) -> float:
    x = np.asarray(x, dtype=float)
    return float(np.std(x, ddof=1)) if len(x) > 1 else float("nan")


def acf(x: np.ndarray, max_lag: int | None = None) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    n = len(x)
    if max_lag is None:
        max_lag = n - 1
    denom = float(np.dot(x, x))
    if denom == 0:
        return np.r_[1.0, np.zeros(max_lag)]
    return np.array([float(np.dot(x[: n - k], x[k:]) / denom) for k in range(max_lag + 1)])


def autocorr_diagnostics(x: np.ndarray) -> dict:
    """Approximate autocorrelation diagnostics for one short time series.

    tau_int uses Geyer's initial positive sequence on the biased ACF. With
    n~75 and strong autocorrelation this estimate is itself uncertain; it is
    reported as an approximate diagnostic, not an exact convergence proof.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    r = acf(x, max_lag=n // 2)
    pairs = []
    for m in range((len(r) - 1) // 2):
        pair = float(r[2 * m] + r[2 * m + 1])
        if pair <= 0:
            break
        pairs.append(pair)
    tau = max(1.0, -1.0 + 2.0 * sum(pairs))
    tau = min(tau, float(n))
    # Simpler first-nonpositive truncation, kept as a sensitivity check.
    neg = np.where(r[1:] <= 0)[0]
    k_stop = int(neg[0] + 1) if len(neg) else len(r)
    tau_fn = max(1.0, 1.0 + 2.0 * float(np.sum(r[1:k_stop])))
    tau_fn = min(tau_fn, float(n))
    return dict(
        acf_lag1=float(r[1]),
        acf_lag2=float(r[2]),
        tau_int_frames=float(tau),
        tau_int_ns=float(tau * DT_NS),
        ess_approx=float(n / tau),
        tau_first_nonpositive_frames=float(tau_fn),
        ess_first_nonpositive=float(n / tau_fn),
        first_nonpositive_lag=int(k_stop),
    )


def moving_block_indices(n: int, block_len: int, n_boot: int, rng: np.random.Generator) -> np.ndarray:
    n_blocks = int(math.ceil(n / block_len))
    starts = rng.integers(0, n - block_len + 1, size=(n_boot, n_blocks))
    offsets = np.arange(block_len)
    return (starts[:, :, None] + offsets[None, None, :]).reshape(n_boot, -1)[:, :n]


def bootstrap_within_run(d_total: np.ndarray, e_nonbonded: np.ndarray) -> dict:
    """Moving-block bootstrap SD for dG and dG_eff at two block lengths."""
    n = len(d_total)
    out = {}
    for block_len in (5, 10, 15):
        rng = np.random.default_rng(BOOT_SEED + block_len * 101 + n)
        idx = moving_block_indices(n, block_len, N_BOOT, rng)
        boot_dg = d_total[idx].mean(axis=1)
        boot_eff = np.empty(len(idx))
        for j, ind in enumerate(idx):
            boot_eff[j] = mean_effective(d_total[ind], e_nonbonded[ind])
        omega = N_BOOT // 2
        out[f"boot_sd_dG_L{block_len}"] = float(np.std(boot_dg, ddof=1))
        out[f"boot_sd_eff_L{block_len}"] = float(np.std(boot_eff, ddof=1))
        out[f"boot_ci95_lo_eff_L{block_len}"] = float(np.quantile(boot_eff, 0.025))
        out[f"boot_ci95_hi_eff_L{block_len}"] = float(np.quantile(boot_eff, 0.975))
        out[f"boot_sd_eff_MCse_L{block_len}"] = float(
            np.std(boot_eff[omega:], ddof=1) / math.sqrt(omega)
        )
    return out


def analyze_energy(df: pd.DataFrame, name: str) -> tuple[dict, list[dict], list[dict], list[dict]]:
    d_total = df["dG_total"].to_numpy(float)
    e_nb = df["dE_nonbonded"].to_numpy(float)
    t = df["time_ns"].to_numpy(float)
    n = len(df)
    meta = json.loads(SYSTEMS[name]["meta"].read_text(encoding="utf-8"))
    ie_final = ie_from_energy(e_nb)
    eff_final = float(d_total.mean() + ie_final)
    # Validate that the CSV reproduces the archived summary.
    assert n == meta["n_frames"], (name, n, meta["n_frames"])
    assert abs(float(d_total.mean()) - meta["dG_mean"]) < 1e-9, name
    assert abs(ie_final - meta["IE"]) < 1e-9, name
    assert abs(eff_final - meta["dG_effective"]) < 1e-9, name
    assert abs(float(e_nb.mean()) - meta["dE_nonbonded_mean"]) < 1e-9, name

    half = n // 2
    parts = np.array_split(np.arange(n), 5)
    block_rows = []
    block_eff = []
    block_dg = []
    block_ie = []
    for b, ind in enumerate(parts, 1):
        dg_b = float(d_total[ind].mean())
        ie_b = ie_from_energy(e_nb[ind])
        eff_b = dg_b + ie_b
        block_eff.append(eff_b)
        block_dg.append(dg_b)
        block_ie.append(ie_b)
        block_rows.append(
            dict(
                system=name,
                ligand=SYSTEMS[name]["ligand"],
                seed=SYSTEMS[name]["seed"],
                group=SYSTEMS[name]["group"],
                block=b,
                n_frames=len(ind),
                start_ns=float(t[ind[0]]),
                end_ns=float(t[ind[-1]]),
                dG_MMGBSA=dg_b,
                IE=ie_b,
                dG_eff=eff_b,
            )
        )

    half_dg_1, half_dg_2 = float(d_total[:half].mean()), float(d_total[half:].mean())
    half_ie_1, half_ie_2 = ie_from_energy(e_nb[:half]), ie_from_energy(e_nb[half:])
    half_eff_1, half_eff_2 = half_dg_1 + half_ie_1, half_dg_2 + half_ie_2
    acg = autocorr_diagnostics(d_total)
    ace = autocorr_diagnostics(e_nb)
    boot = bootstrap_within_run(d_total, e_nb)

    # Running estimates for every prefix of the analyzed window.
    run_rows = []
    for k in range(1, n + 1):
        dg_k = float(d_total[:k].mean())
        ie_k = ie_from_energy(e_nb[:k])
        run_rows.append(
            dict(
                system=name,
                ligand=SYSTEMS[name]["ligand"],
                seed=SYSTEMS[name]["seed"],
                group=SYSTEMS[name]["group"],
                n_prefix=k,
                time_ns=float(t[k - 1]),
                elapsed_since_5ns=float(t[k - 1] - 5.0 + 0.1),
                dG_MMGBSA_running=dg_k,
                IE_running=ie_k,
                dG_eff_running=dg_k + ie_k,
            )
        )
    run = pd.DataFrame(run_rows)
    second = run[run["n_prefix"] >= int(math.ceil(n / 2))]

    summary = dict(
        system=name,
        ligand=SYSTEMS[name]["ligand"],
        seed=SYSTEMS[name]["seed"],
        group=SYSTEMS[name]["group"],
        n_frames=n,
        t_start_ns=float(t[0]),
        t_end_ns=float(t[-1]),
        dG_MMGBSA=float(d_total.mean()),
        dG_per_frame_sd=float(d_total.std(ddof=1)),
        dE_nonbonded=float(e_nb.mean()),
        dE_nonbonded_per_frame_sd=float(e_nb.std(ddof=1)),
        IE=float(ie_final),
        dG_eff=float(eff_final),
        first_half_dG=half_dg_1,
        second_half_dG=half_dg_2,
        half_diff_dG=half_dg_2 - half_dg_1,
        first_half_IE=half_ie_1,
        second_half_IE=half_ie_2,
        half_diff_IE=half_ie_2 - half_ie_1,
        first_half_dG_eff=half_eff_1,
        second_half_dG_eff=half_eff_2,
        half_diff_dG_eff=half_eff_2 - half_eff_1,
        block_dG_sd=float(np.std(block_dg, ddof=1)),
        block_IE_sd=float(np.std(block_ie, ddof=1)),
        block_eff_sd=float(np.std(block_eff, ddof=1)),
        block_eff_range=float(max(block_eff) - min(block_eff)),
        block_dG_range=float(max(block_dg) - min(block_dg)),
        block_naive_sem_dG=float(np.std(block_dg, ddof=1) / math.sqrt(len(block_dg))),
        block_naive_sem_eff=float(np.std(block_eff, ddof=1) / math.sqrt(len(block_eff))),
        running_eff_min_second_half=float(second["dG_eff_running"].min()),
        running_eff_max_second_half=float(second["dG_eff_running"].max()),
        running_eff_range_second_half=float(
            second["dG_eff_running"].max() - second["dG_eff_running"].min()
        ),
        final_minus_second_half_start_eff=float(
            eff_final - second["dG_eff_running"].iloc[0]
        ),
        running_dG_range_second_half=float(
            second["dG_MMGBSA_running"].max() - second["dG_MMGBSA_running"].min()
        ),
        running_IE_range_second_half=float(
            second["IE_running"].max() - second["IE_running"].min()
        ),
    )
    for key, val in acg.items():
        summary[f"dG_{key}"] = val
    for key, val in ace.items():
        summary[f"eNonbonded_{key}"] = val
    summary.update(boot)
    return summary, block_rows, run_rows, []


def raw_residue_labels(raw_pdb: Path) -> list[str]:
    raw = []
    with open(raw_pdb, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("ATOM") and line[21] == "A":
                k = (int(line[22:26]), line[17:20].strip())
                if not raw or raw[-1] != k:
                    raw.append(k)
    return [f"{nm}{seq}" for seq, nm in raw]


def analyze_pose(name: str, work: Path) -> tuple[dict, list[dict]]:
    """Recompute ligand RMSD, key-contact occupancy and contact breadth."""
    sys.path.insert(0, str(PROJECT / "05-analysis"))
    from binding_mode import read_traj

    md_dir = SYSTEMS[name]["md_dir"]
    t0 = time.time()
    system, topo, traj, box, nframe = read_traj(str(md_dir), str(work), 5.0, 20.0, 1)
    atoms = list(topo.atoms())
    lig_all = [a.index for a in atoms if a.residue.name == "LIG"]
    lig_heavy = [i for i in lig_all if atoms[i].element.symbol != "H"]
    ca = [a.index for a in atoms if a.residue.name != "NAI" and a.name == "CA"]
    exclude = {"LIG", "NAI", "HOH", "WAT", "SOL", "NA", "CL", "K", "NA+", "CL-", "K+"}
    res_order = []
    seen = set()
    for a in atoms:
        r = a.residue
        if r.name not in exclude and r.index not in seen:
            seen.add(r.index)
            res_order.append(r)
    labels = raw_residue_labels(RAW_PDB)
    assert len(res_order) == len(labels), (len(res_order), len(labels))
    res_all = [[a.index for a in r.atoms()] for r in res_order]
    res_heavy = [[a.index for a in r.atoms() if a.element.symbol != "H"] for r in res_order]
    key_labels = ["TYR158", "PHE149", "MET98", "GLY96", "ILE16"]
    key_idx = [labels.index(k) for k in key_labels]

    # C-alpha superpose to frame 0, exactly as fig_md_rmsd.py.
    traj.superpose(traj, frame=0, atom_indices=ca)
    xyz = traj.xyz.astype(np.float64) * 10.0  # back to Angstrom
    times = np.arange(len(xyz), dtype=float) * 0.1
    sel = np.where(times >= 5.0 - 1e-9)[0]
    # RMSD relative to the first production frame (0 ns), then averaged over
    # the analyzed 5-20 ns window. This matches fig_md_rmsd.py and reproduces
    # the archived replicate values to two decimals.
    lx_ref = xyz[0, lig_all, :]
    lx_all = xyz[sel][:, lig_all, :]
    rmsd = np.sqrt(((lx_all - lx_ref[None, :, :]) ** 2).sum(2).mean(1))
    rows = []
    key_hit_counts_all = np.zeros(len(sel), dtype=int)
    key_hit_counts_heavy = np.zeros(len(sel), dtype=int)
    key_occupancy_all = np.zeros(len(key_labels))
    key_occupancy_heavy = np.zeros(len(key_labels))
    for fi, frame_idx in enumerate(sel):
        pos = xyz[frame_idx]
        lp = pos[lig_heavy]
        hit_all = np.zeros(len(res_order), dtype=bool)
        hit_heavy = np.zeros(len(res_order), dtype=bool)
        lp_all = pos[lig_all]
        for ri, idxs in enumerate(res_all):
            # Same all-atom convention implemented in binding_mode.py.
            d2 = ((lp_all[:, None, :] - pos[idxs][None, :, :]) ** 2).sum(2)
            hit_all[ri] = bool((d2 < 16.0).any())
        for ri, idxs in enumerate(res_heavy):
            # Heavy-atom-only sensitivity definition.
            d2 = ((lp[:, None, :] - pos[idxs][None, :, :]) ** 2).sum(2)
            hit_heavy[ri] = bool((d2 < 16.0).any())
        kc_all = int(hit_all[key_idx].sum())
        kc_heavy = int(hit_heavy[key_idx].sum())
        key_hit_counts_all[fi] = kc_all
        key_hit_counts_heavy[fi] = kc_heavy
        for ki, ri in enumerate(key_idx):
            key_occupancy_all[ki] += float(hit_all[ri])
            key_occupancy_heavy[ki] += float(hit_heavy[ri])
        rows.append(
            dict(
                system=name,
                ligand=SYSTEMS[name]["ligand"],
                seed=SYSTEMS[name]["seed"],
                group=SYSTEMS[name]["group"],
                time_ns=float(times[frame_idx]),
                rmsd_A=float(rmsd[fi]),
                n_contact_residues_allatom=int(hit_all.sum()),
                n_contact_residues_heavy=int(hit_heavy.sum()),
                key_contacts_count_allatom=kc_all,
                key_contacts_count_heavy=kc_heavy,
                **{f"contact_allatom_{k}": bool(hit_all[ri]) for k, ri in zip(key_labels, key_idx)},
            )
        )
    key_occupancy_all = key_occupancy_all / len(sel)
    key_occupancy_heavy = key_occupancy_heavy / len(sel)
    early = rmsd[:20]
    late = rmsd[-20:]
    summary = dict(
        system=name,
        ligand=SYSTEMS[name]["ligand"],
        seed=SYSTEMS[name]["seed"],
        group=SYSTEMS[name]["group"],
        n_frames=len(sel),
        rmsd_mean_A=float(rmsd.mean()),
        rmsd_sd_A=float(rmsd.std(ddof=1)),
        rmsd_first2ns_mean_A=float(early.mean()),
        rmsd_last2ns_mean_A=float(late.mean()),
        rmsd_last_first_difference_A=float(late.mean() - early.mean()),
        rmsd_max_A=float(rmsd.max()),
        mean_protein_contact_residues_allatom=float(np.mean([r["n_contact_residues_allatom"] for r in rows])),
        sd_protein_contact_residues_allatom=float(np.std([r["n_contact_residues_allatom"] for r in rows], ddof=1)),
        min_protein_contact_residues_allatom=int(min(r["n_contact_residues_allatom"] for r in rows)),
        max_protein_contact_residues_allatom=int(max(r["n_contact_residues_allatom"] for r in rows)),
        mean_key_contacts_allatom=float(key_hit_counts_all.mean()),
        sd_key_contacts_allatom=float(key_hit_counts_all.std(ddof=1)),
        persistent_key_contacts_ge80pct_allatom=int((key_occupancy_all >= 0.80).sum()),
        **{f"occ_allatom_{k}_pct": float(o * 100.0) for k, o in zip(key_labels, key_occupancy_all)},
        mean_key_contacts_heavy=float(key_hit_counts_heavy.mean()),
        persistent_key_contacts_ge80pct_heavy=int((key_occupancy_heavy >= 0.80).sum()),
        **{f"occ_heavy_{k}_pct": float(o * 100.0) for k, o in zip(key_labels, key_occupancy_heavy)},
        runtime_s=float(time.time() - t0),
    )
    return summary, rows


def welch_ci(a: np.ndarray, b: np.ndarray) -> dict:
    """Welch difference a-b with 95% CI (descriptive; n is very small)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    ma, mb = a.mean(), b.mean()
    va, vb = a.var(ddof=1), b.var(ddof=1)
    se = math.sqrt(va / len(a) + vb / len(b))
    df = (va / len(a) + vb / len(b)) ** 2 / (
        (va / len(a)) ** 2 / (len(a) - 1) + (vb / len(b)) ** 2 / (len(b) - 1)
    )
    tcrit = stats.t.ppf(0.975, df)
    return dict(diff=float(ma - mb), se=float(se), df=float(df), lo=float(ma - mb - tcrit * se), hi=float(ma - mb + tcrit * se))


def describe(values) -> dict:
    x = np.asarray(values, float)
    return dict(n=len(x), mean=float(x.mean()), sd=float(x.std(ddof=1)), median=float(np.median(x)), min=float(x.min()), max=float(x.max()), range=float(x.max() - x.min()))


def fmt(v, nd=2):
    return f"{v:.{nd}f}"


def main():
    output = HERE
    work = output / "_tmp_traj"
    work.mkdir(exist_ok=True)
    summaries, blocks, runs = [], [], []
    pose_summaries, pose_rows = [], []

    for name, info in SYSTEMS.items():
        df = pd.read_csv(info["terms"])
        s, b, r, _ = analyze_energy(df, name)
        summaries.append(s)
        blocks += b
        runs += r
        print(f"energy {name}: n={s['n_frames']} dG={s['dG_MMGBSA']:.2f} IE={s['IE']:.2f} eff={s['dG_eff']:.2f}", flush=True)
        # Replicates only for the expensive trajectory diagnostics. The primary
        # seed-42 pose is already available as a validated processed RMSD series.
        if info["group"].endswith("replicate"):
            ps, pr = analyze_pose(name, work)
            pose_summaries.append(ps)
            pose_rows += pr
            print(f"pose   {name}: rmsd={ps['rmsd_mean_A']:.2f} A contacts(allatom)={ps['mean_protein_contact_residues_allatom']:.1f} key>=80%(allatom)={ps['persistent_key_contacts_ge80pct_allatom']}/5 key(heavy)={ps['persistent_key_contacts_ge80pct_heavy']}/5 runtime={ps['runtime_s']:.1f}s", flush=True)
            # Remove the copied trajectory after successful processing.
            copied = work / "traj.dcd"
            if copied.exists():
                copied.unlink()
    if work.exists():
        try:
            work.rmdir()
        except OSError:
            pass

    sumdf = pd.DataFrame(summaries)
    blockdf = pd.DataFrame(blocks)
    rundf = pd.DataFrame(runs)
    posedf = pd.DataFrame(pose_summaries)
    poseraw = pd.DataFrame(pose_rows)
    sumdf.to_csv(output / "energy_seed_summary.csv", index=False)
    blockdf.to_csv(output / "energy_block_means.csv", index=False)
    rundf.to_csv(output / "energy_running_estimates.csv", index=False)
    posedf.to_csv(output / "pose_seed_summary.csv", index=False)
    poseraw.to_csv(output / "pose_trajectory_timeseries.csv", index=False)

    # Merge three-nanosecond energy blocks with the matching pose window.
    joint_blocks = []
    for _, eb in blockdf.iterrows():
        if eb.system not in set(poseraw.system):
            continue
        s = poseraw[
            (poseraw.system == eb.system)
            & (poseraw.time_ns >= eb.start_ns - 1e-6)
            & (poseraw.time_ns <= eb.end_ns + 1e-6)
        ]
        joint_blocks.append(
            dict(
                system=eb.system,
                block=int(eb.block),
                start_ns=float(eb.start_ns),
                end_ns=float(eb.end_ns),
                dG_MMGBSA=float(eb.dG_MMGBSA),
                IE=float(eb.IE),
                dG_eff=float(eb.dG_eff),
                rmsd_A_mean=float(s.rmsd_A.mean()),
                mean_protein_contacts_allatom=float(s.n_contact_residues_allatom.mean()),
                mean_protein_contacts_heavy=float(s.n_contact_residues_heavy.mean()),
                mean_key_contacts_allatom=float(s.key_contacts_count_allatom.mean()),
                mean_key_contacts_heavy=float(s.key_contacts_count_heavy.mean()),
                **{f"occ_allatom_{k}_pct": float(s[f"contact_allatom_{k}"].mean() * 100.0) for k in ["TYR158", "PHE149", "MET98", "GLY96", "ILE16"]},
            )
        )
    pd.DataFrame(joint_blocks).to_csv(output / "energy_pose_block_merged.csv", index=False)

    # Extended seed-42 sparse MM/GBSA series (5-102 ns, 1 ns spacing).
    ext = pd.read_csv(EXTENDED_SEED42)
    ext_t = ext["time_ns"].to_numpy(float)
    ext_d = ext["dG_total"].to_numpy(float)
    ext_e = ext["dE_nonbonded"].to_numpy(float)
    ext_rows = []
    for k in range(1, len(ext) + 1):
        dg = float(ext_d[:k].mean())
        ie = ie_from_energy(ext_e[:k])
        ext_rows.append(dict(n_prefix=k, time_ns=float(ext_t[k - 1]), dG_running=dg, IE_running=ie, dG_eff_running=dg + ie))
    extrun = pd.DataFrame(ext_rows)
    extrun.to_csv(output / "seed42_extended_running_estimates.csv", index=False)
    ext_summary = dict(
        n_frames=len(ext),
        t_start_ns=float(ext_t[0]),
        t_end_ns=float(ext_t[-1]),
        spacing_ns_nominal=float(np.median(np.diff(ext_t))),
        dG_MMGBSA=float(ext_d.mean()),
        IE=float(ie_from_energy(ext_e)),
        dG_eff=float(ext_d.mean() + ie_from_energy(ext_e)),
        last_half_eff_min=float(extrun["dG_eff_running"].iloc[len(extrun) // 2 :].min()),
        last_half_eff_max=float(extrun["dG_eff_running"].iloc[len(extrun) // 2 :].max()),
    )
    short42 = sumdf.set_index("system").loc["entrectinib_s42"]
    ext_summary["short_s42_dG_MMGBSA"] = float(short42.dG_MMGBSA)
    ext_summary["short_s42_IE"] = float(short42.IE)
    ext_summary["short_s42_dG_eff"] = float(short42.dG_eff)
    ext_summary["extended_minus_short_dG_eff"] = ext_summary["dG_eff"] - ext_summary["short_s42_dG_eff"]

    # Seed-42 five sparse windows, regenerated from the source table using the
    # same 5-20/25-40/... windows as the exploratory token analysis.
    wins = []
    for lo in (5, 25, 45, 65, 85):
        selw = (ext_t >= lo) & (ext_t < lo + 15)
        dg = float(ext_d[selw].mean())
        ie = ie_from_energy(ext_e[selw])
        wins.append(dict(window=f"{lo}-{lo+15}", n=int(selw.sum()), dG_MMGBSA=dg, IE=ie, dG_eff=dg + ie))
    windf = pd.DataFrame(wins)
    windf.to_csv(output / "seed42_sparse_windows.csv", index=False)

    # Primary seed-42 pose/RMSD: already processed in the published figure data.
    rmsd = pd.read_csv(PRIMARY_RMSD)
    r = rmsd[rmsd["system"] == "entrectinib"].copy()
    pose42_rows = []
    for lo in range(0, 200, 20):
        sel = (r["time_ns"] >= lo) & (r["time_ns"] < lo + 20)
        if not sel.any():
            continue
        pose42_rows.append(dict(window=f"{lo}-{lo+20}", n=int(sel.sum()), mean_A=float(r.loc[sel, "rmsd_A"].mean()), sd_A=float(r.loc[sel, "rmsd_A"].std(ddof=1)), max_A=float(r.loc[sel, "rmsd_A"].max())))
    pose42df = pd.DataFrame(pose42_rows)
    pose42df.to_csv(output / "seed42_rmsd_by_20ns.csv", index=False)

    # Group summaries and variance comparison.
    energy_groups = {}
    for label, names in (("lead_replicates_43_47", LEAD_REPS), ("lead_all_42_47", LEAD_ALL), ("decoy_all_42_44", DECOY_ALL)):
        g = sumdf[sumdf.system.isin(names)]
        energy_groups[label] = {k: describe(g[k].to_numpy()) for k in ("dG_MMGBSA", "IE", "dG_eff")}
    lead_l = sumdf[sumdf.system.isin(LEAD_REPS)]
    lead_a = sumdf[sumdf.system.isin(LEAD_ALL)]
    decoy_a = sumdf[sumdf.system.isin(DECOY_ALL)]
    energy_groups["welch_lead_reps_minus_decoy"] = {
        k: welch_ci(lead_l[k].to_numpy(), decoy_a[k].to_numpy()) for k in ("dG_MMGBSA", "IE", "dG_eff")
    }
    energy_groups["welch_lead_all_minus_decoy"] = {
        k: welch_ci(lead_a[k].to_numpy(), decoy_a[k].to_numpy()) for k in ("dG_MMGBSA", "IE", "dG_eff")
    }
    variance = {}
    for k in ("dG_MMGBSA", "dG_eff"):
        between_sd = float(lead_l[k].std(ddof=1))
        within_boot = lead_l[f"boot_sd_{'dG' if k == 'dG_MMGBSA' else 'eff'}_L5"]
        within_boot10 = lead_l[f"boot_sd_{'dG' if k == 'dG_MMGBSA' else 'eff'}_L10"]
        within_fe = float(lead_l[f"boot_sd_{'dG' if k == 'dG_MMGBSA' else 'eff'}_L5"].median())
        variance[k] = dict(
            between_seed_sd=between_sd,
            within_run_bootstrap_se_L5_median=within_fe,
            within_run_bootstrap_se_L5_range=[float(within_boot.min()), float(within_boot.max())],
            within_run_bootstrap_se_L10_median=float(within_boot10.median()),
            ratio_betweenSD_to_median_withinSE_L5=float(between_sd / within_fe),
            note="Descriptive ratio only. A random-effects variance component was not reliably positive with five seeds and noisy block-bootstrap variances, so no ICC is reported.",
        )

    summary_all = dict(
        constants=dict(KB_kcal_mol=KB, bootstrap_replicates=N_BOOT, bootstrap_seed=BOOT_SEED, frame_spacing_ns=DT_NS),
        groups=energy_groups,
        variance_reproduction_lead_replicates=variance,
        extended_seed42=ext_summary,
        sparse_windows_seed42=wins,
        seed42_primary_rmsd_by_window=pose42_rows,
        pose_replicates=posedf.to_dict(orient="records"),
    )
    (output / "diagnostics_summary.json").write_text(json.dumps(summary_all, indent=2), encoding="utf-8")

    # Merge energy and pose for exploratory cross-seed association (n=7).
    pose_cols = ["system", "rmsd_mean_A", "mean_protein_contact_residues_allatom", "persistent_key_contacts_ge80pct_allatom", "mean_key_contacts_allatom", "persistent_key_contacts_ge80pct_heavy"]
    merged = sumdf.merge(posedf[pose_cols], on="system", how="left")
    merged.to_csv(output / "energy_pose_merged.csv", index=False)
    print("\nGROUP SUMMARY")
    for lab, vals in energy_groups.items():
        print(lab)
        for k, v in vals.items():
            print(" ", k, {kk: (round(vv, 3) if isinstance(vv, float) else vv) for kk, vv in v.items()})
    print("\nVARIANCE", json.dumps(variance, indent=2))
    print("\nEXTENDED SEED42", json.dumps(ext_summary, indent=2))
    print("\nPOSE REPLICATES")
    print(posedf[["system", "rmsd_mean_A", "rmsd_last2ns_mean_A", "mean_protein_contact_residues_allatom", "persistent_key_contacts_ge80pct_allatom", "mean_key_contacts_allatom", "persistent_key_contacts_ge80pct_heavy"]].round(2).to_string(index=False))
    print("\nWROTE", output)


if __name__ == "__main__":
    main()
