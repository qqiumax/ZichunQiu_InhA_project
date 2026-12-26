# MM/GBSA + interaction-entropy convergence and reproducibility diagnostics

**Date:** 2026-12-26
**Scope:** independent-replicate MD trajectories and archived MM/GBSA tables for entrectinib/4DRE and the property-matched decoy/4DRE. Source data were read only.
**Output directory:** `D:\workspace\research\protein-drug\05-analysis\md_convergence_diagnostics_2026-12-26\`

## Bottom line

The seed-to-seed spread is **not merely a cosmetic error bar**, and it is **not explained solely by "20 ns is too short."** Both effects are present:

1. **Some trajectories are visibly non-stationary within the 5–20 ns window.** Entrectinib seed 44 becomes less favorable by 10.44 kcal/mol from the first to second half; seed 46 becomes more favorable by 5.91 kcal/mol. Their effective block means span 16.79 and 19.69 kcal/mol.
2. **Other replicates look stable late in the window yet still disagree.** Seeds 45 and 47 have second-half running ranges of only 1.41 and 2.00 kcal/mol, but final ΔG_eff values of −44.36 and −32.10 kcal/mol. This is dispersion between runs, not an obvious late-window drift of either one.
3. **The MM/GBSA term and the IE correction both contribute.** Among the five independent entrectinib replicates, the MM/GBSA term has between-seed SD 8.05 kcal/mol and IE has SD 3.97 kcal/mol.
4. **The effective difference between entrectinib and decoy is unresolved across seeds.** Five entrectinib replicates minus three decoys gives −9.74 kcal/mol, Welch 95% CI −25.76 to +6.27.

Therefore the defensible conclusion is: **the single-trajectory estimate overstated precision; 20 ns is not sufficient for a stable per-seed endpoint in several runs, but longer runs alone are not guaranteed to collapse the between-seed distribution to one value.**

## What was analyzed

- **Entrectinib/4DRE:** published seed-42 dense table (0.2 ns spacing, n=76, 5–20 ns) plus independent 20 ns replicates seeds 43–47, analyzed over 5–20 ns (n=75 except seed 45, n=74).
- **Decoy/4DRE:** archived primary run seed 42 (n=75) plus replicate seeds 43 and 44 (n=75 each).
- **Extended seed 42:** separate archived sparse table with 1 ns spacing from 5 to 102 ns (n=98). This is the same long trajectory sampled on a different frame grid, not a new replicate.
- **Pose:** all seven replicate trajectories (five entrectinib, two decoy) were re-read from the original DCD files. Ligand RMSD was calculated after Cα alignment to production frame 0 and averaged over 5–20 ns. Contacts used a 4 Å cutoff.

The published dense seed-42 table and every replicate table reproduced the corresponding archived `mmgbsa_ie.json` values to <1e-9 kcal/mol using the same IE definition as `mmgbsa_ie_generic.py`. No arithmetic mismatch was found in the final energy summaries.

## 1. Final estimates and within-run drift

All energy values are kcal/mol. “Half difference” is second half minus first half of the analyzed window; positive means the estimate becomes less favorable. “Block range” is the range of five consecutive ~3 ns block means. “Late running range” is the range of the running estimate over the second half of the prefixes.

| System | n | ΔG MM/GBSA | IE | ΔG_eff | Half difference ΔG_eff | Block range ΔG_eff | Late running range ΔG_eff |
|---|---:|---:|---:|---:|---:|---:|---:|
| Entrectinib s42 (published dense) | 76 | −50.40 | 6.92 | −43.48 | −2.17 | 4.40 | 1.42 |
| Entrectinib s43 | 75 | −56.36 | 14.13 | −42.23 | +0.04 | 9.52 | 3.01 |
| Entrectinib s44 | 75 | −36.27 | 8.54 | −27.73 | **+10.44** | **16.79** | **7.60** |
| Entrectinib s45 | 74 | −52.33 | 7.96 | −44.36 | +0.88 | 10.86 | 1.41 |
| Entrectinib s46 | 75 | −53.99 | 17.10 | −36.89 | **−5.91** | **19.69** | **5.99** |
| Entrectinib s47 | 75 | −46.36 | 14.26 | −32.10 | −1.89 | 6.60 | 2.00 |
| Decoy s42 (primary) | 75 | −26.37 | 8.65 | −17.73 | −0.20 | 16.78 | 0.94 |
| Decoy s43 | 75 | −37.22 | 7.37 | −29.85 | −3.63 | 4.00 | 0.91 |
| Decoy s44 | 75 | −44.51 | 11.32 | −33.18 | −11.31 | 9.36 | 2.86 |

### Interpretation

- **Seed 44 (entrectinib)** is the clearest case of an unconverged-looking endpoint. Its MM/GBSA term changes from about −42 in the first three blocks to −27.6 in block 4 and −29.5 in block 5. The half-window effective estimate changes by +10.44 kcal/mol. Its running estimate over the second half still moves by 7.60 kcal/mol.
- **Seed 46 (entrectinib)** moves in the opposite direction: the half-window estimate becomes more favorable by 5.91 kcal/mol, and block-effective values range from −32.8 to −52.5. Its late running estimate still moves by 5.99 kcal/mol.
- **Seed 43** has a near-zero half difference because MM/GBSA improvements and IE changes partly cancel, but its blocks still range over 9.52 kcal/mol and its late running estimate moves by 3.01.
- **Seeds 45 and 47** have reasonably stable late running estimates (ranges 1.41 and 2.00) yet end 12.26 kcal/mol apart. Seed 47 also maintains the same five key contacts and almost constant RMSD across blocks; its block effective variation (−41.3 to −34.7) is largely IE fluctuation.
- **Decoy seed 44** also drifts strongly (−11.31 half difference). Decoy seed 42 is stable late by the running criterion despite a 16.78 block range, illustrating that different drift diagnostics do not flag the same runs.

## 2. Autocorrelation, effective sample size and within-run uncertainty

The nominal per-frame SD of the MM/GBSA term is 4.5–9.6 kcal/mol in the entrectinib replicates. Frames are not independent. Approximate integrated autocorrelation times and effective sample sizes were computed from biased ACFs using Geyer's initial positive sequence. With n≈75 these estimates are themselves uncertain and should be treated as order-of-magnitude diagnostics.

| System | dG lag-1 ACF | dG τ_int (ns) | dG ESS (of 75) | Nonbonded-energy lag-1 ACF | Nonbonded τ_int (ns) | Nonbonded ESS | Bootstrap SE dG, 1 ns blocks | Bootstrap SE ΔG_eff, 1 ns blocks |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Entrectinib s42 | −0.00 | 0.20 | 76.0 | 0.09 | 1.23 | 12.4 | 0.50 | 1.24 |
| Entrectinib s43 | 0.29 | 1.16 | 12.9 | 0.71 | 3.26 | 4.6 | 1.03 | 1.53 |
| Entrectinib s44 | 0.59 | 2.68 | 5.6 | 0.33 | 1.48 | 10.2 | 2.02 | 1.85 |
| Entrectinib s45 | 0.43 | 1.36 | 10.9 | 0.37 | 0.95 | 15.6 | 0.83 | 0.70 |
| Entrectinib s46 | 0.51 | 1.13 | 13.3 | 0.68 | 2.15 | 7.0 | 1.77 | 2.86 |
| Entrectinib s47 | 0.20 | 0.45 | 33.5 | 0.07 | 1.13 | 13.2 | 0.79 | 3.23 |
| Decoy s42 | 0.51 | 1.41 | 10.6 | 0.09 | 0.33 | 45.7 | 1.33 | 1.60 |
| Decoy s43 | 0.04 | 0.30 | 49.9 | 0.19 | 0.32 | 46.6 | 0.56 | 1.15 |
| Decoy s44 | 0.50 | 2.50 | 6.0 | 0.22 | 0.38 | 40.0 | 1.04 | 2.75 |

Moving-block bootstrap SEs are reported for block lengths 1, 2 and 3 ns. For entrectinib replicates, the 1 ns-block SE of ΔG_eff ranges from 0.70 to 3.23 kcal/mol; the 3 ns-block SE ranges from 0.86 to 2.95. Longer blocks do not systematically shrink the uncertainty.

The nonbonded interaction energy has appreciable autocorrelation, and only about 5–16 effective samples over 15 ns in the entrectinib replicates. IE is a nonlinear fluctuation functional of this energy, so its estimate is especially sensitive to tail sampling. The MM/GBSA mean itself also shows moderate autocorrelation and large block variation. This is not simply independent Gaussian noise around a fixed mean.

## 3. Between-seed spread versus within-run uncertainty

| Estimand | Group | n | Mean | Between-seed SD | Range |
|---|---|---:|---:|---:|---:|
| ΔG MM/GBSA | Entrectinib seeds 43–47 | 5 | −49.06 | 8.05 | 20.09 |
| IE | Entrectinib seeds 43–47 | 5 | 12.40 | 3.97 | 9.13 |
| ΔG_eff | Entrectinib seeds 43–47 | 5 | −36.66 | 6.91 | 16.64 |
| ΔG_eff | Entrectinib seeds 42–47 | 6 | −37.80 | 6.78 | 16.64 |
| ΔG_eff | Decoy seeds 42–44 | 3 | −26.92 | 8.13 | 15.46 |

For the five entrectinib replicates:

- Between-seed SD of the MM/GBSA term is **8.05**, versus a median within-run 1 ns-block bootstrap SE of **1.03** (range 0.79–2.02). The descriptive ratio is 7.8.
- Between-seed SD of ΔG_eff is **6.91**, versus a median within-run 1 ns-block bootstrap SE of **1.85** (range 0.70–3.23). The descriptive ratio is 3.7. With 2 ns blocks the median within-run SE is 2.47.
- These ratios compare the SD of seed endpoints with standard errors of run means. They are not a formal variance-component estimate. With only five seeds and noisy per-seed bootstrap variances, a random-effects between-seed variance component was not reliably positive, so no ICC is reported.

Across-run comparisons (descriptive Welch intervals; small n):

| Contrast: entrectinib seeds 43–47 minus decoy seeds 42–44 | Difference | 95% CI |
|---|---:|---:|
| ΔG MM/GBSA | −13.03 | −30.96 to +4.90 |
| IE | +3.28 | −1.92 to +8.49 |
| ΔG_eff | −9.74 | −25.76 to +6.27 |

The point estimate favors entrectinib, but the intervals include zero for all three quantities. The data do not resolve a group difference once between-seed variability is propagated.

## 4. Extended seed-42 series

The long seed-42 trajectory was previously summarized with the dense 0.2 ns grid restricted to 5–20 ns. A separate archived sparse table samples the same trajectory every 1 ns out to 102 ns.

| Quantity | Dense 0.2 ns grid, 5–20 ns (n=76) | Sparse 1 ns grid, 5–102 ns (n=98) | Difference |
|---|---:|---:|---:|
| ΔG MM/GBSA | −50.40 | −52.63 | −2.23 |
| IE | 6.92 | 10.19 | +3.27 |
| ΔG_eff | −43.48 | −42.44 | +1.04 |

The extended sparse running estimate is fairly flat over its last half (range 0.76 kcal/mol), and its endpoint differs from the short dense estimate by only 1.04 kcal/mol. That is evidence that **this particular trajectory gives a broadly similar effective estimate at longer included times**. It is not clean proof of length convergence because frame spacing differs (1 ns versus 0.2 ns), the IE correction changes by 3.27 kcal/mol, and the MM/GBSA term changes in the opposite direction by 2.23.

Splitting the sparse same-run series into five 15-ns windows, each with only 15 frames, gives:

| Window (ns) | n | ΔG MM/GBSA | IE | ΔG_eff |
|---|---:|---:|---:|---:|
| 5–20 | 15 | −50.70 | 5.37 | −45.33 |
| 25–40 | 15 | −51.27 | 6.94 | −44.33 |
| 45–60 | 15 | −51.84 | 10.86 | −40.98 |
| 65–80 | 15 | −53.47 | 6.41 | −47.06 |
| 85–100 | 15 | −55.66 | 7.39 | −48.27 |

The same trajectory therefore yields effective estimates spanning about 7.3 kcal/mol depending on which time window and sparse frames are used. This is an estimator/sampling-window sensitivity warning, not nine independent replicates.

The already processed seed-42 ligand RMSD series covers 0–197 ns. Mean RMSD rises from 2.00 Å over 0–20 ns to about 2.8–3.5 Å across later 20-ns windows, without monotonic drift after roughly 40 ns. This is consistent with an initial relaxation and a more settled pose, but a stable RMSD is not a convergence proof for MM/GBSA+IE.

## 5. Pose and contact diagnostics from replicate trajectories

Ligand RMSD values reproduce the archived values to two decimals: s43 2.95, s44 2.21, s45 3.25, s46 3.12, s47 2.20 Å; decoys s43 2.55 and s44 3.32 Å.

| System | Mean ligand RMSD, 5–20 ns (Å) | Last-2-ns RMSD (Å) | Mean key contacts per frame, all-atom | Persistent key contacts ≥80%, all-atom | Persistent key contacts ≥80%, heavy-only |
|---|---:|---:|---:|---:|---:|
| Entrectinib s43 | 2.95 | 3.18 | 4.95 | 5/5 | 3/5 |
| Entrectinib s44 | 2.21 | 2.50 | 3.95 | 4/5 | 4/5 |
| Entrectinib s45 | 3.25 | 3.63 | 4.42 | 3/5 | 2/5 |
| Entrectinib s46 | 3.12 | 3.50 | 4.36 | 3/5 | 2/5 |
| Entrectinib s47 | 2.20 | 2.11 | 5.00 | 5/5 | 4/5 |
| Decoy s43 | 2.55 | 2.76 | 2.51 | 2/5 | 1/5 |
| Decoy s44 | 3.32 | 3.38 | 2.36 | 2/5 | 0/5 |

Key residues: Tyr158, Phe149, Met98, Gly96, Ile16.

### What the pose diagnostics suggest

- **No single simple contact criterion explains the energy spread.** Entrectinib seed 44 loses nearly all Phe149 contact even in early blocks and then its MM/GBSA term jumps from about −42 to −28 without a clear further loss of the five monitored contacts. Its RMSD changes only from 2.0 to 2.4–2.5 Å. The large energy change is therefore not captured by those simple descriptors.
- **Seed 46 shows gradual rearrangement and improving energy.** RMSD grows from 2.9 to 3.3 Å over the blocks, Gly96 occupancy fluctuates, and ILE16 occupancy falls from 100% to ~3–38% late; the MM/GBSA term becomes more favorable. The direction is consistent with relaxation, but these data do not establish causation.
- **Seed 47 keeps the same pose by these metrics while its effective estimate still changes.** All five key contacts remain at ~100% occupancy and RMSD stays 2.1–2.3 Å, yet block ΔG_eff varies from −41.3 to −34.7, largely because IE changes from 11.1 to 4.6–6.3. This is a clear example of IE/estimator noise persisting under a stable contacted pose.
- Across all seven replicates, larger last-2-ns RMSD is associated with a more negative ΔG_eff (Spearman ρ = −0.79, p = 0.036). This is **exploratory, post hoc, n=7 and mixes two ligands**; it may mean that rearranged poses find more favorable interactions, or reflect ligand-specific behavior. It is not evidence of convergence or a mechanism.
- Mean all-atom key-contact counts separate ligand class (entrectinib 3.95–5.00; decoys 2.36–2.51) but do not track energy within entrectinib replicates (n=5, ρ = −0.30, p = 0.624).

## 6. Two record-keeping inconsistencies found during validation

These do not change the energy diagnostics, but should be corrected before the numbers are reused in a manuscript.

1. **Two entries in the archived replicate manifest disagree with the archived per-residue files and with recomputation.**
   - `ARCHIVE_MANIFEST.md` lists entrectinib seed 44 as 5/5 key contacts. Its archived `per_residue.csv` gives Phe149 contact fraction 0.00 and counts 4/5. Recomputation over all 150 frames gives 4/5 (Phe149 all-atom occupancy 2.0%).
   - `ARCHIVE_MANIFEST.md` lists decoy seed 43 as 3/5. Its archived `per_residue.csv` gives ILE16=1.00, TYR158=1.00, PHE149=0.38, MET98=0.12, GLY96=0.00, i.e. 2/5. Recomputation gives 2/5.
   - The recomputed all-atom values agree with every archived `per_residue.csv` checked. The other five replicate counts also agree.
2. **The contact implementation is all-atom although the figure captions describe heavy-atom contacts.** `binding_mode.py` uses all ligand atoms and all residue atoms (including hydrogens) for the `<4 Å` test. Our all-atom recomputation reproduces the archived per-residue occupancy; a strictly heavy-atom-only test gives the lower counts in the last column above. One definition should be chosen, consistently applied and stated in captions.

Also note that raw replicate DCD headers claim one fewer frame than the file contains (199 declared vs 200 readable; seed 45: 198 vs 199). The existing `binding_mode.read_traj` patch was used unchanged, and the resulting RMSD values reproduce the archived means, validating that frames were read correctly.

## Decision supported by these diagnostics

- **Do not report a single-trajectory MM/GBSA+IE value or its frame-bootstrap CI as the uncertainty of the entrectinib/decoy comparison.** The frame bootstrap measures within-run precision only.
- **Do not try to rescue the current estimate by extending seed 42 alone.** Its longer sparse estimate is similar to the short estimate and still differs from other seeds; extending it cannot estimate between-seed dispersion.
- **Report all completed independent trajectories and their distribution.** The present evidence already rejects a precise per-seed endpoint and a resolved entrectinib-versus-decoy difference.
- **If doing a length-scaling pilot, prespecify it:** several fresh seeds at the current length and several at a longer matched length, same frame grid, same observable and same analysis windows; estimate how the between-seed SD changes with length. If the SD remains several kcal/mol, the limitation is slow modes or estimator/model sensitivity, not simply insufficient wall time.
- **Independent replicates of the decoy and same-receptor GSK625 control matter as much as more lead replicates.** Currently only one complete GSK625/4DRE trajectory exists; seed 43 stopped around 1.4 ns and seed 44 was not started.
- MM/GBSA+IE is a ranking heuristic, not a rigorous binding free energy. Longer sampling does not remove implicit-solvent, force-field, protonation or entropy-approximation error.

## Reproducibility and file manifest

Run from `D:\workspace\research`:

```powershell
python protein-drug\05-analysis\md_convergence_diagnostics_2026-12-26\run_diagnostics.py
python protein-drug\05-analysis\md_convergence_diagnostics_2026-12-26\make_figures.py
```

Environment: Python 3.12.10, numpy 2.5.4, scipy 1.18.1, pandas 3.1.0, matplotlib 3.11.2, mdtraj available in the system interpreter. Source trajectories and tables were not modified.

Key outputs:

| File | Contents |
|---|---|
| `run_diagnostics.py` | Reproducible energy and pose computations |
| `make_figures.py` | Figure generation |
| `energy_seed_summary.csv` | One row per seed: final estimates, drift, ACF/ESS, bootstrap SEs |
| `energy_block_means.csv` | Five consecutive block means per seed for MM/GBSA, IE and ΔG_eff |
| `energy_running_estimates.csv` | Running estimate at every prefix of every analyzed window |
| `energy_pose_merged.csv` | Final energy and pose diagnostics per replicate |
| `energy_pose_block_merged.csv` | Energy and pose descriptors matched by block |
| `pose_seed_summary.csv` | RMSD, all-atom and heavy-only contact diagnostics |
| `pose_trajectory_timeseries.csv` | Per-frame RMSD and contact descriptors |
| `seed42_extended_running_estimates.csv` | Running estimate along sparse seed-42 series to 102 ns |
| `seed42_sparse_windows.csv` | Five same-run sparse-window estimates |
| `seed42_rmsd_by_20ns.csv` | Existing processed primary RMSD grouped by 20 ns |
| `diagnostics_summary.json` | Machine-readable group statistics and explicitly noted caveats |
| `figures/fig1_running_estimates.png` | Running MM/GBSA, IE and effective estimates |
| `figures/fig2_block_means.png` | Block trajectories showing drift |
| `figures/fig3_within_vs_between.png` | Per-seed within-run CIs and variance comparison |
| `figures/fig4_seed42_extended.png` | Long seed-42 series, sparse windows and processed RMSD |
| `figures/fig5_pose_energy.png` | Exploratory pose/RMSD/contact relationships |
| `run_stdout.log` | Console output of the final diagnostics run, including DCD header warnings |

All figures also exist as PDF in `figures/`.
