# Derived data map

Files at the top level are CSV. They support the original docking, calibration and single-trajectory summaries. The two audit subdirectories add the reproducibility data introduced with preprint version 2. Raw trajectories are not included.

## Reproducibility audit data

`calibration_robustness/` contains the derived results of 1,000 random 80/20 decoy splits. `split_metrics.csv` stores one row per split. `approved_stability.csv` stores top-band and middle-band inclusion frequencies for 2,142 approved molecules. `threshold_sensitivity.csv`, `threshold_jaccard.csv` and `baseline_comparison.csv` support the cutoff and raw-score comparisons. `summary.json` gives the main medians and intervals. `SUMMARY.md` and `INTERPRETATION.md` describe the design and the negative result. The small `figures/` folder contains the original audit plots.

`md_diagnostics/` contains the derived independent-seed MD audit. `energy_seed_summary.csv` gives one row per trajectory with final MM/GBSA, IE and effective estimates, drift diagnostics, autocorrelation times, effective sample sizes and within-run bootstrap errors. `energy_block_means.csv` holds the five consecutive block means. `energy_running_estimates.csv` holds every prefix estimate. `pose_seed_summary.csv` and `pose_trajectory_timeseries.csv` hold RMSD and contact diagnostics. `energy_pose_block_merged.csv` and `energy_pose_merged.csv` combine pose and energy at block and seed level. `seed42_*` files contain the extended sparse-window check. `diagnostics_summary.json` collects the group summaries. The full scientific report is in `../docs/md_convergence_diagnostics_report.md`.

`md_diagnostics/per_frame_terms/` holds the archived per-frame MM/GBSA and nonbonded-energy term tables used as the inputs to the energy audit. There are nine dense tables over 5–20 ns and one sparse table for seed 42 extending to 102 ns. `SOURCE_MANIFEST.csv` maps each packaged filename to its original workstation path and SHA-256 hash. These small tables make the energy summaries and figures auditable without distributing the large trajectories.

The original top-level `mmgbsa_summary*.csv` files describe the first one-trajectory-per-system case series. They are retained for history. The independent-seed audit supersedes their use for inference. In the all-atom contact files, hydrogens are included. Earlier intermediate captions that described those counts as heavy-atom-only were wrong.

## Docking and calibration

| File | Contents |
|---|---|
| `dock_4DRE_all_joined.csv` | 4DRE scores for actives and decoys |
| `dock_4DTI_all_joined.csv` | 4DTI scores for actives and decoys |
| `dock_4U0J_all_joined.csv` | 4U0J sensitivity scores |
| `enrichment_summary.csv`, `enrichment_curves.csv` | AUC/EF/BEDROC summaries and curves |
| `dock_thresholds.csv`, `u0j_thresholds.csv` | Decoy/active percentile thresholds |
| `approved_hits.csv` | 2,147 approved drugs with scores, MW, cLogP, tier/band |
| `top_hits.csv` | Top-ranked approved drugs |
| `confirm_per_drug.csv`, `confirm_raw.csv` | Seed/exhaustiveness confirmation |
| `ddscore_per_ligand.csv`, `mutation_dds.csv` | 4DTI–4DRE mutation arm |
| `control_ex16_raw.csv`, `control_noise_raw.csv` | Control docking checks |

## MD, contacts, and MM/GBSA

| File | Contents |
|---|---|
| `md_rmsd.csv` | Per-frame ligand RMSD for the main systems |
| `md_rmsd_extra.csv` | Lead2/prednisolone RMSD |
| `md_rmsd_lead1_197.csv` | Full lead1 RMSD |
| `mmgbsa_summary.csv`, `mmgbsa_summary_all.csv` | MM/GBSA and IE summary |
| `mmgbsa_bootstrap.csv` | Block-bootstrap intervals |
| `mmgbsa_566_supp.csv` | Supplementary 566 values |
| `positive_control_audit.csv` | GSK625/NITD-916/4PI/566 audit |
| `tier_validation_leave_scaffold.csv` | Scaffold-held-out recovery |
| `property_stratified_enrichment.csv` | MW/LogP-stratified AUC/EF5 |
| `approved_ligand_efficiency.csv` | Heavy-atom ligand efficiency |

Contact occupancy CSVs are in the original project under
`06-figures/contact-panels/window5-20_*.csv`; the 566 panel is included in the
journal supplementary folder.
