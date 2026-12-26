# Reproducibility audit code

This directory adds the calibration-resampling, independent-seed MD and pose-diagnostics scripts used for preprint version 2.

## Portable figure builders

These scripts read only files included in this repository and write to `code/reproducibility/generated_*`.

| Script | Packaged input | Output |
|---|---|---|
| `make_figures.py` | `data/md_diagnostics/` | Running-estimate, block-mean, seed-estimate, seed-42 and pose diagnostic figures |
| `make_threshold_audit_figure.py` | `data/calibration_robustness/` | Four-panel threshold-audit figure |
| `make_candidate_table.py` | `data/top29_candidates.csv` | Corrected LaTeX caption and audit table for the fixed-threshold list |

Run them from the repository root:

```bash
python code/reproducibility/make_figures.py
python code/reproducibility/make_threshold_audit_figure.py
python code/reproducibility/make_candidate_table.py
```

The figure builders require numpy, pandas and matplotlib. scipy is required by `make_figures.py`.

## Archival analysis scripts

| Script | Purpose | Additional inputs |
|---|---|---|
| `run_calibration_robustness.py` | 1,000 random 80/20 decoy splits, threshold sensitivity and active-purity baseline | Original per-receptor docking tables with status flags |
| `run_diagnostics.py` | Recompute running MM/GBSA+IE estimates, blocks, autocorrelation, moving-block bootstrap, pose and contact summaries | Packaged per-frame term tables under `data/md_diagnostics/per_frame_terms/` and replicate trajectories for pose metrics |
| `binding_mode.py` | Contact occupancy and gas-phase per-residue decomposition | Raw MD trajectory and OpenMM system |
| `md_run_seed.py` | Independent OpenMM replicate driver with explicit stochastic seeds | Prepared MD directory |

These archival scripts keep the absolute Windows paths used during the study. `run_diagnostics.py` expects the source tables under the original project tree and writes beside itself. Its energy inputs are now also packaged under `data/md_diagnostics/per_frame_terms/`, with original paths recorded in `SOURCE_MANIFEST.csv`. The derived outputs from the completed run are already included under `data/md_diagnostics/`, and the full report is in `docs/md_convergence_diagnostics_report.md`. Raw trajectories are not stored in this repository.

The all-atom contact rule in `binding_mode.py` includes ligand and residue hydrogens. The manuscript reports counts under that rule and also reports a strict heavy-atom-only sensitivity count.
