# Docking enrichment without reproducible candidates

This repository accompanies the rewritten preprint:

> **Docking enrichment without reproducible candidates. An audit of calibrated virtual screening and MM/GBSA for *Mycobacterium tuberculosis* InhA**
> Zichun Qiu, Shanghai Starriver Bilingual School

The compiled draft is in [`manuscript/main.pdf`](manuscript/main.pdf). It has not yet been posted to a preprint server. The earlier Figshare version is superseded by this rewrite.

## What the study asks

Docking can enrich known binders on average. That does not mean a specific approved drug keeps its rank when the calibration changes or that a single MD trajectory gives a reproducible energy. This repository separates those claims for one calibrated AutoDock Vina screen against InhA.

## Main findings

- **The average docking signal is modest and repeatable.** AUC was 0.684 on 4DRE, 0.713 on 4DTI and 0.724 on 4U0J. Across 1,000 random 80/20 decoy splits, the median AUC on held-out decoys was 0.688 with a 95% interval of 0.631–0.748.
- **The individual candidate bands are not reproducible.** No approved molecule met the rule for a stable top-band member. The two original top entries each appeared in only 48.6% of splits. Moving the cutoff changed the list from 0 to 568 molecules. Calibrated cutoffs did not beat raw scores at matched list size.
- **Entrectinib is a boundary case for the post-docking audit, not a lead.** The original single-trajectory MM/GBSA+IE gap of 25.8 kcal/mol did not reproduce. Five new entrectinib trajectories gave mean −36.66 kcal/mol, SD 6.91 and range −44.36 to −27.73. Three decoy trajectories gave mean −26.92 and SD 8.13. The Welch 95% interval for the difference was −25.76 to +6.27.
- **All runs are reported.** Some trajectories drifted within the analysis window. Some stable-looking trajectories still disagreed. The drifting runs were kept because removing them after inspection would bias the estimate.
- **No experimental inhibition data are included.** Nothing in this repository shows that entrectinib or another approved drug inhibits InhA.

## What changed from the November 2026 repository version

The earlier README described the first single-trajectory analysis and reported a large resolved gap between entrectinib and the decoy. That interpretation is superseded. The rewritten manuscript keeps the original docking enrichment results, adds the decoy-resampling audit, reports all independent MD trajectories and moves the original single-trajectory controls to a descriptive appendix.

The contact definition is also corrected. The archived binding-mode code counts all ligand and residue atoms, including hydrogens. The new primary counts follow that all-atom definition, and a strict heavy-atom-only count is reported as a sensitivity analysis. Two intermediate contact counts were wrong and are now corrected. Entrectinib seed 44 has 4/5 persistent contacts, not 5/5. Decoy seed 43 has 2/5, not 3/5.

## Repository map

| Path | Contents |
|---|---|
| `manuscript/` | Rewritten preprint PDF, LaTeX source, bibliography, vector figures and audit appendix |
| `data/` | Original docking, calibration and MD summary tables |
| `data/calibration_robustness/` | Derived tables for the 1,000-split threshold audit |
| `data/md_diagnostics/` | Per-seed energy summaries, block means, running estimates, autocorrelation diagnostics and pose summaries |
| `code/` | Original docking and MD analysis scripts |
| `code/reproducibility/` | Calibration-resampling, convergence and pose diagnostic scripts, plus portable figure builders |
| `docs/` | Validation notes, data sources and the full MD convergence report |
| `structures/` | Public PDB structures used for docking |
| `environment/` | Software notes and requirements |
| `MANIFEST.csv` | SHA-256 checksums for the release files |

## Run the packaged analyses

Two MD audit figures and the audit appendix table can be rebuilt from the packaged derived tables without trajectories:

```bash
python code/reproducibility/make_figures.py
python code/reproducibility/make_threshold_audit_figure.py
python code/reproducibility/make_candidate_table.py
```

These commands write to `code/reproducibility/generated_*`. Generated files are not tracked.

`run_diagnostics.py` and `run_calibration_robustness.py` are the archival analysis scripts from the author's workstation. They use absolute Windows paths and require the original per-frame tables or raw trajectories. The derived outputs needed to inspect the results are already included under `data/`. Raw MD trajectories and checkpoints are not stored here because they are several gigabytes. They are available from the corresponding author on reasonable request.

## Data and code availability

The rewritten manuscript is in this repository. The earlier Figshare preprint is at https://doi.org/10.6084/m9.figshare.35048476 and was released under CC BY 4.0. Raw trajectories remain available from the corresponding author on reasonable request.

## License

Code is released under the MIT License (`LICENSE`). Author-created data, figures and documentation are released under CC BY 4.0 (`LICENSE-DATA`). Third-party PDB and ChEMBL material remains subject to its own terms.

## Citation

```bibtex
@misc{Qiu2026InhAaudit,
  author = {Qiu, Zichun},
  title  = {Docking enrichment without reproducible candidates. An audit of calibrated virtual screening and MM/GBSA for Mycobacterium tuberculosis InhA},
  year   = {2026},
  note   = {Preprint draft and reproducibility package; https://github.com/qqiumax/ZichunQiu_InhA_project}
}
```
