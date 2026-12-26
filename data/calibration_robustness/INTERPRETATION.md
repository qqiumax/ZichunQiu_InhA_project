# Package 1 — interpretation

## What was computed

- 1,000 random 80/20 splits of the 337 property-matched decoys.
- Thresholds from the calibration decoys: p1 and p5 for 4DRE and 4DTI.
- Test decoys: the held-out 20%.
- Actives: all 337 ChEMBL actives (thresholds do not use actives).
- Approved drugs: 2,142 with both receptor scores.

## Main results

### 1. Ranking is modest but stable

AUC (best-of-two score, test decoys): **0.688 [0.631, 0.748]**.
This is consistent with the original 0.684–0.724; the ranking signal is modest but not zero.

### 2. Top-band thresholds are not stable

- 4DRE p1: **−9.446 [−9.446, −9.377]**
- 4DTI p1: **−9.570 [−9.177, −9.570]**
- 4DRE p5: **−8.924 [−9.022, −8.828]**
- 4DTI p5: **−8.767 [−8.829, −8.694]**

The 4DTI p1 interval spans ~0.39 kcal/mol. That is enough to change band membership.

### 3. No approved drug is a stable top-band member

- stable_top (top-band frequency ≥ 0.8): **0**
- boundary_top (0.2–0.8): **2**
- stable_middle: **25**
- boundary_middle: **6**
- abstain: **2,109**

The two boundary-top molecules appear in the top band in only ~49% of splits.
A "top-band" claim for either is not stable.

### 4. Threshold choice changes the shortlist

| percentile | selected |
|---|---:|
| p0.5 | 0 |
| p1 | 2 |
| p2 | 6 |
| p5 | 28 |
| p10 | 89 |
| p50 | 568 |

Jaccard:
- p1 vs p5: **0.071**
- p5 vs p10: **0.315**
- p1 vs p10: **0.022**

The shortlist is highly threshold-dependent.

### 5. Calibration does not improve active purity over raw score

At the same selected-set size:
- calibrated top: 0.889 active fraction
- raw best-score top-N: **1.000**
- calibrated middle: 0.944
- raw middle: **0.971**

So the decoy-derived cutoffs do **not** improve ranking/purity; they only change the cutoff. The raw score is at least as good on this test.

## Honest conclusion

> Decoy-resampling calibration does not produce a stable top-band shortlist and does not improve active enrichment over the raw Vina score. The defensible claim is therefore **not** "our calibration is robust"; it is:

> **Threshold choice and decoy composition dominate apparent InhA triage; a single top-band list is not stable, and an abstention/stability rule is required.**

This is a negative/methodological result, not a binder-discovery claim.

## Caveats

- 20% held-out decoys are too few for a meaningful EF5; EF5 is omitted.
- Only one docking seed was used.
- No scaffold-held-out active evaluation in package 1.
- The 337 decoys are property-matched putative negatives, not experimentally confirmed non-binders.
- MD/MMGBSA is not part of this package.

## Next (package 2)

- Second decoy set (different generator).
- Docking seeds 42–44.
- Scaffold-held-out actives.
- Stability/abstention rule applied to the approved library.
- Optional: MD case study of stable vs abstained compounds.
