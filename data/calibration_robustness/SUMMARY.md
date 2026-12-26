# Calibration robustness — package 1

## Design
- 1000 random decoy splits; 80% calibration / 20% test.
- 337 actives, 337 decoys, 2142 approved drugs with both receptor scores.
- Thresholds: 1st and 5th percentile of calibration decoys.
- Best-of-two receptor score for AUC; top/middle bands require both receptors.

## Split-level results (median [95% CI])
- AUC: 0.688 [0.631, 0.748]
- EF5: not estimated (20% held-out decoy test set is too small; top-5% can be all actives).
- Active top-band count: 5.000 [5.000, 8.000] / 337
- Decoy top-band count: 0.000 [0.000, 2.000] / 67 (test decoys)
- Active middle-band count: 34.000 [27.000, 39.000] / 337
- Decoy middle-band count: 2.000 [0.000, 5.000] / 67

## Thresholds (median [95% CI])
- 4DRE p1: -9.446 [-9.446, -9.377]; p5: -8.924 [-9.022, -8.828]
- 4DTI p1: -9.570 [-9.570, -9.177]; p5: -8.767 [-8.829, -8.694]

## Approved-drug stability
- stable_top (top-band frequency >= 0.8): 0
- boundary_top (0.2-0.8): 2
- stable_middle: 25
- boundary_middle: 6
- abstain: 2109

Top 10 by top-band frequency:
- M_HAYYBYPASCDWEQ-UHFFFAOYSA-N: top=0.49, middle=1.00, best=-9.67
- M_HUMXXHTVHHLNRO-KAJVQRHHSA-N: top=0.49, middle=1.00, best=-9.72
- M_CSKDFZIMJXRJGH-VWLPUNTISA-N: top=0.01, middle=1.00, best=-9.40
- M_GKHIVNAUVKXIIY-UHFFFAOYSA-N: top=0.01, middle=1.00, best=-9.43
- M_UFSKUSARDNFIRC-UHFFFAOYSA-N: top=0.01, middle=1.00, best=-9.36
- M_FPCCSQOGAWCVBH-UHFFFAOYSA-N: top=0.01, middle=1.00, best=-9.38
- M_METQSPRSQINEEU-HXCATZOESA-N: top=0.00, middle=1.00, best=-9.91
- M_NWGGKKGAFZIVBJ-UHFFFAOYSA-N: top=0.00, middle=1.00, best=-9.77
- M_UFIVBRCCIRTJTN-UHFFFAOYSA-N: top=0.00, middle=1.00, best=-9.46
- M_BFSMGDJOXZAERB-UHFFFAOYSA-N: top=0.00, middle=1.00, best=-9.22

## Threshold sensitivity
- p0.5: 0.0 selected; 4DRE -9.78, 4DTI -9.73
- p1.0: 2.0 selected; 4DRE -9.44, 4DTI -9.22
- p2.0: 6.0 selected; 4DRE -9.24, 4DTI -9.12
- p5.0: 28.0 selected; 4DRE -8.92, 4DTI -8.77
- p10.0: 89.0 selected; 4DRE -8.64, 4DTI -8.36
- p50.0: 568.0 selected; 4DRE -7.47, 4DTI -7.21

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
