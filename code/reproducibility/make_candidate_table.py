#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Generate the audit appendix table from the frozen fixed-threshold top-29 CSV."""
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SRC = REPO / "data" / "top29_candidates.csv"
OUT = HERE / "generated_top29_audit_table.tex"

rows = list(csv.DictReader(SRC.open(encoding="utf-8")))
assert len(rows) == 29
lines = [
    r"\begin{table}[H]",
    r"\centering",
    r"\scriptsize",
    r"\setlength{\tabcolsep}{3pt}",
    r"\caption{Fixed-threshold top/middle-band molecules from the original screen, ranked by the better of the two receptor scores within each band. Scores are Vina values in kcal~mol$^{-1}$. These memberships use the original seed-42 scores and are descriptive only. Under the decoy-resampling audit, no molecule met the $\geq$80\% stability rule for the top band, and the two original top-band entries were boundary members. Middle-band entries were classified as stable middle or boundary middle. Inclusion here is not a claim of binding or inhibition.}",
    r"\label{tab:top29-audit}",
    r"\begin{tabular}{@{}r l l r r r l@{}}",
    r"\toprule",
    r"Rank & Drug & ChEMBL ID & 4DRE & 4DTI & MW (Da) & Original band \\",
    r"\midrule",
]
for r in rows:
    # Keep drug names in their archived form; escape underscores if ever present.
    name = r["pref_name"].replace("_", r"\_")
    band = r["band"].capitalize()
    lines.append(
        f"{int(r['rank'])} & {name} & {r['chembl_id']} & {float(r['score_wt']):.2f} & "
        f"{float(r['score_mu']):.2f} & {float(r['mw']):.1f} & {band} \\\\"
    )
lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
OUT.write_text("\n".join(lines), encoding="utf-8")
print("Wrote", OUT)
