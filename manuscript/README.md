# Manuscript source

Title. Docking enrichment without reproducible candidates. An audit of calibrated virtual screening and MM/GBSA for *Mycobacterium tuberculosis* InhA.

`main.pdf` is the compiled 25-page preprint draft. `main.tex` is the self-contained LaTeX source. The bibliography is `refs.bib`, and the compiled bibliography is `main.bbl`.

The manuscript was compiled with pdfLaTeX and BibTeX using TeX Live 2026. To rebuild it from this directory:

```bash
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

The `figures/` directory contains the vector figures used in the PDF. Figures 1–3 are the retrospective enrichment, score-distribution and ranking-audit figures from the docking analysis. Figures 4–8 and Figure A1 come from the reproducibility audit. The fixed-threshold 29-molecule list is retained in `top29_audit_table.tex` as an audit table. It is not presented as a validated candidate list.

The compiled PDF in this directory is the version with the AI-assistance statement removed.
