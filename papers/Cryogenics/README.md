# Cryogenics · editable first draft

Author review. Recommended for revision as a technical note pending validation. George-Rafael Domenikos and Alexander V. Mantzaris appear provisionally in that order. Confirm participation, order, correspondence, institutional details, statements and rights before submission. No corresponding role, funding, approval or disclosure has been assigned.

## Build

Use a full TeX Live installation with pdfLaTeX and BibTeX. Run in this directory, in either order. On Overleaf select the corresponding root document and pdfLaTeX. Each source includes its own text, tables and equations.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error supplement.tex
~~~

Uses the Elsevier elsarticle class and elsarticle-num style supplied by TeX Live. Recheck the review model, separate highlights and article category against the current guide. The PDFs are previews. The editable bundle intentionally excludes internal review files and raw research inputs. No downloads or shell escape are needed for compilation.

## Revised calculations

Use the recommended saturation curve and its 0.703589 K site for the primary 10 mJ pulse. Maximum absolute error falls from 3.364 to 0.599 mK in simulation, rising to 1.816 mK at 1% reading error. Re-estimating both curve and site gives the earlier 0.258 mK exact-reading result. The conditional slope check fails for all three interpolations. Keep this as a computational technical note until an independent pulse test is available.

This repository contains the report, evidence and regeneration instructions in studies/phase10/cryogenics/. The editable project stands alone for LaTeX compilation.

See the [final sensitivity and sharpness checks](../../studies/phase11/REPORT.md) and [display index](../../studies/phase11/RESULTS.md). The repository includes reviewer files separately from the article and supplement.
