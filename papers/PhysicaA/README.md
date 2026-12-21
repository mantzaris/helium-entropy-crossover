# Physica A · editable first draft

Private author review. Recommended for author development as a full article. George-Rafael Domenikos and Alexander V. Mantzaris appear provisionally in that order. Confirm participation, order, correspondence, institutional details, statements and rights before submission. No corresponding role, funding, approval or disclosure has been assigned.

## Build

Use a full TeX Live installation with pdfLaTeX and BibTeX. Run in this directory, in either order. On Overleaf select the corresponding root document and pdfLaTeX. Each source includes its own text, tables and equations.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error supplement.tex
~~~

Uses the Elsevier elsarticle class and elsarticle-num style supplied by TeX Live. The journal-specific guide was inaccessible. Recheck review model and submission limits. The PDFs are previews. The editable bundle intentionally excludes internal review files and raw research inputs. No downloads or shell escape are needed for compilation.

## Revised calculations

Retain the finite-grid order theorem and the analytic reversal. A tie at infinity is possible under the ramp test. The input-specific strict tail excludes one. Lead with the 9.23 versus 26.98 mK pressure comparison and distinguish target-shape information from knowledge of neighboring optima. The 410 related cases are retrospective. A standalone verifier and manifest require authorized access to the arrays.

The private checkout contains the report, evidence and regeneration instructions in studies/phase10/physica_a/. The editable project stands alone for LaTeX compilation.
