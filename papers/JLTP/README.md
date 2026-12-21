# Journal of Low Temperature Physics · editable first draft

Author review. Proceed to specialist review of the branch theorem and the observation model. George-Rafael Domenikos and Alexander V. Mantzaris appear provisionally in that order. Confirm participation, order, correspondence, institutional details, statements and rights before submission. No corresponding role, funding, approval or disclosure has been assigned.

## Build

Use a full TeX Live installation with pdfLaTeX and BibTeX. Run in this directory, in either order. On Overleaf select the corresponding root document and pdfLaTeX. Each source includes its own text, tables and equations.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error supplement.tex
~~~

Uses the official Springer Nature December 2024 distribution, numerical math and physical sciences style. The unmodified sn-jnl.cls and sn-mathphys-num.bst carry their own notices. Use with the complete LaTeX base installation under the supplied LPPL. The public repository includes the unmodified [LaTeX base distribution](../../third_party/latex/README.md) required by the class notice. Keep the distribution with the class when sharing a copy. [Template source](https://cms-resources.apps.public.k8s.springernature.io/springer-cms/rest/v1/content/18782940/data/v12). The PDFs are previews. The editable bundle intentionally excludes internal review files and raw research inputs. No downloads or shell escape are needed for compilation.

## Revised calculations

Use Fig. 3 with Table S2 for the complete topology check. The additional sign-polynomial references narrow the novelty claim. Review the sharp normalized constant and its limiting construction in Appendix A. The theorem acts on recovered moments. Finite temperature errors lack such a stability estimate.

This repository contains the report, evidence and regeneration instructions in studies/phase10/normal_density/. The editable project stands alone for LaTeX compilation.

See the [final sensitivity and sharpness checks](../../studies/phase11/REPORT.md) and [display index](../../studies/phase11/RESULTS.md). The repository includes reviewer files separately from the article and supplement.
