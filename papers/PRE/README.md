# PRE | Phase 8 author outline

[Article](main.pdf) · [Supplement](supplement.pdf) · [Article source](main.tex) · [Supplement source](supplement.tex) · [Bibliography](references.bib)

This outline asks which trace-score orders follow from shared equilibrium constraints. Check the exact examples and the spin comparison before deciding how much of the conditional helium application to retain.

**George-Rafael Domenikos and Alexander V. Mantzaris** appear in that order in both documents. The regular article has 10 pages including four appendices. The seven-page supplement has four sections. The article cites 13 works and one numbered supplement entry. The supplement cites three of those works.

Start with the sharp comparison in Section IV, then Table II for the transition from pair-only to all-equilibrium constraints. Theorem 3 in Section VI states the independent-region test. Appendix D derives the support formula. The supplement explains the different denominators and why the 95% mixture is compatible with 17 simultaneous peaks.

Phase 8 keeps all nine active figures and ten active tables. Table II follows individual sign changes and Table S5 identifies the edge mixture. The ten-cell example now follows the four-cell construction. The three reserve graphics remain private.

## Build or edit

Use a current TeX Live installation with REVTeX 4.2, graphicx, microtype, hyperref, pdfLaTeX, BibTeX and latexmk. Run from this directory. Either order works.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error main.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error supplement.tex
~~~

On Overleaf select pdfLaTeX and switch the main document between the two TeX files. Edit article sections and appendices directly in main.tex, supporting sections in supplement.tex and bibliographic records in references.bib. Keep figures/ beside them. The three source files and active vector figures are sufficient. The preview PDFs can be omitted. REVTeX creates its own auxiliary files during a build. No script, data, network request or other paper is required.

Source comments carry evidence codes. In the private author package, review/evidence.csv maps those codes to pages, assumptions, inputs and limits. review/REVIEWER_NOTES.md explains challenges and reserve figures. Keep review/ and any unapproved inputs out of submission files. The separate editable package omits review/. Confirm attribution, disclosures, data terms and current APS submission requirements before any submission.

## Submission stage

The supplement has an independent bibliography. The article cites it through a single numbered publisher placeholder. Supply the required supplemental deposit README at submission, check live APS instructions, and resolve contact roles, contributions, support, disclosures, applicable tool-use statements and data permissions. The review addresses identify contacts for this pass. They do not designate the final corresponding author.
