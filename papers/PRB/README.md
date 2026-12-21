# PRB | Author outline with corrected saturation conversion

[Article](main.pdf) · [Supplement](supplement.pdf) · [Article source](main.tex) · [Supplement source](supplement.tex) · [Bibliography](references.bib)

This outline asks whether the relative order of two occupied-window crossings depends on energy resolution. Keep the finite example, the local theorem and the absolute calorimetric test logically separate.

**George-Rafael Domenikos, Alexander V. Mantzaris and Emmanouil D. Rogdakis** appear in that order in the 13-page article and ten-page supplement. The article contains six appendices and cites 19 works plus one numbered supplement entry. The supplement cites ten of those works.

Read Fig. 1 and Table III together for the signed change on fixed spectra. Proposition 1 and Theorem 2 have different hypotheses. Tables I–II concern absolute consistency. Appendix C gives both sides of the refined heat-only bound and Appendix D checks the nine-reading cover. The 18 variants share the selected pair. No detector-level reversal or nominally compatible pair is established.

The corrected calculation retains all 13 figure slots and replaces five graphics. The new Table IV gives the eight exact signed coefficients, bringing the active table count to 16. The old IV–VII are now V–VIII. The five reserve graphics remain private.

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
