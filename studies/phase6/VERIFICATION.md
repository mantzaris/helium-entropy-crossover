# Verification and reproducibility

## Portable entry points

From the extracted Phase-6 directory or checkout root use Python with assertions enabled. The [intake record](DESIGN.md) lists the exact versions. The full offline command is

~~~sh
python -B studies/phase6/verify.py both --rebuild
~~~

This checks both study inventories, the independent freezes, links, coordinates, decisions and PDF destinations. It runs the two study test suites in separate processes. The joint checks reproduce the three joint navigation files, perform independent joins and repeat the earlier figure builds from the selected derived tables. The exported root manifest is checked in the portable tree. Omit --rebuild to skip rendering. Individual commands replace both with PRB or PRE. For a hash-only check in the portable directory use `sha256sum --quiet -c SHA256SUMS`.

Python 3.12 with NumPy, SciPy, pandas, Matplotlib, mpmath and pytest is required for the general offline checks. Poppler supplies pdfinfo and pdftotext. A full render adds pdfLaTeX, BibTeX, Libertine, newtx, Source Sans Pro, microtype and hyperref. Font, library and backend versions matter for byte comparisons. The [annotation audit](pdf_audit.py) is an additional command, `python -B studies/phase6/pdf_audit.py`, with pypdf 6.21.4. It checks the bibliography keys, internal links and URI targets against editable sources. A link inventory cannot establish current availability of a remote publication.

## Full authorized checkout

Use [PRB reproduction](../physics/phase6/REPRODUCE.md) and [PRE reproduction](../mathematics/phase6/REPRODUCE.md) with their respective authorized ZIPs. Those commands require the complete local project and prior observational inputs. No new external download is performed. The earlier CPU environment includes a separate Clarabel 0.11.1 dependency for full numerical controls. The portable spin reader needs only the Python standard library. Pressure figures use previously derived results. For the historical graphics the [minimal adapter](plotting/phase4_core.py) exposes just the Phase 4 plotting constants and round-trip CSV loader, without upstream data access.

The earlier regression and integrity commands, run before and after the work, are available as `bash studies/phase6/prior_checks.sh` from the full checkout root. The initial combined process mixed two different modules called independent. Isolating the Phase 5 tests restored all prior passes. One pre-existing SciPy warning concerns options forwarded to HiGHS. The root navigation change passes the historical seals.

## What was repeated

| Record | Scope and outcome |
|---|---|
| Historical controls | Phase 3 support/render/numeric counts 44/58/50. Phase 4 counts 54/38/58. Phase 5 checked 162 sealed files, 86 replay digests and 1,240 signs. Verified 14 source digests, 516 exact order checks and 66 plus 13 tests. |
| New PRB | 27 independent numerical files, six external comparison files, one contextual series, three ledgers, 12 tests. The two supplied scripts reproduced five archived CSVs identically. [Full record](../physics/phase6/VERIFICATION.md) |
| New PRE | 24 independent numerical files, four external comparison files, three ledgers, 14 tests. Five audit files plus four confirmation-tree repeats matched byte for byte. [Full record](../mathematics/phase6/VERIFICATION.md) |
| Shared comparison | Linked all 61 eligible pressure paths. Rational normal-equation elimination on the published decimal targets reproduced 122 held-out residuals to within 2.5 × 10⁻¹³ mK. Recounted 4,860 historical regimes and 202 local order tests. Independently joined all 66 heat witness rows, 143 failed triples and all signed root differences. |
| Graphics | Rebuilt eight new composites with 2,022 plotted rows and 32 components, and 22 earlier illustrations with 10,881 plotted rows and 88 components from 66 previously distributed derived tables. Every PDF, PNG, coordinate CSV and metadata file matched. |
| Reports | Four editable records and four final PDFs, 121 pages inspected. The PRB overview gained its own bibliography at final review. Its earlier 22-page build was superseded by 23 pages. The 50-page PRB appendix and 12- and 36-page PRE records kept their layouts. Final rebuilds compare bytewise. All 38 internal and 72 URL annotations resolve to defined destinations or listed source URLs. |
| Evidence navigation | 42 integrated claims, 30 figures, 56 tables and one primary journal assignment each. The two history files map 105 prior IDs. The foundation map adds 29 Phase 2 entries. |

Read the [PRB discrepancies](../physics/phase6/DISCREPANCIES.md) and [PRE discrepancies](../mathematics/phase6/DISCREPANCIES.md). The original calibration data, complete corrected deposit, an empirical joint uncertainty model, measured response covariance, and original coarse forward states and solver were unavailable for external validation. Earlier full parameter searches and adaptive training campaigns were not rerun. These are retrospective checks on shared inputs, with separate read-only model reviews of the main proofs.

## Milestones and export

The intake record is e08f2c0. The independent PRB freeze is f2cbecb and PRB integration is 2508ae1. The independent PRE freeze is 770f334 and PRE integration is b01fe3b. Commit a65c1e4 adds direct source links to the PRB report and distinguishes two historical numerical estimates. The final snapshot commit is recorded in the exported OPEN_ME file. No Git history is packaged.

For a fresh export, run `python -B studies/phase6/export.py "$DEST"` on verified local main with DEST an existing fresh directory outside the checkout. Only allowlisted tracked files enter the ZIP. The exporter verifies CRC and contents, records the source commit, includes an internal SHA256SUMS and writes an adjacent checksum. Verify the external receipt, extract into a clean directory and run the portable commands. No private audits, raw spectra, source articles, caches, histories or environments are included.
