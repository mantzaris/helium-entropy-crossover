# Verification record | Phase 10

**Outcome.** Two isolated CPU calculations matched all 228 reference entries. The full test selection passed 69 tests. All eight documents rendered, all 68 pages were inspected visually, and all 16 clean archive builds reproduced their corresponding preview text and rendered pages. The [assessment](DECISIONS.md) separates the calculations from claims that require human review or new evidence. All verification described here was machine-assisted.

## Starting state and scope

The checkout was on local main at 35d975efcc76b03c3326f599ed7ff5c489010770, 61 commits ahead of the local origin/main reference. The index and tracked worktree were clean. The only untracked entry was plan2/. There was no later author commit to integrate. No conflict or concurrent author change was observed. The private ancestor 996d963 is still present. No branch, worktree, stash, history operation, remote update or submission was made.

[Starting papers](papers.sha256) covers 92 entries. Each changed paper was compared with its starting or most recently installed bytes before replacement. Path-limited staging and a second comparison against the staged diff preceded each commit. The 20 protected PRE files match the starting manifest. PRE was never rebuilt, staged or included as a project. The [aggregate](plan2.digest) of the sorted per-file digests in plan2/ was unchanged. No prior phase or verification manifest was edited.

The assignment, scientific review and Python check were read in the requested order and are identified in [brief.sha256](brief.sha256). From the repository root, with the original directory passed as AUDIT, the replay was

~~~sh
AUDIT=/home/meow/Documents/Codex/2026-12-18/new-chat/outputs
.venv/bin/python -B "$AUDIT/phase9_author_checks.py" .
~~~

[Replay output](author_output.txt) is retained. The program hash is e1d50f20a71bfd766f8bcea8ea90379f7c81acf4316ace044aa1681725e73233. The review's numerical targets were known in advance. Neither agreement with those targets nor two runs of a shared engine constitutes an independent derivation. The four reports give the independent methods and numerical discrepancies. No confidential input, source publication, unpublished draft or private project was sent to an external service.

## Numerical provenance and failed checks

| Investigation | Reproduction, new check and boundary |
|---|---|
| [PRB](prb/REPORT.md) | Direct extraction from physical columns and comparison with the earlier parser, neighboring tabulated pressures, 80-digit centered differences, signed units, row commitments and all 66 path corrections. New contacts and positive atoms. The original degree-12 Bernstein proof and the separate rational quadratic interpolation proof cover the origin, finite positive energies and the tail. The latter covers 3,403 cells. Witness bounds check every row. The old upper fails with the new input. The convention is printed temperatures and heats, fixed path constants, interpolated expansion, 50 decimal significant digits and nearest-even h to 24 places. |
| PRB sensitivity | Independent 58-digit log comparison of 45,760 triples per scenario, all one-reading deletions and a constructive lower and upper cover. The offset comparison uses all 2,197 assignments. Replayed 16 search stages and plate generation. Of 138 file comparisons, 60 match the historical bytes, 75 changed and three are new. Two earlier labels fail a 5.5 cut when frozen. Of 1,121 iterations 188 failed. Eight initially sampled one-ppm winners exceed one on refinement and another lacks confirmation. Response and measurement screens, the empirical heat error padding and the restricted curvature search have narrower status than the heat-only certificate. |
| [Physica A](physica_a/REPORT.md) | Repeated the prior integer proof in both clean runs, then ran [the portable copy](physica_a/src/verify_arrays.py) with hash checks for all native slices. [Counts](integer_check.txt) match. Exact ramp counterexample, direct logarithmic scores, exact maximum-mass comparisons and ten 55-digit near-switch tests supplement the replay. All 902 winners and all switch orientations match. The weaker comparison loses to interpolation. Binary grid rounding differs from rational ties to even in three of 410 cases. |
| [JLTP](normal_density/REPORT.md) | 211 chord, 211 shape-preserving and 232 cubic cells. Counted oriented segment straddles and solved piecewise polynomials separately. Explicit derivative polynomials confirm cubic turns. The nearest of 326 interior derivative roots to a knot is over 0.0000064 inverse ångströms, well outside the duplicate-root filter. Critical levels, horizontal pieces and isolated contacts are separately recorded. The inverse-coordinate, pullback and cumulative responses agree to the 0.0000001 ppm criterion at 16 and 24 nodes. The linear pinned case fails at six and ten. The sharp-constant check uses both centered and raw equations. The report identifies a failed finite-difference trial. |
| [Cryogenics](cryogenics/REPORT.md) | The 72 signed protocol records, 12 pulses, six designs, reference signs, derivative extrema, time/heat allowances and thermometer transformations include the misses. Integrated check of the nominal curve and its first moment by two Chebyshev degrees and quadrature. Scalar optimization agrees with interval intersection. A separate direct quadrature calculation reinverts all 543 sweep points, with both adverse signs on each historical curve for the plotted .1% case and new inversions of the unity envelopes. All four plotted ordinates agree within 0.00000001 mK. There were no unsupported temperature cases. The 26 sign-bracketed transitions are a numerical search only. |

An early parser expected the pressure table to end before a neighboring column and failed the five-temperature assertion. The extraction now selects the printed exponent and matching temperature without that end-of-line assumption. The test was rerun from fresh destinations. Two readback checks initially included multiple Gaussian widths and the endpoints among plotted interior extrema. Selecting 0 and 50 mK for the response table and testing the actual interior stationary points resolved both. Neither error was treated as a passing run. No manuscript acceptance tolerance was relaxed.

## Reproduction and tables

Follow the [commands and environment](README.md). The actual two runs used the same constituent commands as [run.py](run.py) in runs/phase10/a and b, with separate output trees and overlapping jobs. The wrapper's comparison mode ran against both. [checks.txt](checks.txt) records the final combined test. [TIMINGS.csv](TIMINGS.csv) records seconds from the host timer for the numerical stages. Summed elapsed times are 1,679.24 and 1,685.04 s, respectively. The portable proof took 239.26 s. The supplied check took 3.08 s. The combined checks took 22.73 s. The total recorded user and system CPU time is 6,249.28 s across cores. These sums are neither wall time nor a charge. They exclude exploratory retries, builds and editing. No GPU or paid compute was used.

* 378 live [dependencies](dependencies.sha256) matched. For superseded papers the 82 Phase 9 baseline entries, 18 Phase 9 previews and 92 starting paper files were verified against the matching 35d975e snapshot, using local bytes for external caches. The original Phase 9 table program was run against its own extracted TeX and results. All 208 entries in ten historical tables passed.
* 34 tests cover project physics, edges, extensions and the historical Phase 5 and 6 physics code. All three Phase 9 groups passed seven tests each. The [10 Phase 10 regression tests](tests/test_phase10.py) include TeX readback of the changed tables and the five affected PRB review tables. They check exact rational coefficients and atoms, outward arithmetic for enclosures, displayed precision, counts and failure flags. [Four figure tests](tests/test_figures.py) check the changed panels.
* [replays.sha256](replays.sha256) contains 228 paths per comparison, covering 138 regenerated PRB results and plate files, nine independent proof and trace outputs, 48 historical Phase 9 result and plate entries and 33 current result and figure entries across the three other tracks. The latter include the relocated copy of the Phase 9 certificate. This counts file paths, not independent datasets. Digests come from the same software environment.

### Display checks

* PRB Figs. S1 and S3 use the observation, thermal, offset, allowances, frontier and optimized tables. Figs. 3, 6 and 5 use group tests, participation, model-specific upper witnesses, the dual profile, atom rows, offsets, response windows and joint limits. Readback checks the point files directly. Figure 6 distinguishes the earlier coarse functional and refined contact. The other five Phase 5/6 plates reproduced the old bytes. The three Phase 3/4 article assets match the starting revision.
* Physica A Fig. 2 uses every switch and the two grouped means. The latter are regrouped from predictions. JLTP Fig. 3 uses merged exceptional bands and the original sample locations. Membership agrees at every sample and every open-cell midpoint. Cryogenics Fig. 3 uses distance curves, source ratios, fold maxima and worst errors grouped by pulse. Fig. S2 uses the separately tested sweep. The 27 active figure files match their research originals or the preserved starting record.
* All edited TeX files were built from the actual project directories into empty build directories with pdfLaTeX, BibTeX and three further LaTeX passes, shell escape disabled. Poppler rendered every page at a 1,420-pixel long edge for visual inspection. Titles, author order, affiliations, tables, figures, proof displays, floats, reference lists and margins were reviewed. No missing citations, unresolved labels, overfull boxes or clipped content were found. The PRB class emits a nameref label-definition warning and a BibTeX journal-list setting notice. The numbered APS supplemental reference has an empty year by design. Underfull spacing in the PRB outline was visually acceptable. The verifier permits only the identified warning lines.
* [previews.csv](previews.csv) records the PDF, layout text and full raster stream digests. Pages are PRB 13+10, Physica A 8+5, JLTP 11+7 and Cryogenics 7+7. The bylines in all eight first pages match their projects. Fonts are embedded. TeX inputs contain the preserved author details and use local graphics.

## Private package verification

[verify_release.py](verify_release.py) takes committed files from these four projects and this study. It excludes prior archives, build files, raw arrays, publications, PRE, plan2/ and other studies. The four editable ZIPs have 19 PRB, 10 Physica A, 14 JLTP and 11 Cryogenics members. Internal reviews, ledgers, separate highlights and reserve images are confined to the combined private author package. The two PDF previews are included for convenience.

For each ZIP the script tests CRCs and compares every extracted member with the local file bytes. In a new temporary directory for each order, it extracts the editable project without either preview, strips environment search overrides, disables shell escape and local latexmk initialization and builds both roots. It compares all eight rebuilt documents in **both orders** with the first-page checks, font checks, exact layout text and exact rendered images of the saved previews. Archive SHA-256 entries are checked at the destination. The export is under runs/phase10/exports/ and excluded from Git. The external SHA256SUMS.txt and final package hash are intentionally outside the archives.

## Change history

0c021fb records the initial commitments and protocol. 5c888d0 rebuilds the SI targets and heat proof. 7a217f2 carries the corrections through the searches and PRB outline. 29a845c, 50b80d6 and 79b334b contain the Physica A, JLTP and Cryogenics work. aec7b5a records the comparisons, regression checks and export program. This record and the linked assessment are committed separately. Obtain the exact complete list using the first command below.

~~~sh
git log --oneline 35d975e..HEAD
git status -sb
git diff --exit-code 35d975e -- . ':!studies/phase10' ':!papers/PRB' ':!papers/PhysicaA' ':!papers/JLTP' ':!papers/Cryogenics'
grep '  papers/PRE/' studies/phase10/papers.sha256 | sha256sum --quiet -c -
(find plan2 -type f -print0 | sort -z | xargs -0 -r sha256sum | sha256sum) | cmp studies/phase10/plan2.digest -
~~~
