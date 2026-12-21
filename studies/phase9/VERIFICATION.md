# Verification and handoff · 20 December 2026 UTC

**Scope.** Three new articles and their supplements were developed as private first drafts. All verification was machine-assisted. Replaying an implementation checks reproducibility. Differences of derivation, coordinate, arithmetic or algorithm provide the additional tests described below. A second human has not reviewed these results. [Decisions](DECISIONS.md) identifies what remains to be checked.

## Version and input record

Local main started at 2317bfbb30e1a8934c42fdd2445ead282a15daa0, 50 commits ahead of origin/main with empty index. The only untracked work was plan2/. No other branch was used. Private ancestor 996d963 remains. No remote write, submission, prior build or history edit occurred.

The 82 entries in [baseline.sha256](baseline.sha256) comprise 47 protected manuscript or index files and 35 research inputs. All matched on recheck. The aggregate SHA-256 of the sorted null-delimited plan2 file list passed through xargs -0 sha256sum and then sha256sum was 013bbe03571e62bc2fa0381c98c65d2476cbee6cfc6ca1ccf285ac551d8ab45e before and after. No files were added to the original projects. The assignment matches its source at 6924bd3d39fb752c3eb15194c2ab9436addd1e893889f30b83be7828c8bedc2a. Its final blank line intentionally remains. The pilot digest and choices recorded before the extension sweeps are in [PROTOCOL.md](PROTOCOL.md). The supplied program was read and run twice, with identical output. Its source, raw arrays, compiled source rows and third-party publications are excluded from the handoff. No substitute forward inputs were used.

Review covered both existing manuscripts, supplements, evidence and references, the four previous research and technical reports, contribution records, earlier decision documents and the inputs named in the brief. The ownership comparison is in [OVERLAP.csv](OVERLAP.csv). Source access, blocked material and journal-specific checks are in each LITERATURE.md. The local sources and calibrated temperature conventions are version-specific. Reconfirm access and rights before any release.

## Replay and interpretation

| Track | Pilot and independent test | Extension and failure record |
|---|---|---|
| A | All 420 winners from reconstructed radial integration agree with the 60 archived settings. Native 41-order power sums show 0 upward steps among 880. The opposite Bose example gives 1.379565716 and 1/log 2 by polynomial signs and a Sturm count. | A tolerance-based ramp screen leaves 82 possible comparisons unresolved. The subsequent directed integer subdivision covers all orders on the supplied finite family, with 323 oriented switches and 22 infinity tails in 1690 leaves. An ordinary floating evaluator brackets the switches independently. The order result does not extend by continuity to all temperatures. Frozen refinement, blur, modal competition, transfer, edge failures and boundary controls are retained. |
| B | Layout extraction gives 28/10/28 adopted readings. Scaled quadrature and polynomial integration agree within 4 × 10⁻¹⁵ mJ/mol. The three integrals round to 10.847233, 11.232669 and 11.064979. Spans 3.5533%, 1.9685%, 5.1624% refer to rebuilding the interpolant after translation. | Changing a continuous curve's coordinate instead gives 1.9687% and 5.1622% for the two shifted cases. Integrated error is sharp in the stated ratio class. Synthetic recovery verifies the differential. Placement at the heat median helps with accurate readings and fails a 1 mK specification with 1% reading error. The SI factor of 0.1 is independently checked. Old PRB certificates were neither changed nor transferred. |
| C | For each amplitude at six temperatures, inverse-coordinate quadrature with 8 and 16 points per piece agrees with 24-point pullback within 1.56 × 10⁻¹⁵ relative. Pair heat differences are at most 5.56 × 10⁻¹⁶. At 0.70 K the response shifts are +30.72465 and +307.19660 ppm. | Measure equality and sign use a primitive and all sublevel components. Three of 201 levels have extra crossings. Direct inversion on the remaining 198 has error below 5 × 10⁻¹³ inverse ångströms. Sampled three-arm solutions, coalescence through m=5, exact moment arguments and a separate fixed-momentum bound address distinct questions. The large-amplitude slope test fails. Pinned examples strongly suppress the effect. |

All leading pilot values were reproduced to the stated precision. The distinction between normalized stored arrays and a moving physical spectrum, between interpolation choices and historical calibration, and between exact energy measures and measured dispersion compatibility is part of each finding. The complete interval proof, heated-liquid design refinements, SI audit, branch stability and centered bound were exploratory extensions after the initial protocol. No test family was promoted to unseen experimental evidence. The reports record the sensitivity and unsuccessful controls. See each DERIVATIONS.md and the eight evidence rows in each paper review folder for technical assumptions.

### Computation

The local environment used Python 3.12.3, NumPy 2.2.3, SciPy 1.15.2, pandas 2.2.3, SymPy 1.14.0, Matplotlib 3.11.2 and pytest 9.2.0. A fresh, isolated all-track run took **315.73 seconds wall**, 312.17 user and 3.11 system, including tests. Approximate wall components were 294.32 s for A, 10.09 s for B and 11.28 s for C. The longest stage was the adaptive integer replay at 207.99 s. These are replay timings, exclusive of exploration, literature work, writing and typesetting. Thread limits for OpenBLAS and OpenMP were one. The bottleneck used arbitrary-precision integers, directed logarithms and irregular subdivision. There was no sufficient motivation to benchmark the external GPU. All calculations ran on the CPU. No drivers were changed.

All 36 result files and 12 vector figures were byte-identical between isolated replay and the archived outputs. The seven tests per track passed on the fresh outputs and again on the repository record (21 distinct tests). Nine selected existing tests passed with bytecode and pytest caching disabled (30 distinct tests in total). The full earlier test suite was outside this targeted regression check. Run from the full research checkout and choose unused destinations.

~~~sh
sha256sum --quiet -c studies/phase9/baseline.sha256
.venv/bin/python -B studies/phase9/run.py all runs/phase9/work/replay-01
for track in physica_a cryogenics normal_density
do
  for part in results figures
  do
    diff -qr "studies/phase9/$track/$part" "runs/phase9/work/replay-01/$track/$part"
  done
done
.venv/bin/python -B studies/phase9/run.py all studies/phase9 --test-only
PYTHONPATH=src .venv/bin/python -B -m pytest -q -p no:cacheprovider tests/test_physics.py tests/test_edges.py tests/test_extensions.py
.venv/bin/python -B studies/phase9/check_tables.py
sha256sum -c studies/phase9/previews.sha256
~~~

Do not restore an author file to make a historical digest match. For later edits compare against the recorded revision. Changes of library, font or rendering version can change bytes and last digits. Use normal Python with assertions enabled. The combined archive contains derived outputs and the table checker. Full computational replay requires the existing authorized inputs and previous code. Each track README specifies local locators.

## Six documents and four exports

| Project | Main pages | Supplement pages | TeX table entries checked | Active vector figures | Clean ZIP files |
|---|---:|---:|---:|---:|---:|
| Physica A | 7 | 4 | 77 | 4 | 10 |
| Cryogenics | 6 | 4 | 89 | 4 | 10 |
| JLTP | 10 | 6 | 42 | 4 | 13 |

Repository sources were built with pdfTeX 1.40.25 (TeX Live 2023 Debian) and BibTeX, with auxiliary files isolated. The Elsevier projects use the installed elsarticle 3.3. The Springer Nature project uses the unaltered December 2024 class and numeric physical-science style from the official archive with SHA-256 812e76dcaa9c28dc1bff1fb6065d51729b67d4ea140552a05088317414a3ecae. Use with the complete LaTeX base as specified in the vendor notice. No publisher examples or PDFs were included.

All 37 pages were rendered using Poppler 26.05.0 and visually inspected, including figure labels, captions, references and tables. All 12 figures were also inspected in grayscale. Enlarged equations were inspected in all three projects. The JLTP reference list was moved to keep its first supplemental entry together. The numerical checker parses ten tabular environments, excludes row labels and checks 208 entries against independently selected results within half a unit of the final digit. It caught a double rounding of the shifted Greywall heat. Table S1 was corrected from 10.76332 to 10.76331 mJ/mol, then its page was rendered and inspected again. The other pages were unchanged. Byline order, both email addresses, institutional names and ORCID comments were checked for all six documents. Each evidence ID is present in the corresponding TeX sources. No unresolved citation, missing glyph, broken cross-reference, overfull box, final LaTeX or BibTeX warning, or unembedded font was found in the clean release checks.

The editable archives contain the two complete sources, previews, bibliography, only active figures and build README at project root, plus the class, style and license for C. There are no outside body fragments, private review files, prior manuscripts, raw inputs or auxiliary files in those ZIPs. The separate private archive mirrors the three author projects including their review records and the studies/phase9 tree, excluding Git attributes. The companion SHA256SUMS.txt records the digests for checking all four archives. Keep all packages private.

For each ZIP, verify_release.py checks member contents and CRCs, creates two clean temporary copies by extracting without either preview and builds main then supplement and supplement then main. It uses latexmk 4.83 with shell escape disabled. **All 12 builds passed**, including the corrected table. Page counts, SHA-256 of layout text and SHA-256 of the complete 1420-pixel-long-edge PPM stream match the repository preview for every build. PDF trailer identifiers need not match. The tests use an offline full TeX installation. No online Overleaf upload was performed. Journal submission and anonymization checks are distinct from build verification.

~~~sh
.venv/bin/python -B studies/phase9/verify_release.py runs/phase9/work/check-export-01
(cd runs/phase9/exports && sha256sum -c SHA256SUMS.txt)
~~~

The export utility expects committed, clean project sources in the full checkout and a fresh destination. The author-facing archives are under ignored runs/phase9/exports/. The first three contain materials for direct editing. The combined archive is for private review only. No known typesetting defect remains. Final editorial decisions, source permissions, publisher declarations and experimental limitations are listed in [DECISIONS.md](DECISIONS.md).

## Local milestones

| Commit | Verified work |
|---|---|
| 7dee268 | Assignment, frozen protocol, protected inputs |
| 5187ff6 | Independent reproduction of all pilots |
| 12b6479 | A, comparison proof, prediction and adverse controls |
| b370170 | B, path units, calibration and pulse design |
| 0ddd3cc | C, shears, moment recovery and restrictions |
| 12f0747 | Three reports, proof and literature records, scope map |
| 91592ef | Physica A project |
| 77c9de2 | Cryogenics project |
| 7bad517 | JLTP project |
| de67889 | Numerical table audit, corrected supplement and clean-build verifier |

The final record commit is identified by the path history of this file. To review every changed path independently of any live author edits, use the following commands with the handoff revision.

~~~sh
handoff=$(git log -1 --format=%H -- studies/phase9/VERIFICATION.md)
git log --reverse --oneline 2317bfb..$handoff
git log --format= --name-only 2317bfb..$handoff | sort -u | grep -Ev '^(studies/phase9|papers/(PhysicaA|Cryogenics|JLTP))/|^$'
git diff --exit-code 2317bfb "$handoff" -- papers/PRE papers/PRB papers/README.md
~~~

The exclusion check should produce no lines. All work is local on main. The original papers and untracked author material remain outside every Phase 9 commit.
