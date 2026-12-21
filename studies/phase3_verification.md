# Phase 3 verification record

**Scope** · 19 December 2026 · Baseline 4804d0f · local main

## Integrity and experimental order

There were no intervening tracked changes at intake. The mathematical and physical definitions were committed at 613f8ce and e3d7519 before the respective new grids. The 47 mathematics and 62 physics receipt lines cover the inherited study inputs and new protocols. All 109 digests agree. No earlier protocols, negative forecasts, source records, reports or test modules changed. The new calculations and integrated reports were committed separately.

| Check | Result |
| --- | --- |
| Original source and exact-order checks | 14 source hashes and 516 independent rational checks passed |
| Previous study audit | 34 mathematics and 45 physics numerical files checked, with 29 claims and 15 figures. Offline recomposition matched the extracted text of all four previous PDFs |
| Project tests | 40 existing and 13 new tests passed. One SciPy warning reports that two options are forwarded to HiGHS |
| New numerical replay | 24 mathematics and 26 physics outputs agree byte for byte with the independent output tree |
| Figure and report replay | 58 generated files agree byte for byte, including all ten figure directories, both galleries, both figure indexes and all four full PDFs |
| Supporting files | 44 study files covering the input locks, literature, claims, placement, code, tests and editable sources |
| Figure data | 2,788 mathematics and 1,696 physics coordinates across 42 panels, with axes, units where applicable, captions, source digests and output hashes |
| Final typesetting | 8 + 19 mathematics pages and 8 + 17 physics pages. All 52 pages and ten figures were visually reviewed. No missing glyph, unresolved reference, overfull box or unembedded font was found in the final builds |
| Study registers | 23 claim records per direction, 13 literature comparisons per direction and 11 + 12 bibliography entries. One motivating entry is shared. All claim locators, source keys and local figure links checked |

### Independent evidence

The supplied review script was read before execution and rerun in the project environment. Its notes, code and output stay outside the distributable study package. The independent reconstruction uses exact fractions for the fixed and hidden derivative bounds, a separate trigonometric evaluation and direct quadrature at 85 decimal digits, normalized and rounded variants of the six challenger checks, and a separate cone problem with direct block reconstruction. The analytic proof covers the full stationarity budget. Checking the finite grid alone would not.

The physics root comparison used separate integration and center searches. The largest absolute discrepancy on 80 selected roots was 0.002587 mK after rounding upward. The 157 independent checks of catalogue extrema agreed within 5.01 × 10⁻⁸ mK. The small change in a PCHIP median under numerical refinement leaves the old comparison intact. The 51-point budget was checked again on 501 temperatures, where several candidates exceeded it slightly. The reduced-amplitude continuous check includes an interpolation and quadrature remainder but uses floating arithmetic. It is not an interval-arithmetic certificate.

Replaying the same software checks reproducibility. The different formulations and analytical derivations address correctness. Neither procedure turns the model spectra into experimental observations.

### Failures and corrections kept visible

* The original 516 order obstructions, continuation comparison and missed adaptive tracking criterion remain in scope. No slope-oracle count was relabeled as a probability-only result.
* Normalizing tiny input mass differences in the majorization calculation removed eight spurious open margins. The alternate linear solver completed every system after a slow duplicate run was discontinued. There were 25 failed optimizer calls in 5,860 and two reduced-accuracy original challenger cone solves. Directly reconstructed positive witnesses survived the input checks. Pair bounds still leave 107 open comparisons. The two spin permutations are retained in the raw table as numerical zeros and classified separately in the analysis.
* The historical clean-mask test passed. Extra smoothing and a center hole failed. The new physically motivated quartic does not pass the original gate. Geometric forecast ranking changes with interpolation. The fine-grid calorimetry failure, synthetic family residuals and lack of experimental coverage remain in the technical appendix.
* The mathematical proof states its strict feasibility condition and the obstruction on a saturated face. The physical analysis separates the frozen theorem from varying spectra, the continuous inverse limit from finite observations and the catalogue optimum from a continuous-family lower bound.
* A combined-test optimizer scheduling conflict during development was resolved by resetting the shared HiGHS scheduler in the new numerical test. The full run passes in a single process. The single warning concerns forwarding the requested one-thread and small-matrix options, without a test failure.

## How to check

The offline command uses standard Python and Poppler. In the study package, run it before editing files.

```bash
python3 studies/phase3_check.py
```

For numerical reproduction use the original checkout with its authorized inputs. Follow the [mathematics](mathematics/phase3/README.md) and [physics](physics/phase3/README.md) environment instructions. Then run the following commands at the root.

```bash
python scripts/verify_sources.py
python scripts/verify_orders.py
python studies/check_review.py --rebuild
python -m pytest -q tests studies/mathematics/tests studies/physics/tests studies/mathematics/phase3/tests studies/physics/phase3/tests
for d in mathematics physics
do
    python studies/phase3_replay.py "$d" --replay
    P3_ART="$PWD/runs/phase3/replay/$d" python studies/phase3_build.py "$d"
done
python studies/phase3_check.py --replay
git diff --check 4804d0f..HEAD
```

Use [the manifest](phase3_manifest.csv) to check numeric, rendered and supporting content separately. Each SHA-256 digest is relative to the named study's phase3 directory. The archive-level receipt also covers common scripts. Do not reseal a failed replay. First identify the changed inputs, code or environment.

The reference run used Python 3.12.3, pinned NumPy, SciPy and Clarabel, TeX Live 2023 and Poppler 24.02.0. The NVIDIA management utility could not communicate with the driver. No driver changes or GPU timing claims were made. Four to six CPU workers with single-thread numerical back ends and separate checkpoint trees were used for the batched tasks. One cold numerical replay took approximately three minutes for the original mathematical grid and five minutes for physics. The extra-equilibrium control takes about one second. These timings exclude typesetting and are machine dependent.

## Publication boundary

The incoming local history was 19 commits ahead of the verified public main eab06fc. Its first outgoing commit 996d963 contains investigator-only material. An ordinary push of any later main revision would include that ancestor. No push, alternative branch, worktree or history rewrite was used. The final local package is a selection of study files without Git history, motivating-claim analysis, original spectra, prior reports, source correspondence or plans. Reading a provenance entry does not grant redistribution rights.
