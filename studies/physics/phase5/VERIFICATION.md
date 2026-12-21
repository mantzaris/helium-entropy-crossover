# Verification record · PRB Phase 5

## Order and scope

Work began on 19 December 2026 at 20:28:11 UTC (monotonic 74657.95425 s). The seven-hour limit ends at 03:28:11 UTC. The final numerical replay and independent render comparison finished by 21:27:30 UTC, inside the first hour. The final response records the total including packaging. CPU only, i7-10750H, three workers for parallel stages, one BLAS thread per worker, binary64 and exact rational arithmetic where indicated. The external GPU was unavailable to the management utility. No drivers, cloud or paid compute were used.

The starting local main commit was `bfd93185e53da6b4443627319d161e560dc4db32`. Local origin/main was 31 commits behind with none ahead. The untracked planning directory stayed outside version control. No branch, push, historical manifest replacement, PRE edit or manuscript was made.

* `32f180e` locked the primary sensitivities, grids, targets, allocation and stopping conditions before optimization. This was a follow-up to known results. There was no new holdout.
* `edde115` froze four independent source files and seven derived results before inspection of the audit code. The private ZIP digest was checked first. Its reviewed dispersion script ran alone in isolated scratch. Both CSVs matched the supplied digests exactly. The comparison retains signed discrepancies and does not assume that shared solvers verify themselves.
* `ecd4810` added absolute tests, thermal obstructions, smooth fits and complete catalogue counts. `4fcf8c9` added nonlinear searches, the enclosure, controls and measurement design. `409de41` added direct cubic integration, its separate dense-chord check and regression tests. The final snapshot identifies its own commit in the export index.
* The author challenge, thermal values and all prior pressure results were known before their confirmatory checks. The mixture was designed after the individual shape stresses. It is not a holdout. The earlier 5/61 outcome and the unfavorable or unresolved observations remain in the report.

## Resource measurements and clean replays

[Timing](results/runtime.csv) separates program calls from the contained stages of the final replay. Peak resident usage is the operating system high-water statistic for the command or its largest child, not a sum across workers. Do not sum nested timings. The first independent benchmark took 9.81 s. Before extending the optimization a two-case pilot took 4.31 s. The 300 starts took 137.39 s in the first full optimization. No additional time was sought.

The first complete replay regenerated 84 of 84 tables bytewise in 489.38 s. A subsequent sensitivity check added two result files. The final workflow reads the newly generated coefficient record within scratch, removing even the unnecessary read of its identical frozen counterpart. The full 16-stage rerun took 485.11 s wall, 1184.45 s user CPU and 34.40 s system, with maximum reported RSS 1,187,432 KiB. [All 86 numerical outputs](results/reproduction.csv) were identical by SHA-256, including the near-zero refinement. The separate author replay and administrative figure, claims and timing tables are outside that count.

A new rendering from the regenerated tables, a new Matplotlib cache and an empty typesetting directory took 26.76 s. Both reports, all six PDF/PNG/point/metadata sets and the figure index matched byte for byte. The six panels of evidence contain 4,037 plotted records across 24 subplots. We reviewed every page of both PDFs (18 and 41 pages) as rendered by Poppler, including the inherited plots and sources. TeX passes checked for overfull boxes, missing characters, unresolved references, and duplicate labels. PDF checks included text extraction, embedded fonts and absence of Type 3 fonts. The first draft's overlong table-source line was shortened. A trial plot error was fixed before the final clean build.

## Numerical and empirical limits

| Check | Observation | Disposition |
|---|---|---|
| Pressure transfer | 61 cases, 5 bracket hits, direct deletion agrees with leverage calculation within 10⁻¹² K | Historical failure stands |
| Published dispersion | 1,010 matched energy and error entries, 880 exact shared knots | No independent evidence counted twice |
| Decimal ties | At 2 and 3 errors the audit counted 59 and 20 versus strict decimal 55 and 18 | Rounding at equality, maximum unchanged |
| Independent audit comparison | Maximum discrepancy below 3.6×10⁻⁸ mK for the sharp shifts, below 3.82×10⁻¹⁰ ppm for heat | Signed and symmetric conventions stay separate |
| Heat quadrature | Highest pair-ratio disagreement on the independent 501-point mesh below 1.56×10⁻⁹ ppm | Numerical padding .0002 ppm plus analytic truncation terms, no directed-rounding claim |
| Nominal calorimetry | 143 of 45,760 triples fail, strongest fixed log bound 1.351206 | Conditional contradiction, sensitive to inter-series thermometry |
| Catalogue | 1,160 roots from two 145-label lists, native versus inherited discrepancy below 4.88×10⁻⁸ mK | Keep exactly 141 distinct vectors per list |
| Search | 300 starts, 1,126 recorded iterations, 188 failed checks, 75 feasible objective winners | Achieved lower bounds, complete original trial records |
| Coarse localization | 18 winner differences above 10⁻⁶ mK, maximum affected root about .00473 mK | Retain original scores, use direct comparison and high-resolution refinement |
| Fixed labels | 1,240 bracketed roots, two near low-band competitors and no ties under stated criteria | Use both root errors and a 2×10⁻⁷ mK per-root floor for checked chord comparisons |
| Primary independent roots | Maximum refined disagreement 4.73×10⁻⁸ mK or less across 160 roots | Accurate signs in the designated brackets, no claim about all unseen tangencies |
| One-ppm optima | Eight refined violations and one inconclusive upper estimate among ten | Retain failed versions, contract only where needed and test the actual new spectra |
| Smooth sharp sensitivity | One native reversal alternative initially +.00850 ± .01778 mK | Direct cubic gives +.004860, 768-subdivision cross-check +.004865. Below .01 mK screening margin |
| Curvature parents | Logistic sign failure for sharp parent and double-width sign failure for reversal parent | Both failures retained |
| Mixture | Minimum lower margin above .0818 mK across 18 response combinations, interval upper estimate .413332 ppm on chords | Post-screen model example. Truncation at the final measured q increases shared heat loss to 6.125 and fails the illustrative 6-unit heat box |
| Enclosure | 10,844,675 subcells at each of two final temperatures, both integer inequalities strict | Bound on precisely the pinned chord family under A35 arithmetic assumptions |

The three-temperature test depends on reported values interpreted as simultaneous intervals. Its negative result is not a statistical rejection of the experiments. No independent joint likelihood, temperature-dependent discrepancy model or detector calibration has been established. See [the source and access log](literature/SOURCES.md) for the missing corrected deposit and thermometer records. The positive examples remain conditional even when the numerical sign is secure.

## Integrity

Earlier read-only integrity programs passed before and after the research. Phase 3 verified 44 support, 58 render and 50 numerical entries. Phase 4 verified 54 support, 38 render and 58 numerical entries. All 14 original source checksums and 44 existing repository and physics tests passed. The 13 additional tests passed with the authorized inputs, including an independently formulated calibration LP, dense covariance solve, exact fraction check, endpoint conventions and zero-deformation checks. A standalone copy can run 12 of those tests and skips only the raw-source control.

The local manifest covers the Phase 5 files except itself. The portable archive carries an additional whole-export manifest including the first one. The offline checker verifies direct evidence links, figure input/output hashes, the audit freeze, the exact arithmetic chord condition, recomputed signed shifts, finite pair counts, winner constraints, mixture parameters, negative controls and integer ordering. Package verification is separate from the numerical replay. No historical seal was extended or refreshed.
