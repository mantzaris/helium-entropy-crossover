# PRB verification record

Initial state, time control, dependencies and failure rules are in the [joint design](../../phase6/DESIGN.md). The independent code, results, proof review and design were frozen at f2cbecb before inspecting the author verification ZIP. The [freeze](configs/pre_audit.sha256) covers 37 files. This was a known-target verification by models on shared inputs.

| Task | Result and boundary | Trace |
|---|---|---|
| Essential provenance | Reprint identity, section 7 and visible p. 1238, raw-order split columns and second layout parse. All 66 temperatures, measurements, source IDs, exponents and widths agree. Decimal conversion differs by under 2.5 × 10⁻¹⁹ fraction. | [Crosswalk](results/source_crosswalk.csv), A40 |
| Essential source split | All seven subsets, three path scales and three further scenarios. 143 pooled failures span series, 57 use all three. The worst triple and adversarial arithmetic bound agree. | [Failed triples](results/failed_triples.csv), [uses](results/row_participation.csv), A41 |
| Essential continuous lower bound | Eight signs, ordering and normalization verified. Integer enclosures on 51,200 cells and tail, plus a stationary-point challenge. | [Original certificate](results/certificate.json), [extrema](results/dual_stationary.csv), A42 |
| Essential upper bounds | 462 rows across ten independent half-grid proposals and 462 rows for the author's weights, checked with positive rational exponential enclosures. No optimum inferred from termination. | [Own rows](results/atom_checks.csv), [author rows](results/replay_rows.csv), A43 |
| Independent tightening | 66 residuals at four atoms, exact inverse Bernstein transform, 1,600 panels with 1,623 final subintervals, depth at most ten, analytic tail. | [Cells](results/contact_cells.csv), [rows](results/contact_rows.csv), A44 |
| Essential theorem | Isolated read-only model assessment plus separate writer reconstruction. Active branches, boundaries, exact moment kernel, radial gluing and detector counterexample. | [Review](PROOF_REVIEW.md), A33 and A45 |
| Essential reversal | 17 pair/response settings, 68 individual solutions across two refinements. Both root errors retained. Zero bracket changes sign. | [Roots](results/window_roots.csv), [zero](results/zero_bracket.csv) |
| Essential curvature | Repeat of both hashed enclosure artifacts including all six endpoint rows. Independent profiling on 6,456 spectrum/observation residuals, 501 temperatures per pair and changed polynomial checks. | [Costs](results/joint_rows.csv), [shapes](results/caps.csv), A35 and A47 |
| Recommended offsets | Full 66-row offset witness, nominal path fixed, separate from the historical 287 necessary passes. | [Witness comparison](results/replay_upper.csv) |
| Recommended widths | Recomputed both numerator and residual widths for uniform and reserved settings. No exact infimum asserted for these variants. | [Brackets](results/certified_bounds.csv), A43 |
| Recommended kernels | Three symmetric kernels and both asymmetric orientations, checked moments and signs. Two added responses at one setting are separate from 18 previous crossed tests and six completions. | [Moments](results/response_moments.csv), [variants](results/cross_replay.csv), [cusp check](results/cusp_check.csv) |
| Recommended measurement | Bilateral contrast and required precision, explicit separation from experimental intensity, path and response. | R18, R20, A38 and A48 |
| Recommended pressure control | 122 individual centered, scaled fold predictions versus the sealed Phase 5 audit comparison. Mixed MAE effects. 5/61 and 190.1 mK remain separate. | [Folds](results/folds.csv), [summary](results/pressure.csv), A39 |
| Recommended opening and graphics | Four new figures with data, 14 inherited comparisons, 38 tables. PDF, PNG and report render inspection completed. | [Index](results/PHYS-P6_figures_tables.csv) |

## Regeneration

A clean CPU run recreated all 27 frozen numerical files, six audit comparison files and one retained Gaussian context table byte for byte. Two reviewed audit scripts reproduced five archived CSVs exactly. The projection of the archived source rows, eight coefficients and three conventions was checked separately. No script was run from an unverified archive. The figure build recreated 16 components and two PDFs byte for byte. The 12 study tests include wrong ID, sign, scale, source digest, weight and polynomial challenges. The three ledgers regenerate separately. Every rendered page was inspected, as were the new plots. Earlier integrity checks and test counts are recorded jointly.

The historical search itself was not repeated. Source spectra, the corrected full archival deposit, thermometer errors and detector covariance are absent from the portable package. The latter three are also unavailable for experimental validation in the authorized checkout.
