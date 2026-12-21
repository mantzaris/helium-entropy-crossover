# PRE verification record

[Design](configs/PRECHECK.md) · [Frozen evidence](configs/pre_audit.sha256) · [Independent proof review](PROOF_REVIEW.md) · [Discrepancies](DISCREPANCIES.md)

Commit 770f334 sealed 34 files including 24 independent numerical records before the mathematics scripts were inspected. Proposed numbers and constructions were known from the review note. Separate model reviews examined the arguments. These activities are neither blind nor independent human review.

| Test | Result | Evidence |
|---|---|---|
| Optimality, interpolation and support | Checked signs at zeros, structural supports, common knots, endpoint balance, primal attainability and support prices. Regularity requires slack or relative interior. | A01–A03, A08–A11, [review](PROOF_REVIEW.md) |
| Four-cell and joint examples | Exact residual radii at 161 points including saturation, analytic sign by formula and magnitude by two integrations, three joint margins, strict concavity exclusion and −83/13824 stationarity price. | A04–A05, [rational calculations](src/exact6.py) |
| Information design | Two anchor experiments with both signs each, 51 budget allocations, 64-probe counterexample, complementary pair and small exhaustive control. | A06–A07b, A10, A25–A26, [optima](results/probe_optima.csv) |
| Historical regimes | Recounted all 36 summaries from the earlier records, including incompatibility and all failed attempts. No refit or new sample. | [Prior counts](results/prior_counts.csv) |
| Spin construction | 91 settings screened, 87 retained. Two permutation ties and 84 nonties in two scopes. Checked all 336 signed primal and dual bounds in two implementations. Integer partitions and rational hinge integration retain the input rounding budget. | A23–A24, [standalone reader](src/spincheck.py) |
| Numerical controls | 336 polygon LP and 336 original conic comparisons plus one retry. All sign decisions agree after the retry. Largest certified gap 1.074 × 10⁻⁹, below the distance of every nonzero sign from zero. | [Solver summary](results/solver_checks.csv), [all sides](results/spin_controls.csv) |
| Majorization and local rises | 1,449 coarse rows, 1,435 accepted. 101 local peak-neighbor pairs in two masks. 53 target dominances and 43 forced rises, including 45 and 41 of the 61 selected. Two missing maxima preserved. | A16–A20 and A28, [pairs](results/next_pairs.csv) |
| Direct fine control | Three normalized saved forward comparisons in two curvature boxes. All six signs positive. Rechecked 591 native TV values. Only Chebyshev has forward dominance. | [Fine table](results/fine_pairs.csv) |
| Whole path | 1,328 accepted rivals per scale, 6,640 comparisons. At nominal radii 43 excluded, 18 possible. Checked all inner margins, strongest outer competitors and the two additional exclusions. | [All rivals](results/all_competitors.csv), [exact decisive quantities](results/decisive_areas.csv) |
| Simultaneous | Exact curvature integrals and endpoints. Ten weighted bounds computed. The 4 to 1 and 25 to 7 obstructions and matching common witnesses give maxima 15, 17, 17, 17, 17. Coordinatewise nesting proves the plateau. | A27–A29, [bounds](results/conflicts.csv) |
| Author replay | Five original and four confirmation files matched the archive byte for byte. Compared 86 signs including 84 nontrivial LP intervals, 305 paths, five sensitivity rows, 61 peak and target matches and 122 pressure errors. | [Checksums](results/audit_digest.csv), [LP](results/audit_spin.csv), [paths](results/audit_paths.csv), [summary](results/audit_comparison.json) |
| Reports | 23 integrated records, 33 earlier IDs, 12 figures including eight inherited, 18 tables. Inspected every rendered page. | [Ledger](results/MATH-P6_claims.csv), [index](results/MATH-P6_figures_tables.csv) |

A clean CPU regeneration reproduced 24 primary files and four comparison files byte for byte. The three generated navigation ledgers and the publication build are checked separately. The package tests include 14 positive and adverse cases. Private input arrays, audit source, old solver logs and earlier fit histories stay outside the portable archive. The original coarse states, their independent errors, solver and physical continuity assumptions could not be verified. These are limitations of the helium application.
