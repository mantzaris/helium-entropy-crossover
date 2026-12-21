# PRE | Internal review of the inverse problem

Use the [evidence index](evidence.csv) by source ID. The first 53 rows cover every primary record. Three Phase 7 tables and 45 historical links follow, then the Phase 8 conclusions and literature checks. A historical row is a cross-reference, including when its statement was rejected. In the locators below, R and A mean physical pages of the research report and technical appendix under `studies/mathematics/phase6/report/`. A derivation number is its printed heading. File stems in the explanations refer to `studies/mathematics/phase6/results/` unless an earlier directory is given.

## What would a skeptical reader need?

**Which theorem is inherited?** Taylor, Hendrickx and Glineur, Theorem 4, supplies general smooth strongly convex interpolation. In one dimension the gap test for −G has a direct proof by translating excess curvature. The inverse contribution joins these attainable increments to all normal cones at once, including one-sided free zeros, then projects to supports and one max-min margin. Greedy filling at *fixed* slopes uses a single balance equality. Do not use that greedy calculation as a proof when slopes are free. See R2, derivations A01–03 on A2–4 and A11 on A13, and article Sec. III. If requested, add the explicit capacity test ∑lower ≤ 0 ≤ ∑upper and the flat threshold proof.

**Is the reversal a scale, regularity or feature artifact?** Both signs survive unit drop, endpoint gauge and the same quadratic readings. Exact multipliers are table-specific. On the four-state slice the third difference annihilates both fitted gradients, each table has its own second moment and both optima are unique. The analytic contrast has absolute value 0.000379407389209. Smooth limits need interior slack or the moment-image condition. A curvature jump can prevent attainment. The polynomial jet argument only splits a tie if an interior value is free. Inspect Fig. 1, R3, A04 on A5, A08–10 on A10–12 and A26 on A31, plus exact_review.json. The ten-cell and incomparable examples deliberately use engineered columns. They demonstrate logical distinctions. The independently generated two-moment spin grid addresses physical relevance.

**Can pairwise wins be put together?** No. Under the prescribed slopes, each separate challenge for S yields 19/80000, yet equal rival mixing gives −3/40000 jointly. Strict Jensen on the final cells excludes even shared first place for any strictly concave rule. Conversely, crossing prefix sums in the engineered four-cell control allow +1/512 without stationarity but give an upper bound of −83/13824 with it. See joint_example.csv, A05 on A6 and Table I. A referee asking about solver dependence can be given the independent block prices in Appendix B.

**Why does requiring every spin equilibrium matter?** Every added observation intersects the feasible set. With all 87, the previously reversible zero-based cases that become protected are

```text
2 7 8 16 17 18 20 26 27 28 29 32 33 34 38 39 40 41 42 43
45 52 54 58 59 60 61 62 64 65 68 72 73 74 78 79 80 83 84 85
```

The two permutations are 10 and 36. All 12 original protected signs persist. Each remaining reversal satisfies the same 87 normal constraints, possibly with a different admissible function per objective. The result says nothing about reversing all 32 simultaneously. Consult spin_grid.csv, spin_intervals.csv (changed flag), A14 on A16 and A23–24 on A27–28, Fig. 2 and Table S2. [Older spin panels](reserve/MATH-P3-F03.pdf) show pair-only bounds in B and C and a different curvature class in D. Only A is a canonical energy control. Use this figure in a revision solely with those distinctions. The narrower default class has ten incompatible pair tests.

**How far can the numerical signs be trusted?** In the spin calculation the proposals alone are insufficient. The 336 signed checks combine attainable rationally repaired drops with independently priced upper bounds on the true input knots. Largest gaps are 1.074 × 10⁻⁹ pair-only and 1.894 × 10⁻¹⁰ all-table, rounded. The sign decisions are separated from zero. Consult spin_proof.json, solver_checks.csv, solver_retry.csv and `studies/mathematics/phase6/src/spincheck.py`. Retain the 35 reduced-accuracy proposals and conic retry for case 26. The earlier synthetic systems instead use numerical screening tolerances. Of 5,860 linear solves, 23 attempts failed in C and two in F. Some lower-rank displacements remain unresolved. The paired display below can answer questions about tiny challenger margins.

**MATH-P6-T-A15-1 · A13 on A15.** Attained challenger advantages in millionths of a normalized score. Columns report separate lower witnesses, so equality is unnecessary. See `studies/mathematics/phase3/results/conic_check.csv`. Path 829038 was already ambiguous with exact readings.

|System|Original|Alternative|Polygon|Cone|
|---|---:|---:|---:|---:|
|Graph 3|5|2|3.6444|3.9995|
|Graph 7|3|6|0.6554|0.7786|
|Graph 11|2|5|3.2326|3.4857|
|829020|4|3|0.0353|0.0781|
|829030|4|3|0.1851|0.1826|
|829038|3|4|0.2691|0.2991|

**What changes with noise?** Counts change both tables and empirical moments. None of the 300 replays admitted exact joint optimality. Relaxation at .003 recovers 0, 58 and 100 feasible cases and 0, 50 and 77 unique tops per 100. A planted-score hit is a different event. Table S1 and Figs. S1–S2 give the comparison. See prior_counts.csv and `studies/mathematics/phase3/results/sample.csv`. The regret inequality keeps moments fixed. The noisy slope theorem is a third experiment. [Historical design panels](reserve/MATH-P3-F04.pdf) give noisy controls and an oracle using planted leaders. Do not extrapolate the uncentered allocation in A to binding endpoint constraints. A25–26 on A29–31 and Fig. 4 provide the corrected design, including the .045 counterexample. Conditional width reductions from fixed probes need not be submodular.

## Scope of the conditional helium example

**What does the reconstruction assumption buy?** Flatten each candidate peak once and steepen each rival once. Independent TV balls and a common bounded curvature yield a compact convex set of attainable scores. Use net vertex weights in any graph with shared vertices. A favorable state chosen separately per edge could violate the problem. Fig. 5 and A27–29 on A32–34 give the 4-to-1 nominal obstruction and the inward example. At nominal scale 43/61 fail a full-path test and 43/101 fail a next-step test. The latter includes unselected local maxima. Two missing paths stay out. Additional constraints can keep exclusions and remove witnesses. Unknown coarse states, correlations, original solver and grid effects preclude identifying the true trajectory. See selection.csv, next_pairs.csv, all_competitors.csv and conflicts.csv.

**MATH-P6-T-A34-1 · A29 on A34.** Curvature starts at the given value. Apply the listed jumps and switch to the stated constant at .25. Use the endpoint Green formula to integrate. At 90% both separate examples work on 12 atm spline. Nominal common and separate leads exceed 0.00007936 and 0.00000220. Compare curvature.json and path_checks.csv.

|Purpose|Start|Jumps|Tail|
|---|---:|---|---:|
|17 peaks|3/2|−1 at .00250, +1 at .01400|1273/1500|
|2 atm exception|1/2|+1 at .00725|843/1000|
|Alternate at 90%|1/2|+1 at .00705|12641/15000|

**How do fitted scores and fixed orders differ?** The supplied libraries can change with temperature. Chord normalization moves maxima. Signed contributions over 100% can occur when terms cancel. A worked local contradiction below includes a retained timeout. The three direct saved tests have different evidence. In fine_pairs.csv, peak and next_t are hundredths of K and n counts accepted temperatures (198/200/193). The originals have 1,776 coordinates. Counting entries strictly above zero in either saved vector gives unions of 822/980/1,075. Individual peak and next counts are 768/807, 928/948 and 1,027/957. These are counts of represented values, sensitive to tiny tails. They carry no additional physical cutoff. See A21 and A21b on A24–25, Table III and Fig. S4.

**MATH-P6-T-R8-1 · R8.** At 15 atm use independent native TV radii at .40 and .45 K. Rise bounds in normalized score × 10⁴, nearest display. Chebyshev at .40 K timed out with a retained iterate. Neither other representation timed out.

|Basis|Peak TV (%)|Next TV (%)|Rise bound|
|---|---:|---:|---:|
|Spline|.296|.447|1.627|
|Chebyshev|.324|.357|1.702|
|Gaussian radial basis|.208|.355|1.766|

**MATH-P6-T-A22-1 · A19 on A22.** Next-step positive counts as both TV radii increase. Each distinct pressure and peak pair counts if any representation passes. This wider sensitivity sweep has no whole-path claim.

|Class and unit|1|1.25|1.5|2|
|---|---:|---:|---:|---:|
|Default, paths / 61|41|40|37|34|
|Default, pairs / 46|26|25|24|23|
|Wide, paths / 61|31|26|20|11|
|Wide, pairs / 46|21|18|15|9|

**MATH-P6-T-A26-1 · A22 on A26.** [Substitute optimizations](reserve/MATH-P4-F03.pdf) change both physical block span and fitted path. Values below are highest eligible maxima in K, in spline, Chebyshev and Gaussian radial basis order. At 2.50 and 15 atm, 57/1,242 coarse and 95/1,998 fine starts failed to return a validated iterate. See the stage and state files under `studies/mathematics/phase4/results/`. These are alternative analyses, never the missing original solver.

|Grid, anchors, iterations per stage|2.50 atm|15 atm|
|---|---|---|
|50 mK, 12, 24|1.10 / .55 / .65|.35 / .40 / .40|
|50 mK, 21, 24|.65 / .55 / .55|.55 / .40 / .40|
|50 mK, 12, 60|.90 / .50 / .55|.50 / .40 / .40|
|10 mK, 12, 24|.80 / .62 / .71|.56 / .47 / .47|

## Phase 8 | Decisions, comparison and audit

**Nearest results.** [Jaynes](https://doi.org/10.1103/PhysRev.106.620) provides the forward inference setting. [Kesavan and Kapur](https://doi.org/10.1109/21.44019) already considered inverse principles. The IEEE DOI resolved to record 44019. The early full text was inaccessible. The historical claim and pages 1042–1052 are supported explicitly by [Zozor and Bercher, Sec. 2.2 and Ref. 50](https://www.mdpi.com/1099-4300/23/7/911). [Domenikos, Chew and Leong](https://arxiv.org/abs/2604.24802) fit the entropy to the empirical system. Here the extra hypothesis is one curvature-bounded scalar generator for every prescribed table, including the common slope at a repeated probability. The additional pressure survey has no separately confirmed public identifier.

**What the results add.** [Taylor et al., Theorem 4](https://arxiv.org/pdf/1502.05666) supplies interpolation. The new comparison combines adjacent attainable blocks with all equilibrium normals and endpoint balance. [Kadziński, Greco and Słowiński](https://doi.org/10.1016/j.omega.2011.09.003) study extreme positions under compatible preference models. Our margins optimize a shared entropy over projected increments or one score per uncertain vertex. The exchange uses [Sion, Theorem 3.4](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-s.pdf). [Marshall, Olkin and Arnold, Ch. 3](https://link.springer.com/chapter/10.1007/978-0-387-68276-1_3) fixes the order convention, with the book dated by its 2011 copyright. [Horodecki et al.](https://arxiv.org/pdf/1706.05264) supply extremal approximations in full ℓ₁. The shared-curvature graph support, sharp examples and spin classifications are the project-specific evidence. Superstatistical reconstruction and a phenomenological spin Hamiltonian would address different premises. The grid here is defined directly by its Gibbs weights. No priority claim.

**Checks behind the conclusions.** Follow MATH-P8-Q1 through Q4 in the index. The four-state moments are (7/8,3/2) and (7/8,7/4), with score 171/512. On the ten-cell slice the two central increments give a joint ceiling −3/40000 and the rescaled block adds 1/3200 for either separate comparison. The signed certificate reader verified 336 bounds. The 86 row transitions reproduce the old marginal counts exactly. No simultaneous claim for the 32.

**Sensitivity.** In studies/mathematics/phase3/src/equilibria.py the first two Vandermonde columns impose normalization and a separate index mean for each extra table. The sum of index times direction is −10, hence 3/2−5v/16. In the 300 count replays C through E have no exact joint fit. All ten weighted bounds were recomputed as (3P−N)/(2 times the sum of weights) from exact signed areas. The 95% B comparison includes the already excluded 2 atm Chebyshev peak. Its next rival wins by at least 5.242680138 × 10⁻⁶. No additional exclusion follows. At nominal scale smallest_margin = 2.208337055 × 10⁻⁶ is a decision margin for the separate case, whereas common_slack = 7.9361763231 × 10⁻⁵ is the minimum positive lead for the common profile. These are different minima over the 305 scale-path records.

**Locations and author choices.** The proof of simultaneous comparisons is in Appendix D, with Theorem 3 in Section VI. The centered design is Proposition 4. The revised Table II and S5 retain the original comparisons. All nine figures and ten tables remain active. The older title strip alone is clipped on five plots. No raw marks changed. Keep the spin example central. Decide the prominence of the conditional helium illustration and how a calibrated derivative would be obtained. Original coarse optimizers remain unavailable.

## Bylines and editing checks

- George-Rafael Domenikos, Research Assistant Professor, Nanyang Technological University. [ORCID 0000-0002-1046-1068](https://orcid.org/0000-0002-1046-1068). Review email georgios.rd@ntu.edu.sg.
- Alexander V. Mantzaris, Associate Professor, University of Central Florida. [ORCID 0000-0002-0026-5725](https://orcid.org/0000-0002-0026-5725). Review email Alexander.Mantzaris@ucf.edu.
- The same byline and institutional addresses appear in the article and supplement. Decide correspondence and post-publication contacts, contributor roles and credit, other acknowledgments, funding, conflicts, disclosure of tools as applicable, and permissions for code, derived data and any future release.
- Checked the installed APS guide for REVTeX 4.2f (apsguide4-2, reprint, author and affiliation macros, and BibTeX), the [distribution](https://ctan.org/pkg/revtex) and both supplied example diffs. The live [PRE](https://journals.aps.org/pre/authors), [PRB](https://journals.aps.org/prb/authors), [REVTeX](https://journals.aps.org/revtex) and [supplemental guidance](https://journals.aps.org/authors/supplemental-material-instructions) pages were inaccessible to the research browser. Verify current deposit rules and prepare the supplemental deposit README at submission. Current one-column reprint settings are for editing.
- The main bibliography has one undated supplement entry with the publisher URL placeholder. BibTeX flags its absent year. No publication date was fabricated. Standard APS author-list and nameref label notices are benign. Both article and supplement compile using the local TeX files, BibTeX file and active figures alone. Source IDs in comments require no external input.
