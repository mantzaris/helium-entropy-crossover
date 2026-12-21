# Phase 4 comparison and adjudication

The [pre-comparison record](phase4_independent.md) and its [54 checksums](phase4_independent.sha256) were committed at 1ce2fbe before examining the earlier review, pressure brief and illustrated summaries. The reviewer authorized for this phase received just the decoded-data source, scores, definitions and test instructions. That implementation used no earlier review code. Its results arrived during the primary implementation. Independence here means distinct computations and prior separation from the supplied assessment. It does not imply two blind laboratories or new measurements.

## Three records

| Record | Independent comparison and disposition |
| --- | --- |
| George-Rafael Domenikos's direct results | All 2,052 score positions were checked with their coefficient and acceptance masks. The 1,449 survey positions agree exactly with the original trace file. The 66 method summaries, 63 original peak rows and 22 target-comparison rows match by key, missingness and numeric values to rounding. The original release shape and baseline claims have the limits below. |
| Phase 4 reconstruction | Direct radial quadrature, integer prefixes and signed hinge integration were committed before unsealing. A separate long-double calculation used energy integration with an alternate radial check and exact normalized ratios. All 202 coarse raw/cut comparisons agree on order and both box classifications. A third, simpler bound is weaker, as expected. |
| Prior assessment and software | Read the assessment and inspected both scripts. Kept separate originals and working files outside the checkout. Removed the distributed output tables from the working directory before running the numerical script. All six replacements matched byte for byte. A second extraction copied only the two audited scripts into the working tree. Both regenerated PNGs and the two PDF rasterizations also matched. |

[Field-level audit](physics/phase4/results/comparisons.csv) covers all 95 non-key fields across nine tables. Matches include every key and every missing position. A byte_replay value of zero identifies direct tables to which the review replay is inapplicable. Full table hashes are repeated per field for convenient auditing.

| Earlier review table | Rows | Independent result |
| --- | ---: | --- |
| comparisons | 63 | Same peak statuses, competing maxima, timeouts, hits, prefix classifications and protected signs. Largest sliding absolute-error difference 2.01 × 10⁻⁸ mK or less. Rational recheck differs from the matched unquantized bound by at most 1.38 × 10⁻¹⁰ in score units. |
| crossings | 22 | Same reported and refined brackets and all sliding widths. Largest numeric gap below 2.16 × 10⁻¹¹ K. |
| offsets | 22 | Match after mapping phase to its negative modulo one. Maximum difference below 2.50 × 10⁻¹¹ K. |
| fixed_controls | 63 | Raw target controls have the same coarse leaders as the earlier cut convention. Dense min-entropy peaks agree and meet the strict local rule. Largest tabulated discrepancy below 8.13 × 10⁻¹² mK. |
| anchor | 3 | Same accepted counts, subsampled peaks, retained fractions, height ratios, crossings and signed phase summaries. |
| height_ratios | 201 | All original masks and forward ratios agree. Independent target ratio differences stay below 4.37 × 10⁻¹¹. |

## Differences that matter for interpretation

1. **Which target was used**. The review reads the reported coarse interpolation from the supplied comparison. We independently regenerate the numerator, denominator and population. The coarse maximum shift after target-only refinement is 6.075 mK at 4 atm. At 2.50 atm the supplied Shannon numbers match the original uncut target. The cut target is lower by about 1.2 × 10⁻¹⁰ nats at the three peaks. The 27.75 K release support and 30.15625 K viewer support agree at relevant precision after padding. The five pictured absolute totals at .55–.75 K agree within 1.7 × 10⁻¹⁴ relative. The source archive for those pictures was not supplied as a separate NPZ.
2. **Window phase**. The historical engine subtracts a fractional origin. Our convention adds it to the left edge. The ¼ and ¾ columns therefore exchange names. Zero and ½ are unchanged. Fixed edges and optimized windows are distinct. The pressure result also depends on whether 2.50 atm is included, the width and the interpolation. The previous review reused the project branch engine. The additional chord-intersection calculation is separate for linear dispersion. PCHIP uses two refinements of the same branch engine.
3. **Order and units**. The review's prefix direction and curvature sign are correct. Reported percentage is divided by 100 for half L1. This is directly verifiable for the 2.50 atm release only. Full L1 in the approximate-majorization source equals twice the transferred mass. The score is later minus peak. A nonpositive lower bound alone gives no inverse conclusion.
4. **Dimension and arithmetic**. The review clips the peak without filling the bottom. That envelope is valid with unbounded trailing support but is not a normalized feasible finite vector. It pads radii by 10⁻⁸ and uses a 10⁻¹⁰ sign threshold. Its rational check uses a 10¹² lattice. Actual quantization, truncation and integration discrepancies fit well inside the padding in these rows. The matched rational sweep, without that projection, confirms all classifications. Our finite 1,930-cell bound differs from the padded envelope by up to 2.19 × 10⁻⁶ and has the same 41 positive signs. It uses a 10¹⁶ lattice, an observed rounding correction, 10⁻¹⁰ integration allowance, an explicit cutoff check and a 10⁻¹² strict floor. Exact arithmetic certifies represented probabilities only. A second calculation allows additional labels. The simpler replacement of the later call by its original value plus TV retains just 40 default or 23 wide signs.
5. **Further results**. Shrinking both radii by the numerical allowances yields actual feasible examples of either sign for all 20 default residual comparisons. These use just the TV and curvature conditions. They are not necessarily feasible under fitted moments. At 2.50 atm the TV model alone cannot force the three positive signs, yet all three are positive on the normalized saved forward pairs. Native TV is a global error, so a small value can coexist with a large local peak-height error.
6. **Selection and interruption**. Path-level timeout counts do not imply the chosen state was directly interrupted. Nine selected peaks had a timed baseline. No selected candidate stage timed out. Two paths lack a qualifying peak. The 15 atm Chebyshev peak used a timed baseline while spline and RBF had no timed stage. Block membership follows a validated count pattern, with no original schedule to confirm each member. Reported fine replication hashes agree with the public paths. The claimed fresh copies themselves are absent. Only the 2.50 atm fine calculation was completed in the supplied study.
7. **Controls and substitution**. The full fixed-weight libraries were retrained. The 7-point population-only and multiplier pilots use different constraints or coverage. In the reported 120 s local restart, generator variation dropped 23.03%, the corner measure increased 76.01% and the leader shifted by −10 mK. The nominally validated local iterate cannot establish convergence. Pilot regional errors can exceed 60% in the high band and 700% at the maxon. Keep them in the working archive. New bounded refits on matched pressure grids distinguish retraining from downsampling. No original solution is imputed.
8. **Physical claim**. The early single-pressure interpretation is too strong if read as a transferable marker. The [Godfrin et al. heat-capacity equality](https://arxiv.org/pdf/2012.09067#page=30) uses a different weighting. Min-entropy reuses the largest target probability. Neither agreement calibrates global entropy, detector response or pressure prediction.

No headline count required a correction. The stronger conditions, the extra feasible examples and the separation of the four observables change what can be inferred from those counts.

## Replayed material

The external assessment PDF and its ZIP member agree. Digests identify the audited sources without redistributing them.

| Item | SHA-256 |
| --- | --- |
| Review ZIP | 46bb56107ebe197e7d8cce7150265d8a1024a188df7e24ea4207aca7903c8aa2 |
| Review PDF | 45bfdb755e1fc45249e076908d667646c1620e986822f8dcadce93e05602cd96 |
| Numerical script | 191641bf209dd41646ac520eb1dd43b62920f53a8f324590b0f1fc1d14f95f2d |
| Plot script | 8e102257bb49c9a02a62c20ac7d1e15f0e08869148315340f76fd639fa010112 |
