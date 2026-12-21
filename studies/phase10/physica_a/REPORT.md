# What the two-band description predicts

**Result.** The order proof survives. The prediction claim narrows. Variation in effective band sizes provides a conditional mechanism. Neighboring optima are better numerical predictors for the archived pressure labels. Both observations can hold because the estimators condition on different information.

## Which endpoint is controlled?

For a warmer-minus-colder ramp $R(z)=\Delta\sum p(z+\log p)_+$ the integral against $r^2 e^{-rz}$ equals $\Delta M_{1+r}$. With a positive-then-negative sign pattern, increasing r from a strictly positive comparison keeps it positive by exponential tilting around the change point. At Shannon order use $\Delta M'_1=-\Delta H_1$. This proves the finite-order conclusion. A strict warmer win at infinity would imply a smaller maximum mass and ultimately smaller power sum, an impossibility. A tie is allowed.

For weights $(8,8,1,1,1,1)/20$ and $(8,6,6,0,0,0)/20$ the ramp has slopes 0, .4, −.2 and 0 with breakpoints log(5/2), log(10/3), log 20. The unique downward zero is log(160/27), and the terminal value is negative since $8^2<6^3$. The cubic difference is 84/8000 = .0105 but the largest masses tie. See the regression in [compare.py](src/compare.py). The strict tail proof in the article uses a stronger, directly checked inequality.

## Proof replay and independent checks

[Manifest](results/inputs.csv) lists full-file and native slice digests, dimensions fixed by the verifier, switch counts, terminal thresholds and the relative separation in maximal probabilities. At the repository root run

~~~sh
.venv/bin/python -B studies/phase10/physica_a/src/verify_arrays.py runs/phase4/private
~~~

The two verifier files and the inputs and certificate CSVs can also be taken out of the checkout, retaining their relative directories and supplying the authorized array directory. Use Python with assertions and NumPy. The integer proof engine is an unchanged copy of Phase 9 certify.py. Each pressure uses rows 25 through 110 inclusive, 1,930 slots, nonnegative finite binary64 weights with a positive exact sum. Drop zero weights, form integer numerators and divide by their exact sum. The tangent/chord test follows convexity of the log sum. A tangent rooted at one with equality on the left and strict inequality at the right has strictly larger derivative than the other function at one. The two-candidate derivative bound forces strict orientation. Adjacent endpoint winners agree. Every dyadic leaf, including the unbounded leaf, is reproduced. The tail follows from $m_i^a\le M_a(i)\le m_i^{a-1}$ and the strict log inequality at its left endpoint. There are 1,690 leaves, 323 two-way switches and 22 strict tails. No endpoint tie was rounded into a decision.

Independent checks reconstruct 902 grid winners with logarithmic summation, compare Shannon and infinite winners at both ends, verify each reported crossing is inside the corresponding leaf, and check the tail by exact rational mass powers or the lower log bound $2(q-m)/(q+m)$ for a competitor q above m. [Ten checks](results/switch_checks.csv) recompute both power sums with 55-digit arithmetic at ±1e−8 from the estimated switch. The signs agree. Those are numerical checks. The integer enclosures cover the orders in between. The 60 reconstructed settings at 2.50 atm have seven sampled orders each and no such all-order conclusion. External readers can check the analytic endpoint case and the [pressure comparisons](results/predictions.csv). Without the supplied private arrays they cannot verify the spectral input, conditional shapes or exact switches.

## Matched comparison

Use 448 low bins and the remaining high bins, split at 7 K. For each target take its actual high-mass schedule, freeze its conditional shapes at .80 K and maximize the resulting entropy on the same grid. Truth and approximated peaks are unique. The 410 odd-label cases are compared with the same 12 training pressures at every order, including infinity. Fit the mean-centered line, interpolate only within the training hull and take the usual midpoint median. In a second split remove 7–13 atm inclusive, refit all models using 15 labels and predict 287 cases. See [summary](results/summary.csv), [by label](results/by_atm.csv), [by order](results/by_order.csv) and [Fig. 2](figures/pressure.pdf). Wins compare means at one pressure across 41 orders.

| Method | Odd mean | Median | Maximum | Beats two bands / 10 | Block mean |
|---|---:|---:|---:|---:|---:|
| .80 K |116.29|120|230|0|118.89|
| Training median |55.32|55|160|3|47.91|
| Two bands |26.98|30|90|—|22.93|
| OLS |9.54|7.67|51.72|10|15.32|
| Linear interpolation |9.23|10|53.33|10|7.65|
| Nearest grid, rational |9.24|10|50|10|7.53|
| Nearest grid, binary64 |9.22|10|50|10|7.53|

All errors in mK. The author's 9.219512 uses binary64 interpolation followed by decimal rounding. Exact hundredths with ties to even change three predictions, giving 9.243902. Use unrounded interpolation for the main comparison. Interpolation also wins at all seven pressures in the block. No inference from 410 independent trials or blind extrapolation is warranted. Disclose private input access, agree the byline and check the journal's submission requirements before submission.
