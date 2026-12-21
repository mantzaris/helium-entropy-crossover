# B · A calibration decision for subkelvin liquid helium

**Recommendation — revise for a Cryogenics technical note.** The result worth retaining is the heat-weighted placement rule, its conditional error budget and its failure under uncertain reference readings. No experiment validates the resulting device performance. A full engineering article needs an independently calibrated pulse and an apparatus balance.

## Data and reproduction

The input is the adopted saturation table, printed p. 1238, columns keyed 2/3/4. Independent layout extraction with decimals gives 28/10/28 readings on the restricted interval. Negative powers 1, 2 and 3 occur 4, 37 and 25 times. The PDF glyph map represents a negative exponent with a 2 after E, positive with a 1. Physical units are J mol⁻¹ K⁻¹. Only aggregated outputs are shipped. Scale differences, conversions from the original experiments and the unresolved corrected deposit are described in LITERATURE.md.

The fresh integral from 0.40 to 0.80 K is 10.847233, 11.232669 and 11.064979 mJ/mol from Greywall, Wiebes and Phillips. Split Gauss and polynomial primitives agree within 4e−15 mJ/mol. The 3.5533% span is sensitive to the axis. Rebuilding the scaled interpolant after (−1,+1,0) or the opposite mK shifts gives 1.9685% and 5.1624%. Transforming a fixed continuous curve instead gives 1.9687% and 5.1622%. Neither exercise diagnoses a laboratory. At ±2 mK opposing offsets one sign almost erases the pulse spread (0.684 mK) and the other enlarges it to 8.183 mK. The sign and size are assumed. Shared ±1 mK shifts leave the 4.434 mK difference within 0.003 mK of its starting value.

## Operating decision

One mole receives a reversible 10 mJ from 0.400 K while following saturation. The liquid term alone predicts 790.108, 785.674 and 787.688 mK. The compilation spline gives 789.038 mK. A ±1 mK tolerance corresponds conservatively to 80.825–81.796 μJ over the historical sources or about 0.81% of the pulse. The temperature-axis offset that alone shifts the endpoint up by 1 mK is about 1.065–1.068 mK. An ideal 0.1% heat gain error costs about 0.12 mK. An illustrative 0.1% thermometer gain about 0.6 K costs 0.20 mK with the differential and about 0.08 mK if only the abscissa is moved. A quadratic term 0.025 K⁻¹ costs 0.80–0.84 mK. Coherent capacity changes of the compiled 1%, 2%, 1% give individual shifts of roughly 1.2, 2.4 and 1.2 mK. These cases are correlated within source. They must not be summed as independent Gaussian errors.

| Interval (K) | Q range (mJ/mol) | Final span for Greywall pulse (mK) | DB heat-median site (K) | Positive offset limit for Greywall (mK) |
|---|---:|---:|---:|---:|
| 0.40–0.80 | 10.8472–11.2327 | 4.304 | 0.7147 | 1.059 |
| 0.45–0.55 | 0.9919–1.0332 | 2.999 | 0.5077 | 2.124 |
| 0.65–0.75 | 4.0134–4.1693 | 2.594 | 0.7098 | 1.811 |
| 0.70–0.80 | 6.0511–6.2399 | 2.089 | 0.7601 | 1.768 |

At 0.40–0.80 K the three entropy increments are 16.1969, 16.7831, 16.5160 mJ mol⁻¹ K⁻¹. Add 0.040680 mJ/mol to each heat for the approximate enthalpy change with fixed molar volume in the pressure integral. The frozen single-branch constant-volume model gives 10.73775 mJ/mol. Adding only the local saturation correction gives 10.74023 mJ/mol as a path sensitivity, without repairing missing interactions or constructing an equation of state. The compilation recommends 10.93992 mJ/mol using its log10 spline with the original knots. Reported precision here is for replay.

## Discrepancy requiring author action

The constant 12.244 printed on p. 1268 gives numerical cgs pressure. Converting dyn/cm² to Pa multiplies by 0.1. The SI ideal-gas prefactor has log 9.94163 compared with 12.244−log 10 = 9.94141. The converted approximation at 0.80 K gives 1.47512 Pa, matching Table 17.3, whereas unconverted it gives 14.7512. The largest relative discrepancy at the five tabulated 0.65–0.85 K checks is 0.02793%. With the older modulus and volume approximations, the maximum local correction across the 66 readings changes from 270.23 to 264.63 ppm and the largest row change is 19.51 ppm. A floating log-convexity screen for zero, nominal and doubled path corrections finds the same 143 failing triples in each case. No earlier file was edited. Before submission separately reissue affected PRB evaluations and rigorous certificates, including continuous and discrete bounds as applicable. The old certificate remains about its recorded input problem. This sensitivity check cannot retarget it.

## Calibration and attempts to explain the result away

Excluding raw linear interpolation, the smooth methods give 3.543–3.599%. Linear gives 4.664%. Thinning in alternate phases gives 3.532–3.571%. Resampling fitted curves every 20 or 50 mK gives 3.550% and 3.532%. These tests cannot recover missing structure between readings. Deleting the central 0.645–0.705 K block moves the Wiebes prediction by −0.700 mK and changes its local heat by 1.68%. A single fitted translation of +4.569 mK for Wiebes and +2.563 mK for Phillips forces agreement on the full interval against Greywall. On disjoint-from-each-other shorter checks inside that interval, residuals reach 1.195% or 0.880 mK. The tuning uses overlapping data. This demonstrates fragility and supplies no evidence for the offsets.

For each held series the mean of the other two supplies a nominal curve. Obtain one or two hypothetical point ratios from the withheld interpolant and predict its final temperature. Maximum errors are 3.425 mK uncorrected, 1.082 at the midpoint, 1.204 near the hot end, 0.258 at the heat median, 0.526 at the quartiles and 0.174 for two stationary sites. At 0.1% relative site errors the median and two-site maxima become 0.380 and 0.296 mK. At 1% they become 1.470 and 1.390 mK. At a shared site displacement of ±1 mK they reach 1.225 and 1.109 mK. These are simulated reference readings from the held-out curves, not new data. The held-out endpoints remain unused in selecting the sites.

The compilation-based nominal pulse places one site at 0.70359 K or two at 0.57998 and 0.74099 K. With absolute ratio error 0.001 and unity readings the conditional slope limits for ±1 mK are 0.09455 and 0.17601 K⁻¹. A real experiment should bound the residual slope independently and allocate a combined budget to other loads. Synthetic Lipschitz alternatives attain the predicted heat bound. A separate nonlinear thermometer recovery changes the uncorrected −1.465 mK error to −0.303 mK after changing the axis alone and below 0.000001 mK after correcting the differential too. Adding a deterministic oscillation at 0.1% amplitude gives −0.00249 mK.

Use liquid, pulse and design as primary figures. Retain the transfer plot and all adverse cases. The next scientific step is an actual referenced heat increment near 0.704 K, a second shape check and a blinded end-to-end pulse with measured addenda, heat leak, pressure path and mass balance.
