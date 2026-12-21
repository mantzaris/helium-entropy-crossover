# PRB | Internal review of spectral ordering

Start with [the article](../main.pdf), [supporting comparisons](../supplement.pdf) and the [evidence index](evidence.csv). The index covers 75 primary items, seven Phase 7 additions, 72 historical claims and 17 foundations, followed by the Phase 8 dual table, conclusions and literature checks. R and A are physical PDF pages under `studies/physics/phase6/report/`. A derivation number is the printed heading, often one less than the page. In these notes P3 through P6 refer to `studies/physics/phaseN/results/` with N replaced by the number. All table sizes, energies and signs below are from those records. Preserve the dates and hypotheses when moving material.

## Current quantitative evidence

Use [the SI correction report](../../../studies/phase10/prb/REPORT.md) and the P10-B rows in the ledger. In earlier references to P5 tables substitute [p5](../../../studies/phase10/prb/results/p5/), and for the calorimetric P6 tables use [fixed](../../../studies/phase10/prb/results/fixed/). Original papers and frozen records remain independently addressable at 35d975e. The old certificates are superseded for the SI case. Their residuals cannot certify the revised targets. The chronology of earlier checks below is retained for provenance.

## Questions likely to matter in review

**What is observable?** The marker is the equality of the best two occupied masses at the same full energy width. Optimization removes arbitrary bin origins. The selected [0,5] and [7,10] K bands isolate the acoustic and roton regions for these branches. Verify coverage, gap and direction of transfers before using them elsewhere. An acoustic density near the origin gives an optimized narrow mass of order w. A quadratic shell gives order √w because two inverse branches meet. A polygonal minimum can give a different power. Fig. 1 and Sec. II supply the interpretation. For a revision add the shell integral and the uniform log-ratio slope bound from A03 on A4. At zero blur the dimensionless acoustic maximizer solves 2(1−exp(−y)) = y, with positive solution 1.59362426. Its position need not coincide with equality of populations, normal density or partial heat. The last was discussed previously by Godfrin and colleagues.

**Does one crossing imply resolution-independent order?** The theorem in Appendix A compares two temperatures at a common response. The earlier high winner and later low winner are essential to the inequalities. Positivity and an increasing likelihood ratio transfer order through a Gaussian detector model. Replacing the kernel with a two-lobe translation can interchange 1 and 8 K lines. Recheck strictness for Laplace tails and do not apply a log-concavity proof to the skew mixture by assumption. At the opening pair the changes are +106.1750061 and +106.4859783 mK, rounded from P6 window_shifts.csv. Both roots rise. Their difference changes sign. Read R17 in this sense only. See A02 and A05 on A3 and A6. A revision could add a worked two-line failure alongside Fig. 5.

**Can an exact local ambiguity be identified with Fig. 1?** No. Theorem 2 and Appendix B use a smooth positive density on a regular arm, a finite measurement list, smooth active values, simple roots and slack. A shared mass constraint and finite heat moments remove only a finite span. The high window dominates the analytic Gaussian tails. The slowest Gaussian separates first after eliminating the sharp restriction and heat terms. Integrating the perturbed density preserves the exterior, then the inverse function theorem realizes all sufficiently small root displacements. A center tie can destroy the derivative. A specially chosen positive efficiency can lock the weighted crossing to one sampled heat value. See A07, A33 and A45 on A8, A34 and A46. Include the counterexample whenever stating the theorem. It supplies no attainable scale at the nominal data. Fig. 1 uses chords, nonzero thermal differences and relaxed allowances.

**Could a few bad readings explain the conflict?** Use the certificate below and Fig. 3. At the adopted widths neither isolated series incompatibility nor independent statistical rejections follow. Changing a shared calibration can move many readings at once. Uniform two-percent widths still fail. A model offset of −1, +1 and 0 mK by series fits the heat-only relaxation at 0.96805. These shifts lack an established experimental distribution. The thermometer discussion below .33 K is outside the sample. See A25–27 on A26–28, A40–44 on A41–45 and Tables II, S1–S3. If challenged, add the exact arithmetic control for the strongest triple. With Aᵢ = Tᵢ²Yᵢ and B the endpoint mean at inverse-temperature weight 2150848/5700087, even the favorable arithmetic condition requires (0.999A₂−B)/(0.02A₂+0.01B) > 1.23605. This allows separate path fractions from zero to .001. It uses the printed temperatures.

**What good is an artificial four-atom measure?** Its role is to match the universal lower bound over a relaxation containing all positive frozen branches. Any nominally fitting physical spectrum would also pass the relaxation. The converse fails. The zero atom and free normalization are allowed only for the heat calculation. No occupation crossover is computed for this measure. Fig. 6 and Appendix C use Corrected fixed/contact.json, contact_rows.csv and contact_cells.csv. A reviewer can request the signed functional from fixed/certificate.json and the rounded contact proposal from fixed/contact.json. In order 10, 21, 25, 26, 47, 49, 56, 60 the earlier signed integers were 102099375, −4671143128, 30346404088, −24974900955, 2653980945, −2787239464, 1086548752 and −377698260, divided by 10⁹. Their floor is 1.3780663032. The independent half-kelvin witness needs 1.37858893866. Only the separate replay weights at 1.37858885117 justify the older displayed ceiling 1.3785889. The refined dual fits contacts anew and shifts the last coefficient by −10⁻¹³. The tight bounds apply to fixed decimals, independently of whether the historical path correction is adequate.

**How much does selection matter?** Use Figs. 4–5 and S2–S3. The sharp parent fails under logistic blur. The uncontracted second parent exceeds one continuous ppm at about 1.000982 before contraction. The reversal parent also fails doubled width. The .2871977911 mixing coefficient was chosen after inspecting parent results. Corrected p5/crossed.csv contains 18 crossed settings and six additional completion checks. The 18 share both selection and inputs. Corrected fixed/limits.csv gives mixture heat cost 5.584782004834064, or 5.585 to the nearest thousandth. The shared energy cost is 3.3158421211682922. The sharp .499–.960 mK result uses the lower witness after cuts and an outer bound before cuts, with strict upper endpoint. It is specific to the indicated knot arrays and one-norm class. See A32–37 on A33–38 and A46–47 on A47–48. Offer the numerical controls and the effective-mass table below to a referee.

**How well were roots checked?** Direct sharp integration includes contacts, stationary centers and admissible atom limits. The earlier root search missed two one-sided contacts. The corrected composite values at 7.8125, 15.625 and 62.5 mK full width are .7217373, .7295636 and .7688157 K. Blurred roots use unbinned refinement. A short search at 10 mK left a two-root discrepancy of .0000371 mK. Expansion recovered +.139157944 mK. The Laplace replays gave −.01924094 and −.01925750 mK. Splitting at moving cusps gives −.01923820 mK. Keep the .000020 mK allowance. These are numerical checks. Extra tangencies in resolution are possible. See P5 root_checks.csv, fft_refinement.csv, sensitivity.csv, PHYS-P5_curved.csv, P6 cusp_check.csv, zero_bracket.csv and DISCREPANCIES.md in the Phase 6 physics directory. The [earlier compensated pair](reserve/PHYS-P3-F01.pdf) changes sign at 28.166 mK RMS. Panels C and F have 15.625 mK full width and F varies one assumption at a time. Do not use this as the mixture contact.

**What experiment could decide?** First distinguish shape from absolute consistency. At τ = .010 Å⁻¹, a bilateral contrast with a shared origin and hypothetical tolerance .2 mK leaves 4.757 mK on the (8,5) sampled one-ppm catalogue. The first tied optimal offset is .012 Å⁻¹. The best single point gives 7.133 mK. At 10 mK tolerance the contrast removes no spread. The selected mixture has a maximum tested contrast only about .154 mK. Distinguish fitting precision from response RMS. Estimate the full covariance of the three fitted energies and propagate momentum calibration, line shape and joint acceptance. The model intensity needs detailed balance, line strength, kinematic factors, background, multiphonon contributions and any treatment of overlapping windows. Reweighting an already convolved histogram by the central line strength generally fails. See Fig. 7, Fig. S4, A13, A38 and A48 on A14, A39 and A49. P3 instrument.csv is for the older pair. At zero background it gives loss-equivalent scales near 33 and 842 million events at 5 and 20 mK RMS. These are illustrative count requirements. Cross-calibrated matched-density heat around .50 and .75 K is the stronger test of the absolute obstruction.

**What did the pressure peak predict?** It hit 5 of 61 brackets and missed the moving exchange by a median absolute 190.1 mK. Prediction after fitting pressure alone is a different task. The changes upon adding a peak to that regression are mixed and below .25 mK. Only the fine 2.50 atm calculation is available as the supplied fine fit. Refining targets alone gives 0 of 61 hits in the smaller brackets and 192.6 mK median absolute discrepancy. A separate 15 atm solver control is a substitute. It cannot complete the missing survey. Min-entropy targets the tallest bin directly and is circular as independent validation. See S4, Figs. S5–S6, A16–22 on A17–23, A39 on A40 and A48 on A49. For a revision use paired origins, separately trained sector controls and all 122 deletion residuals in P6 folds.csv. The inverse generator question belongs to PRE.

## Independently verified addition · PHYS-P7-C01 and PHYS-P7-T5

Checked on 2026-12-20 UTC, December 19 locally. The author note proposed this finite covering argument. No source file or historical seal was modified.

1. Read P6 source_crosswalk.csv by increasing printed temperature. Confirm the indices are exactly 0 through 65 and keys 2, 3 and 4 give G, W and P, with 28, 10 and 28 rows. In failed_triples.csv take case=fixed and path=1. Compare the stored source order in every row against the crosswalk. Deduplicate the increasing triples (first, middle, last). There were 143 before and after deduplication. No violation was confined to one series.
2. Count participation independently, one increment per member. In index order the 66 counts are

~~~text
 0–10   1  2  2  2  2  2  2  2  9  9  1
11–21   1  2  1  3  1 25 28  1  5  2  4
22–32   2 10  2 35 25  2  5  2  4  2 34
33–43  36  3  6  3  4  3 10 14  8  3  3
44–54   3  8  2 10  6  4  2 15 15  3  4
55–65   5  4  3  5  3  4  2  2  2  2  2
~~~

3. The sum is 429. Row 33 meets 36, leaving 107. Verify membership of (0,8,9), (1,25,26), (12,17,19), (28,33,35), (36,40,41), (43,47,48) and (49,52,54). Their union has 21 indices. The other three failures (55,56,58), (55,56,60) and (58,59,60) avoid them all and have empty total intersection. At least nine indices are necessary. The set {9,17,25,33,40,47,52,55,58} meets every failure. Its exclusive hits in that order are 8, 24, 32, 30, 12, 9, 12, 1 and 1.
4. Before inspecting the supplied program, independently reparse printed page 1238 of the reprint (PDF page 23), recover the signed powers of ten and match all temperature and source keys. Use exact decimal products for the upper and lower boxes, 80-digit logarithms and integer weights. At scale 10⁶⁴ the allowed two-unit error per log gives total sign allowance 4(a+b), with a = Tᵢ(Tₖ−Tⱼ) and b = Tₖ(Tⱼ−Tᵢ) using integer nanokelvin temperatures. Compare (a+b) log Bⱼ⁻ − a log Bᵢ⁺ − b log Bₖ⁺ to that allowance. All 45,760 signs at each of path multipliers 0, 1 and 2 resolved. The smallest absolute normalized log margins were 4.23745, 3.77082 and 3.30403 times 10⁻⁵. Each failure set matched exactly.
5. Inspect the independent author's program, check the specified SHA-256, then repeat with its rational logarithm enclosures on the same reprint. Agreement across all three cases. The raw sign test and the graph calculation address different possible errors. Nine is a minimum hitting-set size for necessary inequalities. It cannot identify faulty measurements, prove sufficiency after deletion or exclude a correlated calibration shift. Keep every observation.

Input checksums in SHA-256, with external materials intentionally absent from both packages.

~~~text
e19f395e61b10497c718662bb179ea7a90287c13cbf9f6a89889175ffce104ff  P6 failed_triples.csv
9df51f87db4864bb501d3d2a1b17c4a93d0c9ef6323113822acb3f6c2e68304a  P6 source_crosswalk.csv
c3e03d88b803d36628587638be98e0f3af1e6613b15f81e04eedcc17f3d5442e  runs/phase5/sources/db
557c8f0c1051dae7806200647b34fff0543bc00dd5ad19304f16e0dcb8d53293  PRB_Phase6_Author_Review.pdf
d1392445e85b5890d63dd9c3b2e2b6f1871b184db9b81fc8a7fa65d247fa6c1e  prb_triple_check.py
~~~

## Numerical reserve for revisions

### Which constraints make the large splits disappear?

The original grid has 145 labels and 141 distinct spectra. These first two tables use P3 diameter.csv over 51 thermal nodes at full window width 15.625 mK, with no absolute-fit cut. Use [the older catalogue](reserve/PHYS-P3-F02.pdf) only to discuss the finite list and the original probe grid. Each column can choose another pair.

**PHYS-P6-T-R5-1 · R5, sampled heat only. Entries give maximal separation in mK.**

|RMS (mK)|1 ppm|10 ppm|100 ppm|1,000 ppm|10,000 ppm|
|---|---:|---:|---:|---:|---:|
|0|15.689|16.784|22.251|28.970|36.706|
|5|13.699|14.701|19.689|25.007|32.741|
|20|5.679|6.039|7.484|9.346|11.836|
|50|2.830|2.840|2.939|3.869|6.239|

A uses heat alone. B adds normal density, C instead adds a 0.00005 first-chord relative tolerance, D adds four flank energies at offsets ±.030 and ±.065 Å⁻¹ within .2 mK, E adds the gap within .2 mK, and F combines the additions. B uses the same ppm threshold for normal density. The earlier single-point grid had .01 Å⁻¹ spacing. Its 7.625 mK sharp optimum differs from the later aperture test.

**PHYS-P6-T-R6-1 · R6, sampled one-ppm comparison. Each entry is a maximum in mK.**

|RMS (mK)|A|B|C|D|E|F|
|---|---:|---:|---:|---:|---:|---:|
|0|15.689|14.605|15.689|9.582|13.058|1.912|
|5|13.699|12.728|13.699|7.196|11.718|2.014|
|20|5.679|4.785|5.679|2.064|4.725|0.687|
|50|2.830|1.802|2.830|0.634|2.830|0.431|

**Last-digit check.** The labelled R5 cells for (5 mK, 10 ppm), (20 mK, 1000 ppm) and (50 mK, 1000 ppm) read 14.702, 9.347 and 3.868. Both diameter.csv and the P3-F02 points give 14.701451265, 9.346464880 and 3.868533179 to the digits shown. The reserve rounds from those rows. This does not change the inference.

**PHYS-P6-T-A11-1 · A10 on A11, earlier continuous-temperature check at 92% amplitude.**

|RMS (mK)|Budget (ppm)|Intervals|Upper estimate (ppm)|Split (mK)|
|---|---:|---:|---:|---:|
|0|100|6254|97.05|20.918|
|0|1|62538|0.9720|14.626|
|50|100|6254|97.07|2.704|
|50|1|62538|0.9725|2.604|

P3 uniform.csv uses a second-derivative bound and quadrature remainder. Estimates are rounded upward in ppm. The tighter later upper estimate for the sharp 14.626 mK pair is .922401 ppm (P5 independent_thermal.csv). The [smooth control](reserve/PHYS-P3-F05.pdf) tests first-order response, the 92% reduction, correlated perturbations and a known bowl. Recovery of the synthetic quartic is conditional on the specified model.

### How large are the baseline errors?

The next two tables use P5 energy_residuals.csv, decimal_counts.csv and the parameter choices in `studies/physics/phase5/src/fit5.py`. At printed precision 55 and 18 residuals strictly exceed two and three widths, with eight and five equal. Binary comparisons yielding 59 and 20 treated ties differently. The common central knots are inherited.

**PHYS-P6-T-A24-1 · A23 on A24, signed residuals of the composite in listed energy widths.**

|Wave number (Å⁻¹)|Rows|Mean|RMS|Sum of squares|
|---|---:|---:|---:|---:|
|Through .300|76|-1.997|2.179|360.874|
|.302 to 2.098|880|0.000|0.000|0.000|
|From 2.100|54|-2.058|2.322|291.154|
|All|1010|-0.260|0.803|652.027|

**PHYS-P6-T-A25-1 · A24 on A25, prescribed quartic landmarks and joins.**

|Landmark|q₀ (Å⁻¹)|E₀ (μeV)|m∗/m₄|Fit offsets (Å⁻¹)|Join radii (Å⁻¹)|
|---|---:|---:|---:|---:|---:|
|Maxon|1.103|1191|−.545|[−.10,.17]|.065–.115|
|Roton|1.918|741.8|.141|[−.20,.30]|.100–.170|

The full-width test fixes the calibration. The shared convention reserves .5 μeV and .0025 fractional heat and fits one common offset in each modality. The locked control keeps those reserves unused. The relative gain control changes the energy error model. Sources are P5 benchmark_calibration.csv, root_free_fit.csv, family_obstructions.csv and shell_fit.csv. E and C denote required multiples of the corresponding widths.

**PHYS-P6-T-A29-1 · A28 on A29, original compensated pair under alternate calibrations.**

|Convention|Energy|Heat|
|---|---:|---:|
|Full, no fit|5.200|3.750|
|Reserved, locked|7.800|5.001|
|Common additive|7.300|4.667|
|Separate profiles|7.300|4.667|
|Relative energy, .001 reserved|11.267|4.667|

**PHYS-P6-T-R12-1 · R12, individual fits before optimizing any crossing.**

|One spectrum|Full E|Full C|Shared E|Shared C|
|---|---:|---:|---:|---:|
|Composite|5.200|3.748|7.300|4.664|
|Composite family joint|4.756|3.967|6.635|4.956|
|Smooth refit|2.115|4.437|3.316|5.582|
|Smooth family joint|2.241|4.207|3.535|5.276|

**PHYS-P6-T-A30-1 · A29 on A30, shared calibration. Floors and achieved values shown to nearest displayed precision.**

|Family|Energy floor|Heat floor|Achieved max|Active|
|---|---:|---:|---:|---:|
|native|6.634506|4.11011|6.634506|Energy|
|smooth|2.655276|5.07276|5.275949|Heat|
|shell|2.733889|5.53649|5.537387|Heat|

In the native family the energy obstruction at 2.112 Å⁻¹ meets the achieved maximum. For the smooth and shell cases there is still a gap. No confidence interpretation follows from the maxima or the sum of squared marginal residuals.

### What has actually been searched?

P5 allowances.csv groups by absolute energy and heat allowances. Spectra are counted before pair matching, distinct pairs after matching. The last three entries give maximal absolute shifts in mK. Reversals require a margin greater than .01 mK in both directions after one consistent labeling. An empty set has no measured diameter.

**PHYS-P6-T-A31-1 · A30 on A31, shared calibration, finite enumeration.**

|Family (E,C)|ppm|Spectra|Pairs|Reversals|Sharp|20 mK|50 mK|
|---|---:|---:|---:|---:|---:|---:|---:|
|native (7, ∞)|All|2|1|0|1.667|0.711|0.488|
|native (∞, 5)|All|141|9870|2983|36.706|11.836|6.239|
|native (7, 5)|100|2|0|0|—|—|—|
|native (8, 5)|1|141|453|144|15.689|5.679|2.830|
|native (8, 5)|10|141|1903|650|16.784|6.039|2.840|
|native (8, 5)|100|141|4437|1479|22.251|7.484|2.939|
|smooth (3.5, ∞)|All|135|9015|2723|25.767|14.631|6.282|
|smooth (3.5, 5.5)|All|6|15|4|14.687|7.790|2.809|
|smooth (3.5, 5.5)|100|6|1|0|6.369|5.159|2.809|
|smooth (4, 6)|1|141|2|0|0.026|0.008|0.001|
|smooth (4, 6)|10|141|130|62|5.739|5.036|2.531|
|smooth (4, 6)|100|141|2191|888|14.176|8.194|2.961|

P5 continuous_verified.csv gives 75 checked winners from 300 starts. Of 1,121 iterations 188 failed checks. The reversal objective maximizes the smaller of opposite signed separations at sharp and 50 mK, allowing a single exchange of labels. Re-evaluate after changing the budget, interpolation or amplitude. These sampled results are separate from the retained continuous-temperature examples.

**PHYS-P6-T-A32-1 · A31 on A32, one sampled ppm, independently optimized objectives in mK.**

|Family (E,C)|Sharp|5 mK|20 mK|50 mK|Reversal|
|---|---:|---:|---:|---:|---:|
|native (8, 5)|17.022|13.841|5.854|2.860|2.850|
|native (7, 5)|9.987|7.666|3.197|1.564|1.555|
|smooth (4, 6)|14.165|14.121|7.778|3.257|2.973|
|smooth (3.5, 5.5)|13.012|13.399|7.203|3.100|2.851|
|shell (3.5, 6)|0.499|0.515|0.293|0.123|0.118|

For the smooth (4,6) 20 mK cell the older table gives 7.779. The checked value for ID 130 is 7.778497916424598 mK and the P5-F03 points agree. This table rounds to 7.778. Coarse peak localization gave 7.775914266, superseded by the direct calculation. See P5 fft_refinement.csv. In the next table each row is the example minimizing the larger of E and C among the pooled achieved alternatives in P5 achieved_frontier.csv. Magnitude goals use sharp shifts. R denotes a reversal.

**PHYS-P6-T-A32-2 · A31 on A32, smallest achieved maximum allowance at up to 100 sampled ppm.**

|Goal (mK or R)|Energy|Heat|ppm|Sharp (mK)|50 mK shift|
|---|---:|---:|---:|---:|---:|
|1|3.6925|5.3833|36.585|-8.289|-0.788|
|5|3.6925|5.3833|36.585|-8.289|-0.788|
|10|3.3388|5.4422|99.951|18.788|1.067|
|20|3.4735|5.5839|38.854|20.221|-1.886|
|R|3.4174|5.5000|0.980|12.750|-0.783|

P5 benchmark_shape.csv and robust_shape.csv use the observed mask. The narrow quadratic half-span is .025 Å⁻¹. Core and broad quartics span ±.10 and [−.20,.30] Å⁻¹ around the fitted feature, intersected with coverage. The reported broad value .141(2) cannot enforce the local shape cap. The labels uniform and robust mean the earlier continuous one-ppm example and the selected mixture.

**PHYS-P6-T-A35-1 · A34 on A35, effective mass in units of the helium mass. Each cell lists plus / minus.**

|Pair|Quadratic .025|Core quartic|Broad quartic|
|---|---:|---:|---:|
|original|0.11787 / 0.17772|0.15529 / 0.12533|0.14130 / 0.14065|
|D1|0.13777 / 0.14602|0.14090 / 0.13665|0.14102 / 0.14093|
|uniform|0.12903 / 0.15732|0.13950 / 0.13799|0.14100 / 0.14095|
|robust|0.14059 / 0.14114|0.14106 / 0.14085|0.13916 / 0.13917|

### Which physical checks are sensitive to representation?

The following static check is from `studies/physics/results/thermo.csv`, base, .70 K. N is per m³, ρₙ in kg/m³, U in J/m³ and cᵥ in J/(m³ K). High denotes the sector from the sampled maxon. At 2.50 atm the moving spectrum instead has high fractions 4.065018% and 92.557847%.

**PHYS-P6-T-A2-2 · A01 on A2, frozen at 0.70 K.**

|atm or SVP|N / 10²⁴|ρₙ|U|cᵥ|High N (%)|High ρₙ (%)|
|---|---:|---:|---:|---:|---:|---:|
|2.50|5.450|0.03440|161.1|1259.6|4.094|92.607|
|SVP|6.747|0.03220|191.2|1394.5|3.002|88.725|
|12.50|3.642|0.09246|149.5|1635.1|16.653|98.783|
|20.00|3.360|0.16586|176.9|2218.4|31.749|99.565|

P3 reconstruction.csv compares energy recovery, including the analytic control. [Forecast comparison](reserve/PHYS-P3-F03.pdf) panels A and B compare the geometry-based and simple forecasts at matched responses. C and D address masked reconstruction. Seen pressures, masked energies and the test with the minimum deleted answer different questions. Better knot prediction did not guarantee better roots. The local quartic gave 29.26 mK worst clean-mask error.

**PHYS-P6-T-A13-1 · A12 on A13, median held-out energy RMSE in mK over eleven seen pressures.**

|Method|Every fifth|Center block|Flanks|Analytic|
|---|---:|---:|---:|---:|
|Linear|10.521|83.766|49.428|4.366|
|PCHIP|1.610|72.898|14.644|1.717|
|Limited cubic|0.966|68.142|5.541|1.282|
|Quadratic|2.872|30.067|14.040|2.063|
|Quartic|0.259|6.855|0.300|<0.001|
|Cubic|0.257|0.373|0.140|0.009|

P4 pressure_order.csv counts adjacent rises separately from all increasing pressure pairs. The 21-pressure grid excludes the 2.50 atm reference. Fixed origins are fractions of a bin.

**PHYS-P6-T-A21-1 · A20 on A21, ordering as pressure increases.**

|Centers or origin|Width (mK)|Rises on 22|Rises on 21|All inversions on 22|
|---|---:|---:|---:|---:|
|Sliding|7.8125|6|6|20|
|Sliding|15.625|0|0|0|
|Sliding|62.5|0|0|0|
|Fixed origin 0|15.625|5|4|6|
|Fixed origin 0.25|15.625|5|5|6|
|Fixed origin 0.5|15.625|5|4|5|
|Fixed origin 0.75|15.625|5|5|9|
|PCHIP|7.8125|6|6|10|
|PCHIP|15.625|1|1|1|
|PCHIP|62.5|0|0|0|
|Moving, dense|15.625|5|5|10|

P4 control_coverage.csv records retraining with sector weights fixed at different reference temperatures. [Population intervention](reserve/PHYS-P4-F03.pdf) uses the .95 Å⁻¹ split. Compare individually retrained libraries in B with the same reweighted targets in C. Within-sector shapes, constraints and coefficients also change. Panel D's fixed statistics give no independent calibration of the learned score.

**PHYS-P6-T-A22-1 · A21 on A22, separately trained RBF libraries at 2.50 atm.**

|Sector weights|Accepted / 201|Peak (K)|Local peaks|
|---|---:|---:|---:|
|From .60 K|193|0.62|2|
|From .70 K|199|0.85|3|
|From .80 K|200|0.51|6|
|Moving|193|0.71|6|

## Phase 8 scientific review

**Contribution and prior work.** [Feynman](https://doi.org/10.1103/PhysRev.94.262) gives the excitation picture. [Brooks and Donnelly](https://doi.org/10.1063/1.555549), particularly the effective and sharp excitation spectra in Sec. 3.1, and [Godfrin et al.](https://doi.org/10.1103/PhysRevB.103.104516), particularly Figs. 50–53, already calculate thermodynamic quantities from dispersion. Their comparisons motivate an absolute test. The distinctive questions here are how response changes the order for a fixed pair of separately optimized windows, which crossing vectors survive exact finite constraints, and whether any common nonnegative heat measure fits every adopted observation at once. The proof of the last result needs only the direct signed inequality and a positive witness. [Lasserre](https://doi.org/10.1007/s10107-006-0085-1) provides the generalized moment context. The polynomial hierarchy described there is not invoked. No priority claim is needed.

**What the detector sees.** The measured energy and inverse lifetime of rotons have distinct temperature dependences in [Fåk et al.](https://doi.org/10.1103/PhysRevLett.109.155305). Retain the frozen-branch qualification. [Van Hove](https://doi.org/10.1103/PhysRev.95.249) gives the correlation and scattering framework. Use [Berk, Eq. 38](https://pmc.ncbi.nlm.nih.gov/articles/PMC4927245/) under isotropy and the positive-neutron-loss convention of [Godfrin et al., pp. 4–5](https://arxiv.org/pdf/2012.09067v1). Multiplying the loss factor 1+n by exp(−u/T) gives n. Line strength and instrument factors remain. For a broadened line apply balance to the profile point by point. The gain-count illustration uses the earlier compensated pair. Figure S4C uses the gap and zero background. No observation time follows. The [Domenikos, Rogdakis and Koronaki paper](https://doi.org/10.1115/1.4054652) concerns thermodynamic behavior at the lambda transition. Its abstract was sufficient to assess scope. It is omitted because this work makes no quantitative claim about that transition.

**Provenance.** The [Leiden scan](https://www.ilorentz.org/history/proefschriften/sources/Wiebes_1969.pdf) confirms the Wiebes title, institution and year and contains the discussion of saturated liquid. [Donnelly and Barenghi](https://srd.nist.gov/jpcrdreprint/1.556028.pdf#page=23), Sec. 7, key 3 and Ref. 9 supply the link. The 66 values and their assigned widths come only from the compilation. No thesis observations were reduced afresh. The corrected Greywall fit at .70 K is a correlated comparator. The underlying corrected deposit, relative thermometry and cross-series covariance remain unverified. Keep the source terms, attribution and reuse review for printed tables, neutron inputs, the separately supplied pressure fits and derived results. The additional pressure survey has no independently confirmed public identifier.

**Reconstructing the bound.** Run the command in [the Phase 10 instructions](../../../studies/phase10/README.md) with the authenticated source. The 50-digit, half-even, 24-place SI model has lower and upper endpoints 1.37847146526388 and 1.37847146526399. Read the final eight coefficients and four atoms from Tables IV and V as printed. Never subtract the row-60 adjustment twice. The degree-12 check uses 1,626 leaves and a separate tail below −.3087. The adaptive quadratic proof uses 3,403 leaves. The seven disjoint triples and separate three-edge cluster still require nine readings. Removing them does not ensure feasibility.

**Scope of the four conclusions.** Follow PHYS-P8-Q1 through Q4. The sign bracket uses the same two dispersions. The theorem requires stable active values and free smooth directions, and its derivative argument fails for general detector weighting. The restricted diameter is conditional on a different finite-dimensional class. The common absolute costs in Eq. (4) include reserves. The heat-only enclosure in Eq. (C3) uses full adopted widths. A calibration shift is a sensitivity test. The prospective scan depends on the catalogue and the tolerance. Decide whether to discuss an instrument-specific forward model. That would require a measured joint response, background, line strengths and calibration covariance.

**Editing inventory.** Five of the 13 active vector graphics were regenerated for SI targets. Reserve graphics are historical. Three legacy title strips are clipped only in the supplement on P3-F04 and P4-F01–02. Table I now precedes Fig. 3 in the source. The new Table IV moves the old IV–VII to V–VIII. Its eight coefficients differ from the earlier separator in Fig. 6B. Fig. 6 accompanies the dual calculation. Fig. 7 is queued early for Appendix F so it precedes the bibliography. The S1 arithmetic subsection expands the existing checks. The four earlier rounding changes remain documented with reserve tables R5 and A32. To three decimals they give 14.701, 9.346, 3.869 and 7.778 mK. All 16 active tables and 16 reserve tables were compared with the records, including the distinction between a small nonzero quartic error and a printed zero. All 13 article and ten supplement pages were reviewed. No restricted source, prior draft or local audit script is required to compile the TeX.

## Bylines and editing checks

- George-Rafael Domenikos, Research Assistant Professor, Nanyang Technological University. [ORCID 0000-0002-1046-1068](https://orcid.org/0000-0002-1046-1068). Review email georgios.rd@ntu.edu.sg.
- Alexander V. Mantzaris, Associate Professor, University of Central Florida. [ORCID 0000-0002-0026-5725](https://orcid.org/0000-0002-0026-5725). Review email Alexander.Mantzaris@ucf.edu.
- The same byline and institutional addresses appear in the article and supplement. Decide correspondence and post-publication contacts, contributor roles and credit, other acknowledgments, funding, conflicts, disclosure of tools as applicable, and permissions for code, derived data and any future release.
- Checked the installed APS guide for REVTeX 4.2f (apsguide4-2, reprint, author and affiliation macros, and BibTeX), the [distribution](https://ctan.org/pkg/revtex) and both supplied example diffs. The live [PRE](https://journals.aps.org/pre/authors), [PRB](https://journals.aps.org/prb/authors), [REVTeX](https://journals.aps.org/revtex) and [supplemental guidance](https://journals.aps.org/authors/supplemental-material-instructions) pages were inaccessible to the research browser. Verify current deposit rules and prepare the supplemental deposit README at submission. Current one-column reprint settings are for editing.
- The main bibliography has one undated supplement entry with the publisher URL placeholder. BibTeX flags its absent year. No publication date was fabricated. Standard APS author-list and nameref label notices are benign. Both article and supplement compile using the local TeX files, BibTeX file and active figures alone. Source IDs in comments require no external input.

- Emmanouil D. Rogdakis appears third in both PRB documents. The supplied [ScienceDirect profile](https://www.sciencedirect.com/author/7006775471/emmanouil-d-rogdakis) supports the spelling and National Technical University of Athens. Confirm his preferred byline and institutional wording privately for this work. No email, ORCID, role or approval has been inferred.
