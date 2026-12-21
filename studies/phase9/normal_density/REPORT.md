# C · What survives exact calorimetry?

**Recommendation — proceed with the mathematical physics article.** The strongest result is a sharp observation count for radial branch recovery with a quantitative stability distinction. The helium contrast anchors the question. A larger experimental claim would be unsupported. JLTP is suitable. If a specialist confirms the distinction from finite Markov moment theory, consider Physical Review Research for the combination of observation hierarchy, strict response sign, coalescence and matched-anchor limits. Theoretical generality alone does not justify a broad-letter claim.

## Logic of the inverse problem

In a bounded, temperature-independent, one-mode isotropic model a continuum heat curve supplies the radial energy measure. The normal density supplies the next even momentum measure after a known rescaling. Exact recovery from an open interval follows by analytic continuation and even moments. Neither proof estimates errors from six temperatures. The two observations distinguish a two-arm shell with exterior contributions known. At three changing inverse arms they do not suffice. Two observations plus one known arm of fixed orientation do. With m crossings, m successive radial moments suffice globally, and fewer allow smooth ambiguity in an unrestricted regular band. The signed polynomial proof tolerates topology changes across levels. DERIVATIONS.md details this result, its sharp single-level Hölder exponent and the limits of analytic continuation. Known finite Markov moment methods and inverse shears are close precedents. The distinctive physics is the observation hierarchy and its conditioning for thermal kernels.

The analytic control \(E=k[(k^2-4)^2+1.5]\) has two simple turning points. On 401 levels between 4 and 8 model units a cubic-endpoint bump changes the first inverse cube by up to 0.0005 and a monotone solver recovers the other two arms. Maximum arm movements are 0.001312, 0.000128 and 0.000031. Signed moment residuals are under 4.2e−15 and 2.5e−14, while the next moment differs by 0.0019424. The exact existence proof uses a sufficiently small compact perturbation. Sampled monotonicity of a particular finite realization is separate evidence. Orthogonal sign patterns with up to five coalescing boundaries test the sharpness construction. No subtraction of synthetic observations from the empirical composite is involved.

## Independent numerical checks

The composite contains 1,727 nodes through 3.6 Å⁻¹. Endpoint energies 12.04665 and 11.78323 K on the modified segment exceed 10.3 K. For s=0.01 the conservative cubic-coordinate derivative bound is 0.82470. At 0.70 K the undeformed model gives 1394.51 J m⁻³ K⁻¹ and 0.032203 kg m⁻³. Inverting K point by point on mapped quadrature intervals reproduces the pullback over all six pilot temperatures within 1.6e−15 relative on absolute quantities. Maximum relative pair heat discrepancy is 5.56e−16 or less. The equality for every temperature is exact by the energy-measure identity.

| T (K) | Change (ppm), s=0.001 | Change (ppm), s=0.01 |
|---|---:|---:|
|0.35|0.02350|0.23497|
|0.50|7.20376|72.02608|
|0.60|23.95316|239.49286|
|0.70|30.72465|307.19660|
|0.80|31.15215|311.47072|
|0.85|30.57955|305.74561|

Using integration by parts avoids cancellation for weak effects. The positive branch at s=0.01 peaks at 313.30 ppm on the scanned temperature grid and its linearization predicts 307.252 ppm at 0.70 K. Negative s gives −307.308 ppm there. Varying support changes the positive response from 46.29 ppm for 10.3–11.1 K to 335.91 ppm for 8.7–11.1 K. Changing bump power from 2 to 6 gives 357.18 down to 229.93 ppm. PCHIP and cubic interpolation give 307.191 and 307.189 ppm at the original amplitude. At s=0.1 the sufficient slope test fails for every interpolation. These rows are retained as uncertified, with no inference of actual folding.

**Unexpected result.** For 3 of 201 trial thresholds between 8.71 and 10.29 K the linear segment has four crossings. At 10.0293 K, for example, a small extra excursion occurs near 2.1 Å⁻¹. Counting just the two outermost roots was rejected. Every component contributes with the same sign. The two-arm solver is used only on 198 regular two-crossing levels and returns the inner endpoint within 5e−13 Å⁻¹. The physical acoustic arm outside the segment must still be accounted for.

## Constraints change the scale

At the 1,010 finite measured momenta the undeformed composite already misses 111 tabulated marginal widths by the specified comparison and has maximum normalized residual 5.20. The +0.01 deformation moves 155 sampled energies by over 1e−10 K, up to 23.75 mK or 1.462 widths, with 112 outside. The +0.001 case moves energies by up to 2.383 mK or 0.147 widths. Relative agreement and goodness of fit are different. Neither pair has been certified against experimental covariance or even all marginal bands.

Using all measured-site model energies inside the bump to divide it into 153 gaps enforces exact coincidence at those momenta. Scaling each bump by gap fraction or its square gives 2.88164 or 0.03872 ppm. Linear scaling permits severe added curvature. Sampling an added curvature cap of 10 K Å² along corresponding material points gives 5.410, 0.275 and 0.590 ppm for chord, PCHIP and cubic models. The dramatic spread is a warning about curvature at fitted knots. The cap is a scenario, and the chord diagnostic is one-sided within smooth pieces.

A separate rigorous inequality for coincident sites and bounded curvature of the **fixed-k difference** reduces the 0.70 K conditional bound from 14.43 to 2.389 ppm at 10 K Å², using energy-measure centering and the measured-site geometry plus segment endpoints. It uses 332 anchors with maximum gap 0.008 Å⁻¹, a floor of 8.7 K where curves differ, and normalization by the reference density. No fitted pair is presumed to satisfy that hypothesis.

Use the dispersion, response and branch panels in the main paper, and keep the restriction breakdown near the anchor discussion. A direct precision normal-density curve or branch-resolved neutron data test the finite family. For a three-arm band a third independent radial weight or a known arm is needed for the unrestricted inverse. The accessibility and calibration of such a weight are open. A second-sound conversion would need consistent thermodynamics and hydrodynamics. There is no claim of detectability, and every optimized energy window on the fixed pushforward remains identical.
