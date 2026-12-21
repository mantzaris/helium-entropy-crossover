# Final checks before collaborative editing

The [display index](RESULTS.md) connects the five projects to the evidence. The [verification record](VERIFICATION.md) separates checks on published derived results from reconstruction using external sources. The Phase 10 [decisions](../phase10/DECISIONS.md) and [changes](../phase10/CHANGES.csv) still govern the corrected PRB, Physica A and earlier comparisons. PRE, PRB and Physica A retain their existing scientific content.

## Cryogenics | What transfers between pulses?

A fixed reference is useful for a specified pulse. The experiment below tests whether that calibration transfers as the starting temperature and pulse change. The recommendation and historical curves share observations. The grid gives sensitivity to model choices, with no sampling interpretation.

Use the 28, 10 and 28 adopted Greywall, Wiebes and Phillips rows and the recommended Donnelly–Barenghi curve. The [reader](../phase9/cryogenics/src/liquid.py) checks the reprint digest, page columns and units. Historical fits cover the common interval 0.366700–0.802361834 K. The nominal curve, the full-precision fixed site 0.7035892084751834 K, retrospective site 0.640 K and nominal moving designs are unchanged between fits. The second fixed site was selected using these histories. It has no holdout status.

For $F_i(T)=\int_{T_{\min}}^T C_i(s)\,ds$ and $I_i(q)=F_i^{-1}(F_i(a)+q)$, truth in simulation is $I_s(Q)$. The moving median is $I_0(Q/2)$. For two sites solve in heat coordinates

$$I_0(q)=[I_0(q/2)+I_0((q+Q)/2)]/2.$$

The terms on the right give the sites. This is a stationarity condition. With $r_i=C_s(z_i)(1+e_i)/C_0(z_i)$, use $I_0(Q/r_1)$ or $I_0(\min(q,Q/r_1)+\max(0,Q-r_1 q)/r_2)$. For each site the reading error takes both signs at 0.001, independently for two sites. Score the maximum absolute error over histories and signs in mK. The threshold is inclusive at 1 mK. Separately require every proposed site to lie within every actual historical pulse for in-pulse use. External calibration counts in the first test. No inversion, site or pulse required extrapolation. Invalid count was zero.

### Results

Each cell gives settings passing and worst absolute error in mK. The twelve initial settings use 0.40, 0.45 and 0.50 K with 1, 2, 5 and 10 mJ/mol. They form a subset of the 21 × 181 comparison.

| Fit | Fixed | Retrospective | Median | Two sites |
|---|---:|---:|---:|---:|
| Scaled PCHIP, 12 | 4 / 1.680 | 12 / 0.952 | 12 / 0.759 | 12 / 0.381 |
| Raw PCHIP, 12 | 7 / 1.608 | 9 / 1.099 | 12 / 0.853 | 12 / 0.369 |
| Log PCHIP, 12 | 4 / 1.718 | 12 / 0.907 | 12 / 0.733 | 12 / 0.400 |
| Scaled spline, 12 | 4 / 1.714 | 12 / 0.911 | 12 / 0.771 | 12 / 0.413 |
| Linear, 12 | 5 / 1.863 | 6 / 1.420 | 9 / 1.413 | 11 / 1.114 |
| Scaled PCHIP, 3801 | 1947 / 1.721 | 3801 / 0.952 | 3801 / 0.783 | 3801 / 0.487 |
| Raw PCHIP, 3801 | 2170 / 1.641 | 3360 / 1.099 | 3801 / 0.853 | 3801 / 0.540 |
| Log PCHIP, 3801 | 1859 / 1.760 | 3801 / 0.912 | 3801 / 0.778 | 3801 / 0.488 |
| Scaled spline, 3801 | 1875 / 1.757 | 3801 / 0.911 | 3801 / 0.773 | 3801 / 0.503 |
| Linear, 3801 | 2298 / 1.877 | 2539 / 1.499 | 2529 / 1.781 | 3663 / 1.679 |

Scaled fits interpolate $C/T^3$, the log fit uses $\log C$, and the raw cubic and linear fits use $C$. All moving sites were reachable. The 0.640 K result for the primary fit drops to 3068 accessible passes, including only six of the initial twelve. Raw PCHIP gives 2627 accessible passes there. A threshold comparison that ignores reachability can select an impractical fixed reference. Even the two-site rule misses at every sampled starting temperature somewhere under the linear fit. The worst such case occurs at 0.400 K and 7.20 mJ/mol. [Figure S3](../../papers/Cryogenics/figures/sensitivity.pdf) locates the disconnected regions. Minimizing integrated loss for fixed limits supplies no general theorem for inverse endpoint loss. Retain the independent blinded test, calibration and heat-budget requirements of the [technical note](../../papers/Cryogenics/main.pdf).

[Settings](results/settings.csv) contains one row per fit and grid point with four losses and four in-pulse flags. [Geometry](results/geometry.csv) gives the common design, [summary](results/pulses.csv) the reachability, worst cases and numerical checks. The independent calculation in [pulses.py](pulses.py) uses knot-split Gaussian quadrature, safeguarded Newton inversion and a secant solve for the first cell's heat. The alternate route uses cumulative Simpson integration, monotone cubic inversion and temperature bisection. Both checked all historical targets and all 30 predictions per setting and fit. Changing Gauss order from 8 to 16 changed endpoints by at most $3.49\times10^{-11}$ mK. The 20,001 and 100,001 node meshes differed from order 16 by less than $1.88\times10^{-7}$ and $8.78\times10^{-9}$ mK respectively. Linear knots explain the small final-digit discrepancies with the [review output](results/review.txt). Classifications and reachability agree throughout. The earlier 36 overlapping protocol maxima and 1086 sweep values agree within $10^{-7}$ mK.

## JLTP | An independent route to sharpness

At one energy let $x$ be squared radius in cutoff units. Set $c=1-2h$, $x=c+hu$, and let $s$ take alternating signs in $m$ pieces of $-1<u<1$, ending positive and vanishing outside. The raw errors are $M_j=\int s\,x^{j+1/2}\,dx/2$. Enforce $M_j+M_{j+1}=0$ for $0\le j<m-1$. The errors then have equal magnitude. In the centered basis these equations become

$$\int_{-1}^1 s(u)u^j(1+c+hu)\sqrt{c+hu}\,du/2=0.$$

The change of basis is triangular and invertible for $h>0$. It avoids solving the increasingly ill-conditioned raw Vandermonde system. At $h=0$ the sign of $U_{m-1}$ annihilates the lower powers. The root Jacobian has columns proportional to the powers of distinct roots, giving a local ordered continuation. The classical monic minimum itself is reviewed in [Foucart and Lasserre](https://doi.org/10.1007/s40315-019-00285-w), Computational Methods and Function Theory **19**, 625–641 (2019), [preprint](https://arxiv.org/abs/1903.04335). The radial compression and single-level saturation argument are separate.

Put $d=m-1$. Testing against $(x-c)^d$ gives $(1+c)^d M_d$ by alternation. After division by $h^m$ the integral tends to $\tfrac12\int_{-1}^{1}u^d\operatorname{sgn}(U_d)\,du=2^{-d}$. Consequently $\delta/h^m\to4^{-d}$ for $\delta=\max_j|M_j|$, while $w/h\to1$ with $w=((1-h)^{3/2}-(1-3h)^{3/2})/3$. This recovers the same limiting constant as Appendix A. For $m=1$ equality holds directly.

[The solver](sharp.py) uses a centered Taylor primitive through degree 64 at 145 decimal digits. Since $h/c\le1/98$, a geometric bound on the remaining binomial series makes the omitted weight smaller than $10^{-126}$. It writes 124 significant digits per interior boundary. A 180-digit check takes signed differences of raw primitives $x^{j+3/2}/(2j+3)$ on those saved intervals. Every gap is positive, and the largest adjacent residual divided by $\delta$ is below $2.8\times10^{-70}$. All 36 ratios agree with the review to its printed precision. All 14 overlaps agree with Phase 10. For $m=12$, $h=0.0001$ the ratio is 0.99780224546123916657. See [roots and ratios](results/sharp.csv) and [reviewer table](../../papers/JLTP/review/reserve/ADJACENT.md). The numerical extension remains in reserve. The analytical limit proves sharpness.

Fig. 5b uses the older fixed-center exponent example. The main text now distinguishes it from the limiting constant construction and specifies the required higher weights on the exceptional four-boundary intervals. No bound here translates measurement noise directly to errors in recovered moments.
