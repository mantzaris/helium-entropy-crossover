# PRE | Findings that change how the evidence can be used

| Finding | Resolution and downstream effect |
|---|---|
| The earlier 72 reversals did not explain every spin equilibrium | Retain the number for two-table fits. Under all-table stationarity 40 become protected, leaving 32. Keep both scopes in [every row](results/spin_intervals.csv). The old spin figure is only a historical control. |
| The audit used second minus first | Convert its reversal maximum to the negative of the new lower endpoint before comparing. All 84 nontied LP brackets overlap the tight bounds within 10⁻¹⁰. The two permutations have exact zero contrasts. |
| A conic control missed feasibility tolerance | Case 26 with the negative all-table objective returned a 5.80115 × 10⁻⁸ residual. Repeating with orthogonal features gave 1.06832 × 10⁻¹². Both reduced-accuracy exits remain [visible](results/solver_retry.csv). The rational upper and lower tests establish the sign. |
| Reduced-accuracy proposals | Thirty-five all-table quadratic solves reported AlmostSolved. Strict blending at 10⁻⁷ followed by exact stationarity repair worked for all 336 proposals. The proof uses the resulting cumulative drops and dual prices. |
| The prior design argument assumed enough balance capacity | It needs that capacity after subdivision. The .3 midpoint example gives .045 versus the uncentered .06. Use the centered allocation theorem. In the 64-probe case zero-contrast gaps are worth measuring. |
| Earlier anchoring code supplied two more slopes | Retain ±8/125 with these readings. With evaluation alone the interval expands to ±32/499. The distinction affects interpretation of the information budget. |
| Two counts of 43 | The historical 43/101 uses all local peaks and the next step. The follow-up 43/61 uses one peak per path and all rivals. Only 41/61 fail against the next step. |
| Two separate witnesses at the 90 percent setting | At 12 atm spline a .00725 jump already suffices. The author's .00705 jump also passes. Compare like for like in [audit_paths.csv](results/audit_paths.csv). Both alternatives are recorded. |
| Possible separately can fail jointly | At nominal radii the 2 atm Chebyshev and 5 atm spline peaks conflict. The analogous 90 percent obstruction uses splines at 12 and 17 atm. A negative sign bound alone never supplies a witness. |
| Unavailable original coarse fits | No inference that an actual forward trajectory attains 17, or that all locations can be rationalized as optimal. Two paths lack a qualifying peak. Historical substitute fits move peaks and retain timeouts. |
| Negative controls | Keep count incompatibility, 25 failed historical solver attempts, the incomplete displacement bounds, and the 5/61 physical marker. The latter also has mixed calibration effects under pressure deletion. |

The numerical paper trail is in [verification](VERIFICATION.md). All changes apply to the new interpretation. The earlier decisions, archived studies and verification records remain intact.
