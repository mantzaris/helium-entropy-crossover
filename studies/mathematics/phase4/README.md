# Inverse entropy under reconstruction error

**Physical Review E research record** · [Updated report](report/MATH_UPDATED_RESEARCH_REPORT.pdf) · [Technical appendix](report/MATH_UPDATED_TECHNICAL_APPENDIX.pdf) · [Claims](results/MATH-P4_claims.csv) · [Figures](figures/README.md) · [Reproduction](../../phase4_reproduction.md)

The general problem asks which rankings are invariant across functions that make given tables optimal. The new helium application asks a different, prior question. Can any common function in a normalized curvature class reproduce the observed pairwise decline? This comparison can fail before imposing moment or optimality constraints.

## Evidence map

| Question | Source | Numerical evidence |
| --- | --- | --- |
| What was known and fixed before the previous review? | [Protocol](configs/protocol.json) and [independence note](../../phase4_independent.md) | [Input hashes](configs/inputs.json) |
| What do target prefixes and TV balls force? | [Integer order](src/tv_order.py), [derivation](derivations/pressure.tex) | [Every prefix summary](results/majorization.csv), [all bounds](results/bounds.csv), [by representation, pressure, temperature and unique pair](results/bound_counts.csv) |
| Are opposite signs actually feasible? | [Inward and outward examples](src/envelope.py) | [Two-sided tests](results/two_sided.csv), [slack](results/slack.csv) |
| What does another calculation recover? | [Separate implementation](src/independent.py) and [join](src/crosscheck.py) | [Raw and cut comparisons](results/second_method.csv), [unbounded support](results/dimension_check.csv) |
| What is directly observed at 2.50 atm? | [Library reconstruction](src/fine.py) | [Actual pair orders](results/actual_forward_order.csv), [path errors](results/fine_audit.csv), [intervals](results/decomposition.csv), [phases](results/phases.csv), [normalizations](results/gauge_phases.csv) |
| Can the numerical choice move? | [Substitute solver](src/refit.py) | [Matched contrasts](results/refit_contrasts.csv), [coarse paths](results/refit_states.csv), [fine paths](results/dense_refit_states.csv), [coarse stops](results/refit_stages.csv), [fine stops](results/dense_refit_stages.csv) |

In the order tables P and t are integer hundredths of atm and K. The peak and next_t keys use the same temperature scale. TV is a probability fraction unless marked percent. The selected rows have selected = 1. The coarse selection excludes P = 250. A raw row refers to the regenerated target before truncation. A cut row drops probabilities below 10⁻¹³ and renormalizes. The later-minus-peak difference has no physical units. positive_area and negative_area are both nonnegative. The integer sign and the strict 10⁻¹² numerical threshold are recorded separately. A nonpositive outer result alone gives no witness.

The 23 original claims retain their identifiers and refer to the [earlier results](../phase3/results/). The added rows use Phase 4 paths. [Literature scope](literature/extension.md) credits the originating framework and known TV order results. [Figure placement](figures/use.csv) is an editorial recommendation. The complete reports include the earlier analytic, design and spin results. No manuscript has been prepared.
