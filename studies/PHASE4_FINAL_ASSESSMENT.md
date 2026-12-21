# Phase 4 publication assessment

**19 December 2026 · Local research records · No manuscript or submission**

[PRE report](mathematics/phase4/report/MATH_UPDATED_RESEARCH_REPORT.pdf) · [PRE appendix](mathematics/phase4/report/MATH_UPDATED_TECHNICAL_APPENDIX.pdf) · [PRB report](physics/phase4/report/PHYSICS_UPDATED_RESEARCH_REPORT.pdf) · [PRB appendix](physics/phase4/report/PHYSICS_UPDATED_TECHNICAL_APPENDIX.pdf)

## Decision

**Physical Review E has the stronger case for development.** The general inverse problem now has a direct physical example where every member of a fixed class gives the opposite sign from the fitted change. Keep the analytic ambiguity, shared optimality, measurement design and spin ensemble as the main contribution. Give the helium example one focused section.

**Physical Review B remains viable as a conditional theoretical study.** Preserve the finite-precision calorimetry result and resolution-induced order reversal. The survey substantially weakens the use of a learned maximum as a transferable physical marker. The pressure calculations isolate an important effect of the observation rule. They do not validate the earlier forecast.

## What changed since Phase 3

| Earlier position | New evidence | Revised decision |
| --- | --- | --- |
| PRE could reverse some rankings analytically, while common optimality identifies a winner in 384 of 390 larger numerical systems. | Of 61 selected coarse score declines, 45 peak targets majorize their next target. Four of those 45 lose default protection after reconstruction uncertainty. | Retain feasibility and common optimality as separate questions. Use trace order without assuming any compatible common optimizer exists. |
| PRE had an adverse continuation example and a spin control. | The 41 protected comparisons cover 26 distinct pressure–temperature pairs at 20 pressures. Every remaining row admits both signs under just the two TV balls and curvature constraints. | Include one worked pressure and a direct check on the three 2.50 atm archived forward pairs. Give counts and inward witnesses in the appendix. A changing generator is permitted by the fit. |
| The archival score maximum was close to one definition of peak exchange at 2.50 atm. | All three normalized forward pairs must rise under the default and wide fixed classes. The raw decomposition assigns 78.60–99.24% of the rise and 100.57–108.08% of the fall to the changing rule. | Use the direct comparison as the strongest application. A signed accounting identity depends on normalization and cannot measure physical causation. |
| PRB had a 31.457 mK sharp separation at about 64 ppm heat-capacity agreement and a model-specific Gaussian reversal near 28.166 mK. | Native sliding roots decrease at all 21 adjacent steps in the frozen linear model. Aligned bins give five rises at each of four origins. At half width sliding gives six. Native PCHIP gives one. | Retain the calorimetric inverse result. Specify the width, center rule and representation with each crossing. The unique-temperature result gives no general pressure ordering. |
| Earlier transfer and adaptive-marker checks were unfavorable. | Only 5 of 61 peaks hit the target bracket, with median absolute error 190.1 mK. Even the nearest local peak hits on just 8 paths. The three forward exchanges lag the target by 36.1–48.9 mK. | Keep the unfavorable finding in the main conclusions. Do not equate an inferred score, calorimetric partition, population balance or bin exchange. |
| Matched original multi-pressure fine fits were unavailable. | The stated fine run stopped at .10 atm after the 2.50 atm reference. Our bounded substitute fits move the 15 atm maxima to .56, .47 and .47 K on the 10 mK grid. | The original .40 K agreement is a property of those fitted paths. It does not establish a pressure-invariant feature. The substitute is a sensitivity check. |

## Editorial placement

| Target | Main contribution | Technical appendix | Working archive |
| --- | --- | --- | --- |
| PRE | Inverse identification, sharp analytic examples and spin system. Add the 15 atm pair and direct 2.50 atm result. | Proof of the signed bound, extremizers and slope normalization, two-sided witnesses, raw and cut counts, sensitivities, signed components and gauge changes. | Per-stage solver traces, local restart, alternate anchors, top-shift tables and detailed pressure-by-pressure radii. |
| PRB | Heat-capacity ambiguity, response reversal, loss of transfer, brief pressure counterexample and instrument limits. | All four observables, pressure brackets, timing exclusions, origin and width, near-ties, local errors, population retraining and fixed-target controls. | Pilots with sparse coverage, order dependence, corner and derivative checks, numerical restarts and old forecast failures. |

The [overlap register](phase4_overlap.csv) assigns each primary result once. The inherited claims and references remain available. No evidence of priority, new neutron data or an experimental crossover is asserted.

## Why the new example is informative

At 15 atm two fitted paths have no timed stages. The Chebyshev baseline at .40 K used a validated time-limited iterate. All three fall by the next step. Even the weakest default fixed lower bound there is about 1.63 × 10⁻⁴, using the reported errors. The actual 2.50 atm arrays remove that dependence on reported radii. Their fixed lower bounds are approximately 2.56, 2.27 and 1.96 × 10⁻⁵ on the normalized stored states. Measuring a distribution can resolve a question that its global reconstruction error alone leaves open.

The supplied 21-pressure comparison, single-pressure paths and controls are due to George-Rafael Domenikos. Credit the [originating framework](https://arxiv.org/abs/2604.24802v1), the [archived helium computation](https://github.com/RDomenikos/Generative-Entropy-Superfluid-Helium/tree/601f6a6472ff1352e9b9ebb0dae6ba6842c641d9) and the [established approximate-majorization extremizers](https://doi.org/10.1088/1751-8121/aac87c). The independent calculations use the same processed inputs. No holdout was reopened as a new validation.

## Items needed from George-Rafael Domenikos

1. The exact eight source files in the [configuration hash comparison](physics/phase4/results/source_match.csv), including the run and stage drivers, input reader, block, model, path, variation and worker modules. Include the precise environment, HiGHS/SciPy versions, threads, tolerances and work order.
2. The configuration-matching filled energy tensor, pressure array and original finite mask. The time and wave-number arrays match the local release. The full energy and pressure arrays and original mask do not.
3. Per-pressure library projections, learned bases, scale conventions, endpoint continuation, anchor and feature definitions, support and window operators. Provide native targets before and after truncation, forward arrays, acceptance and support masks, plus moment and quality records for each state.
4. Baseline and candidate iterates, caps, warm starts, block membership, solver termination flags, stopping counters and saved validation residuals. For the fine repeat, include the fresh path files behind the recorded hashes and any resumed outputs separately from the stopped run.

Until those inputs are available, exact coarse refitting and direct coarse native TV verification remain open. The 2.50 atm saved paths, deterministic calculations, supplied summaries and earlier review can be assessed without them. No request was sent.

[Reproduction instructions](phase4_reproduction.md) · [Comparison and adjudication](phase4_comparison.md) · [Verification](phase4_verification.md)
