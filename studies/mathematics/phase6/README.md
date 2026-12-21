# PRE | Inference from maximizing probability tables

[Research report](report/PRE_RESEARCH_REPORT.pdf) · [Technical appendix](report/PRE_TECHNICAL_APPENDIX.pdf) · [One-page decision](DECISION.md) · [Joint index](../../phase6/README.md)

Which rankings do all compatible trace functions share? A four-cell example retains both signs after every knot slope is given. The spin ensemble shows the converse effect. Enforcing 87 observed equilibria protects 40 comparisons that two-table fits could reverse. A separate application checks only peak locations in independent reconstruction balls. It has a sharp joint maximum of 17 out of 61 at the stated radii. Access to the original coarse forward states remains unresolved.

## Reading order

1. Read pages 1–7 of the report for the inverse problem. Appendix A01–A12 contains the proof chain. A23–A26 supply signed spin certificates, the corrected exact probe design and the two anchor experiments.
2. For helium, read pages 8–10, then A16–A22 and A27–A29. Keep the three fine saved forward comparisons separate from the conditional coarse tests. The pressure marker and absolute calibration belong to PRB.
3. Use the [claim ledger](results/MATH-P6_claims.csv), [history](results/MATH-P6_history.csv) and [figures and tables](results/MATH-P6_figures_tables.csv) for placements. R and A followed by page numbers in the location field refer to physical pages of the report and appendix. The proof field uses section labels. Source paths in the figure index are relative to the mathematics study root.
4. Review [verification](VERIFICATION.md), [discrepancies](DISCREPANCIES.md), [proof assessment](PROOF_REVIEW.md), [references and access](literature/SOURCES.md), [design](configs/PRECHECK.md) and [reproduction](REPRODUCE.md).

## Decisive records

| Question | Source | Evidence |
|---|---|---|
| Exact intervals, winners and probes | [Rational reconstructions](src/exact6.py) | [Results](results/exact_review.json), [residuals](results/residual_curve.csv), [joint margins](results/joint_example.csv), [anchors](results/anchors.csv), [budgets](results/probe_optima.csv) |
| Spin order | [Proposals](src/spin6.py), [independent checker](src/spincheck.py), [controls](src/controls6.py) | [86 intervals](results/spin_intervals.csv), [certificates](results/spin_proof.json), [retry](results/solver_retry.csv) |
| Reconstruction | [Integer path tests](src/paths6.py) | [Selection](results/selection.csv), [local](results/next_pairs.csv), [saved forward](results/fine_pairs.csv), [all rivals](results/all_competitors.csv) |
| Joint feasibility | [Proof](derivations/checks.tex) | [Profiles](results/curvature.json), [path results](results/path_checks.csv), [weighted bounds](results/conflicts.csv), [sensitivity](results/sensitivity.csv) |
| Older and external checks | [Recount](src/summary6.py), [replay](src/auditM6.py) | [Synthetic grid](results/prior_counts.csv), [replay digests](results/audit_digest.csv), [comparison](results/audit_comparison.json) |

The [editable report](report/src/research.tex), [appendix](report/src/technical.tex), [proofs](derivations/proofs.tex), [pressure evidence](derivations/pressure.tex), [new derivations](derivations/checks.tex), [bibliography](report/src/library.bib) and [plots](src/figures6.py) generate the author record. The 12 figures are indexed at their original phase paths. The study is ready for a scoped draft after author review. No manuscript has been produced.
