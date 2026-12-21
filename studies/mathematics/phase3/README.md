# Identifying trace-entropy rankings

**Physical Review E research record** · 19 December 2026

[Integrated report](report/MATH_FINAL_RESEARCH_REPORT.pdf) · [Proofs and technical checks](report/MATH_FINAL_TECHNICAL_APPENDIX.pdf) · [Claim ledger](results/MATH-P3_claims.csv) · [Five figures](figures/README.md) · [Prior results and new arguments](literature/novelty.csv)

## What is identified

For each table the prescribed targets are its own feature means. One scalar generator must make all observed tables maximize entropy on their respective feasible sets. Its derivative is absolutely continuous, the two endpoint values are zero, total slope drop is one and the default curvature interval is [0.5, 1.5]. Remove structurally excluded cells and impose a normal inequality at any free zero. Report a possible top only when a single feasible generator supports it against all competitors. The proof, fixed-slope construction, residual curve and dual tests are in [A01–A12](derivations/proofs.tex).

The analytical result has two parts. Exact slope information still allows smooth opposite rankings. Under interior feasibility one can retain any required finite list of curvature moments on the way to an extremum using polynomial generators. Attainment can fail. In the axial spin example the control is regularized below a declared minimum probability. The inverse class contains a Shannon-equivalent trace on the observed region with the wider curvature limits, without claiming that Shannon has bounded curvature at zero.

## Reading the matched study

[Protocol](configs/protocol.json) was committed at 613f8ce. Historical systems and selected challenger identities were already known. A uses majorization, B the normalized curvature class, C adds optimality with latent slopes, D supplies all true slopes, E supplies intervals of radius 0.0001 and F relaxes C to a sup residual of 0.0001, or 0.003 for empirical counts. E is a centered uncertainty scenario. It contains the truth by construction. Zero-based candidate indices are used throughout.

* [Summary](results/summary.csv) and [all systems](results/regimes.csv) cover 120 small cases, 360 paths, 30 graphs and 300 count replays in each regime. A system rejected as infeasible is excluded from its ranking denominator. It is counted explicitly in the summary.
* [Comparisons](results/comparisons.csv) gives inner values and outer support bounds. [Joint margins](results/margins.csv) and [rank bounds](results/rank_bounds.csv) separate possible leadership from worst displacement. Of 3,818 compatible rows, 1,280 have matching displacement bounds. Ranking positions in separate pair tests cannot always be attained together.
* [Changes](results/changed.csv), [cone checks](results/conic_check.csv) and [actual challenger traces](results/challengers.json) distinguish the five large-cohort changes, one small change and the already ambiguous path 829038. All six large-system challengers remain feasible in the independent numerical tests. The two reduced-accuracy statuses remain visible.
* [Sampling](results/sample.csv), [spin comparisons](results/spin.csv), [one explicit pair](results/spin_example.json), [extra equilibria](results/additional_equilibria.csv) and [probe schedules](results/design.csv) test different kinds of information. Neither oracle slopes nor the engineering of an example are presented as direct measurements.
* The [rational check](src/exact.py) constructs witnesses and evaluates bounds using fractions. The [main optimizer](src/interior.py) uses sparse linear programs, inner polygons and corrected dual prices. The [independent cone check](src/validation.py) uses separate moment inequalities and reconstructs feasible blocks. Their numerical precision is distinct from an exact proof.

## Corrective record

Raw row sums deviated from unity by up to 2.91 × 10⁻¹². Normalizing rows for the majorization test resolved eight initially indeterminate margins. Other regimes kept the recorded knots. Normalization and rounding stress tests are separate. A slow duplicate HiGHS pass was stopped after 424 cached cases. The final interior-point method ran the complete 810-system cohort twice. Of 5,860 recorded optimization calls, 25 failed. Retain 107 open pair comparisons across the six settings. All final winner sets are decided to the stated computational criteria. Neither inclusion nor exclusion based on floating-point output should be labeled a formal certificate.

## Reproduction

From the checkout root, use Python 3.12 with the root requirements.lock and studies/requirements-cone.lock. The original environment uses the project virtual environment and the optional solver target runs/plan2/cone. Rendering also uses pdfLaTeX, BibTeX, Latin Modern, TeX Live and Poppler. Preserve the previous study inputs at baseline 4804d0f. The input checksum list includes this phase's protocol. The comparison reads every inherited input without changing it.

```bash
source .venv/bin/activate
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export PYTHONPATH="$PWD/studies:$PWD/src:$PWD/scripts:$PWD/runs/plan2/cone"
(cd studies/mathematics && sha256sum --quiet -c phase3/configs/inputs.sha256)
python studies/phase3_replay.py mathematics --replay
python -m pytest -q studies/mathematics/phase3/tests
P3_ART="$PWD/runs/phase3/replay/mathematics" python studies/phase3_build.py mathematics
python studies/phase3_check.py --replay --study mathematics
```

The replay writes under runs/phase3, with separate resumable task caches keyed by source and arguments. Use an empty replay location for a cold run. The default uses up to six CPU processes with one numerical-library thread each. PHASE3_WORKERS overrides the pool size. Results are deterministic in this environment. Different font or solver versions can change bytes.

To rebuild from derived results alone, run `python studies/phase3_build.py mathematics` from a working copy of the package. Use `--text` to reuse the supplied figures. Check an unmodified package with `python studies/phase3_check.py --study mathematics`. A numerical replay requires the full baseline and its locally available inputs.

Each figure directory contains the standalone explanation, vector PDF, 310 dpi PNG, points.csv and a SHA-256 receipt. [Figure decisions](figures/use.csv) give the regeneration command and proposed placement. [Search notes](literature/search.md) classify primary evidence and access limits. All result locators in the claim table are relative to this directory.
