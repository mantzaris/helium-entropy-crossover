# Mathematics · What can maximizers tell us about entropy rankings?

Read the [findings](report/MATH_FINDINGS_REPORT.pdf) and [technical appendix](report/MATH_TECHNICAL_APPENDIX.pdf). The [proofs](derivations/proofs.tex), [claim register](results/MATH_claims.csv), [figures and coordinates](figures/README.md), [precedents](literature/novelty.csv), [status](STATUS.md) and [locked specification](configs/protocol.json) distinguish exact results from finite checks. The figures and reports require no private inputs once the checked tables are present.

## Run from the repository root

Use the pinned project environment plus [the solver lock](../requirements-cone.lock). The driver finds an optional extra package directory under the ignored run tree. For fresh installation follow the [shared setup](../README.md). Use one thread for BLAS.

```bash
python studies/mathematics/run.py audit
python studies/mathematics/run.py fixtures
python studies/mathematics/run.py freeze
python studies/mathematics/run.py all --resume
python -m pytest -q studies/mathematics/tests
python studies/mathematics/run.py verify
python studies/mathematics/run.py report
python studies/mathematics/run.py verify --reports
```

The audit and helium stages need authorized phase-one archives. The other numerical stages use synthetic inputs and inherited checksums. For a complete isolated replay, set the variable below before running the block above. Keep each study separate and leave the existing locks in place.

```bash
export HELIUM2_OUT="$PWD/runs/plan2/independent_math"
# Alternative subset after fixtures and lock verification
python studies/mathematics/run.py all --resume --synthetic-only
# Optional application after providing the local research inputs
python studies/mathematics/run.py all --resume --only helium
unset HELIUM2_OUT
```

Verification and reports expect a complete output. The full sequence includes audit and fixtures in that destination. Use a clean process per study. Read the code in order from [baseline](src/inverse_baseline.py) to [optimization](src/solver.py), [certificates](src/certificates.py), [synthetic experiments](src/synthetic.py), [diagnostics](src/supplement.py) and the [driver](src/program.py). The editable TeX [findings](report/src/findings.tex) and [appendix](report/src/technical.tex) include regenerated numbers. Gallery generation uses [graphics.py](src/graphics.py).

## Interpretation

A known fit, known values of its derivative at knots, and a fixed parametric entropy convey different information. The exact support calculation and common-winner test are the central results. Do not read the high fraction of unique decisions under supplied slopes as unconditional identifiability. A missing interval for a failed numerical solve carries no order information. Use the retry diagnostics and independent primal and dual residuals. The archive audit concerns a chosen curvature scale and a different historical generator family.
