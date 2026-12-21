#!/usr/bin/env bash
# Read-only historical suites. Run from the authorized checkout root.
set -euo pipefail
test -x .venv/bin/python
export PATH="$PWD/.venv/bin:$PATH"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p runs/phase6
scratch=$(mktemp -d "$PWD/runs/phase6/regress-XXXXXXXX")
export MPLCONFIGDIR="$scratch/mpl" TMPDIR="$scratch"
export PYTHONPATH="$PWD/runs/plan2/cone:$PWD/src:$PWD/scripts:$PWD/studies"
python -c "import clarabel; print(clarabel.__version__)"
python studies/phase3_check.py
python studies/phase4_check.py
python studies/physics/phase5/check.py
python scripts/verify_sources.py
python scripts/verify_orders.py
python -m pytest -p no:cacheprovider -q tests studies/mathematics/tests studies/physics/tests studies/mathematics/phase3/tests studies/physics/phase3/tests studies/mathematics/phase4/tests studies/physics/phase4/tests
python -m pytest -p no:cacheprovider -q studies/physics/phase5/tests
