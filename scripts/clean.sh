#!/usr/bin/env bash
set -euo pipefail
base="$PWD"
dest="$base/runs/${1:-clean}"
test ! -e "$dest"
mkdir -p "$dest"/{local,runs}
git archive HEAD | tar -x -C "$dest"
git rev-parse HEAD > "$dest/runs/base_revision"
cp scripts/clean_check.py "$dest/scripts/"
# Supply the sealed assessment tables from a local run if they were not in the export.
for file in results/reserved_paths.csv; do
    if ! test -e "$dest/$file"; then cp "$file" "$dest/$file"; fi
done
cd "$dest"
ln -s "$base/.external" .external
/usr/bin/python3.12 -m venv .venv
export PATH="$PWD/.venv/bin:$PATH" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONPATH="$PWD/src" MPLBACKEND=Agg MPLCONFIGDIR="$PWD/local/mpl" TMPDIR="$PWD/local"
python -m pip install --disable-pip-version-check -q -r requirements.lock
g++ -O3 -std=c++17 -fPIC -shared src/helium_entropy/solve.cpp -o local/solver.so
python -m pytest -q
python -u scripts/clean_check.py
