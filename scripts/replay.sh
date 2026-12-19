#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
root="$PWD"
src="${HELIUM_SOURCE_ROOT:-$HOME/Documents/Latex/RafaelDomenikosResearch}"
out="$root/runs/reference/$1"
mkdir "$out"
printf '%s\n' verify_release check inputs preflight populations audit > "$out/planned"
(
 cd .external/replay
 py="$root/.venv-up/bin/python"
 "$py" scripts/verify_release.py
 "$py" reproduce.py check
 "$py" reproduce.py inputs
 "$py" scripts/refit.py --method rbf --baselines saved --preflight
 "$py" reproduce.py populations
) > "$out/upstream.log" 2>&1 &
worker=$!
.venv/bin/python "${HELIUM_AUDIT:-$src/mynotes/Helium_merit_checks}/check_helium.py" "${HELIUM_VIEWER:-$src/concepts/histogram_pressure_temperature.html}" --terms .external/rafael-helium/occupation_combined_term_report/temperature_terms.csv --save "$out/recomputed.csv" > "$out/audit.log"
wait "$worker"
cat "$out/audit.log"
