# Reproduce Phase 4

[Publication assessment](PHASE4_FINAL_ASSESSMENT.md) · [Mathematics](mathematics/phase4/README.md) · [Physics](physics/phase4/README.md) · [Comparison log](phase4_comparison.md) · [Verification record](phase4_verification.md)

Run commands from the checkout root. A standalone package can verify the supplied tables and rebuild all four documents. Regenerating private-input calculations additionally needs the authorized research checkout and local sources. All scratch trees are private and must be separate from the tracked studies.

## 1. Verify and rebuild offline

Use Python 3.12, NumPy 2.2.3, SciPy 1.15.2, pandas 2.2.3, Matplotlib 3.11.2 and pytest 9.2.0. Exact versions are in the root and study locks. Typesetting uses TeX Live 2023 with pdfTeX 1.40.25, BibTeX, Libertine, newtxmath, Source Sans Pro, microtype and the standard LaTeX tools. Poppler 26.05.0 supplies pdftotext, pdffonts and pdftoppm. Byte equality is for the recorded toolchain. Changes of package versions or fonts can change PDF metadata or layout.

```bash
# In the project, activate the existing environment. For an unpacked copy,
# use a Python environment with the versions above.
if test -f .venv/bin/activate; then . .venv/bin/activate; fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD/runs/plan2/cone:$PWD/src:$PWD/scripts:$PWD/studies"
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
base=$(mktemp -d)
export MPLCONFIGDIR="$base/mpl"
python studies/phase4_check.py
(cd studies && sha256sum --quiet -c phase4_independent.sha256)
for k in mathematics physics; do
  P4_ART="$base/render/$k/phase4" P4_TYPESET="$base/typeset" python studies/phase4_build.py "$k"
done
python studies/phase4_check.py --render "$base/render"
```

The checker validates the pre-comparison record, inherited gallery and results against the Phase 3 manifest, then the numerical decisions, legends, hashes, point counts, claim IDs, PDF text, embedded fonts and the immutable Phase 4 inventory. The runner never needs a reseal. Plots use the derived tables. The previous ten figure PDFs enter the combined reports unchanged. Their original paths must be retained. Optional P4_TABLES points to a fresh studies root containing regenerated results.

## 2. Local inputs for the numerical calculation

Use the reviewed project checkout including commits through Phase 4 on local main. Preserve the worktree and its historic locks. The inputs below are read-only.

* Keep the authorized pressure directory, ZIP and separate pressure brief together under `plan2/ExtraExperiments/`. The directory is `Helium-4_pressure_update`. Its SHA-256 list and the ZIP contents are checked before calculation. No embedded JavaScript is run.
* The earlier histogram viewer is the file `histogram_pressure_temperature.html` under the investigator's existing concepts directory. An alternate path may be supplied through HELIUM_VIEWER. The local release in `.external/rafael-helium` and sibling `.external/upstream.tar.gz` must match [601f6a6](https://github.com/RDomenikos/Generative-Entropy-Superfluid-Helium/tree/601f6a6472ff1352e9b9ebb0dae6ba6842c641d9). The upstream manifest and the viewer have recorded digests in `data/manifest.csv`. Keep these defaults for the original review.
* Keep the existing `results/identifiability.csv`, `studies/physics/results/pressure.csv`, the historical physics engine, the source package, project tests and the Phase 3 studies. The original coarse optimizer is not distributed. The matched substitute uses the project's C++ kernel and Python path optimizer. On the recorded machine a second compilation matched the existing shared object byte for byte.
* The optional earlier assessment package is external. Supply its private ZIP path through REVIEW_ZIP. The helper accepts only the audited hash. It creates a new external destination, keeps the archive members untouched, copies only the two inspected scripts to a second directory, runs both from the checkout using the active interpreter with bytecode disabled, then compares CSVs and plots. See the [inventory and adjudication](phase4_comparison.md).

## 3. Recompute and compare in an empty destination

After the environment setup above, these commands use the current project sources. Use a new scratch parent for each run. The helper refuses to overwrite a previous numerical tree. A three-worker replay typically takes about seven minutes on the recorded CPU.

```bash
python studies/phase3_check.py
python scripts/verify_sources.py
python scripts/verify_orders.py
mkdir -p local
if ! test -f local/solver.so; then
  g++ -O3 -std=c++17 -fPIC -shared src/helium_entropy/solve.cpp -o local/solver.so
fi
python -m pytest -q tests studies/mathematics/tests studies/physics/tests \
  studies/mathematics/phase3/tests studies/physics/phase3/tests \
  studies/mathematics/phase4/tests studies/physics/phase4/tests
python studies/phase4_review.py "$REVIEW_ZIP" "$base/prior"
python studies/phase4_run.py --dest "$base/calculation" --workers 3 --review "$base/prior"
python studies/phase4_check.py --numeric "$base/calculation/studies" --render "$base/render"
python studies/phase3_check.py
git diff --check
```

Without the private review ZIP, omit the review helper and run `python studies/phase4_run.py --dest "$base/calculation" --workers 3`. This compares 54 files and skips four post-review products, namely comparisons, dimension_check, downsampling and dense_fixed. Use the ordinary offline check in that case. The full numeric check expects 58. The separate earlier 54-line receipt also includes code and protocol files and covers a different set.

## 4. Numerical contract and cost

The two [PRE](mathematics/phase4/configs/protocol.json) and [PRB](physics/phase4/configs/protocol.json) protocols predate the main computations. Times, signs, native TV units and selection rules are defined there. Use adjacent grid positions, never adjacent available positions. A tie tolerance of 10⁻¹² applies to the highest local score, with strict comparisons to both neighbors. Test the native ratio in aligned 1/64 K bins, separate from 1/16 K overlapping fitting windows. Report signed errors as fitted minus physical, and trace differences as later minus peak.

The independent radial targets use order 12 and are checked at orders 24 and 48 and by direct adaptive integration. Relative population tolerance is 10⁻⁹, ratio tolerance 10⁻⁸ absolute or relative, numerical TV allowance 10⁻¹⁰ and the target agreement goal for alternate roots 0.01 mK. The trace calculation uses exact binary comparisons for prefixes, integer quantization on 10¹⁶ units with explicit TV correction and rational integration, with a strict positive floor 10⁻¹². The secondary calculation uses extended precision, exact ratios and reverse sweeps. See A16–A22 for the curvature, support and feasibility assumptions. Numerical agreement does not bound physical-model error.

The final replay took 393.75 seconds wall time and 965.51 CPU seconds with a maximum process RSS of 454,912 KiB. New plots and both integrated reports took 15.08 seconds for PRE and 14.95 seconds for PRB. The largest observed RSS among timed tasks was 557,284 KiB in the regression suite. GNU time reports a maximum for one process, not a simultaneous worker sum. [Measured runs](phase4_timings.csv) separate benchmarks, initial jobs, full replays and individual steps. Do not add nested timings to their parent rows.
