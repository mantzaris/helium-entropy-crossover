# Reproduction

All checkout commands below run at the repository root. Use the local main history containing the Phase 5 commits. No network, credentials, registry service or GPU is needed once the identified inputs and software are present. All solver work is on CPU. Do not run Python with assertions disabled.

## Portable review

The archive contains only this study and selected earlier physics evidence. After unzipping, enter the directory containing `SHA256SUMS`. To check it without third-party Python packages run

```sh
sha256sum --quiet -c SHA256SUMS
python3 -B studies/physics/phase5/check.py
```

The checker verifies the Phase 5 manifest, freeze, claims, figure inputs, catalogue counts, signs, exact rational bound and derived evidence. The two PDF reports open directly. The earlier PDFs used as figure inputs are included. The archive intentionally excludes the measurement inputs and the audit ZIP.

## Numerical environment

The reference environment used CPython 3.12.3, NumPy 2.2.3, SciPy 1.15.2, pandas 2.2.3, Matplotlib 3.11.2 and pytest 9.2.0. Use the project's existing virtual environment. A matching environment can run the portable tests, with the one local data test skipped if the source inputs are absent. Poppler and a LaTeX distribution with pdfLaTeX, BibTeX, Libertine, newtxmath and Source Sans Pro are needed for the full build. The source extraction uses Poppler's layout mode. A different superscript mapping may require a reviewed parser change.

```sh
B=studies/physics/phase5
P=.venv/bin/python
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg P5_WORKERS=3
$P -m pytest -p no:cacheprovider -q "$B/tests"
```

## From authorized inputs

1. Verify the 18 digests in `configs/inputs.sha256`. The earlier public ancillary files, earlier results, source code and two earlier physics PDFs must be accessible at the pinned checkout paths. See [sources](literature/SOURCES.md).
2. Supply the [Donnelly and Barenghi NIST reprint](https://srd.nist.gov/jpcrdreprint/1.556028.pdf) locally at `runs/phase5/sources/db` or set `P5_DB` to its path. The extraction function checks the digest, endpoints, keys and an interior value. Published source inputs are never downloaded by the runner.
3. Choose a new directory name under `runs/phase5/`. The runner refuses to replace a previous run. It controls Python paths, working output, BLAS limits and scratch for each stage. The Phase 3 solver is imported by comparisons only after the independent calculation. The fixed audit freeze is checked separately.

```sh
sha256sum --quiet -c "$B/configs/inputs.sha256"
(cd "$B" && sha256sum --quiet -c configs/pre_audit.sha256)
$P "$B/run.py" runs/phase5/my_replay
```

The 16 stages write logs, timings and `tables/` then compare the regenerated set against the reference. Exact hashes are preferred. If CSV values differ, the fallback requires identical structure and numerical agreement within absolute 2e−9 and relative 1e−11. JSON must match bytewise. The comparison never overwrites a reference result. Recheck an existing run with `$P "$B/run.py" --compare runs/phase5/my_replay/tables`. A difference at an acceptance boundary requires review even within those tolerances.

The supplied audit is optional for the numerical results. For an authorized replay of that exact ZIP, use the already reviewed version matching the protocol digest. Set `AUDIT` to that local ZIP path. Use a fresh output directory. The command verifies both the ZIP and pre-audit freeze, copies only the dispersion script, and reads two comparison CSVs in memory. No other entry point is run.

```sh
P5_WORK=runs/phase5/my_audit_results $P "$B/src/replay5.py" "$AUDIT" runs/phase5/my_audit_script
```

## Rebuild the reports and all new figures

For an offline rendering use the packaged result tables. In the archive set P to a suitable Python executable. Optional `P5_TABLES` can instead point to the regenerated table directory. Use unused output paths. No historical file is rewritten.

```sh
export P5_ART=runs/phase5/my_render P5_TYPESET=runs/phase5/my_typeset
export MPLCONFIGDIR="$PWD/runs/phase5/my_mpl"
$P "$B/build.py"
diff -qr "$B/figures" "$P5_ART/figures"
cmp "$B/results/PHYS-P5_figures.csv" "$P5_ART/results/PHYS-P5_figures.csv"
for f in PRB_RESEARCH_REPORT PRB_TECHNICAL_APPENDIX
do
  cmp "$B/report/$f.pdf" "$P5_ART/report/$f.pdf"
done
```

The build checks TeX records, embedded fonts, text extraction and references. It renders every report page into the typesetting directory. In another font or TeX environment, inspect output and report any differences separately from numerical verification.

## Historical integrity and export

The following additional checks use the complete authorized checkout. The checks only read earlier records. The script for packaging reads committed files at HEAD and requires main with no tracked Phase 5 edits. It records the commit and checksum of each member inside the ZIP. Pass a new destination path.

```sh
export PYTHONPATH="$PWD/runs/plan2/cone:$PWD/src:$PWD/scripts:$PWD/studies"
$P studies/phase3_check.py
$P studies/phase4_check.py
$P scripts/verify_sources.py
$P -m pytest -p no:cacheprovider -q tests studies/physics/tests studies/physics/phase3/tests studies/physics/phase4/tests
$P -B "$B/check.py"
$P -B "$B/export.py" runs/phase5/my_package.zip
```

These are local reproduction commands. The unresolved private ancestor prevents publishing the local history.
