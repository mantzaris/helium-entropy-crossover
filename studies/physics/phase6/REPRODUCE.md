# PRB reproduction

Run in the repository or extracted package root with assertions enabled. Use the project interpreter, or substitute an equivalent Python from the [recorded environment](../../phase6/DESIGN.md). The archived audit and experimental spectra are never needed for the portable check.

~~~sh
python -B studies/phase6/verify.py PRB --rebuild
~~~

This verifies the saved checksums, tests the integer and continuum certificates against the derived coefficients, checks receipt identities and signs, regenerates indices and rebuilds figures and both reports in a temporary directory. Omit --rebuild for a lighter check. Requires NumPy, SciPy, pandas, Matplotlib, mpmath, pytest and Poppler. A byte-identical rebuild requires matching fonts and TeX Live including Libertine, newtx, Source Sans Pro, microtype, hyperref and BibTeX. Historical figure folders and claim ledgers reside beside this study in both layouts. No write to an earlier phase is required.

For source-level verification set AUDIT to the authorized path to Helium_PRB_phase5_review.zip, then run in the full checkout.

~~~sh
.venv/bin/python -B studies/physics/phase6/regenerate.py --audit "$AUDIT"
~~~

The one command checks the [pinned inputs](configs/inputs.sha256), computes the independent evidence in fresh scratch, compares its hashes before replay, runs both reviewed external scripts only on a digest match, then checks the regenerated numerical files, figures and reports. Run the portable command for the three generated navigation ledgers. See [source access](literature/SOURCES.md). Use the original Phase 5 source tree plus its input layout. No historical search or Internet call occurs.

## Standalone arithmetic checks

~~~sh
python -B studies/physics/phase6/src/certificate.py
python -B studies/physics/phase6/src/contact6.py check
~~~

Append the path to the NIST reprint to each command to recompute every independent primal residual from the printed table and frozen path fractions in the authorized tree. Without the reprint the lower proofs still run. Upper rows are only receipts, since raw values are withheld. The archived weights are checked during the full replay. Test failures stop the run. No command updates a seal.

The editable files use LaTeX. The figures use Matplotlib. The build command is `python -B studies/phase6/build.py PRB`. Set ART6 to a fresh output directory and TEX6 to a separate scratch directory for experimental edits.
