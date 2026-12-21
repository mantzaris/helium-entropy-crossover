# Saturation heat and pulse calibration

Read [the report](REPORT.md), [derivations](DERIVATIONS.md) and [source assessment](LITERATURE.md). See configs/design.json for fixed inputs, src for computation, tests for independent identities and figures for vector output. Numerical tables are in results. Temperatures in kelvin unless a column indicates mK. Empty numerical fields denote an inapplicable or failed check as described in the report.

From the repository root with the local environment, choose a new output location.

~~~sh
.venv/bin/python -B studies/phase9/run.py cryogenics runs/phase9/work/new-cryogenics
.venv/bin/python -B studies/phase9/run.py cryogenics studies/phase9 --test-only
~~~

Requires Poppler pdftotext, the NIST reprint of Donnelly and Barenghi at runs/phase5/sources/db, the all-range ancillary and the legacy source crosswalk for the separate unit check. From the repository root run .venv/bin/python -B studies/phase9/cryogenics/src/liquid.py --start 0.4 --pulse 10 or replace --pulse 10 by --stop 0.8. Use --method scaled, raw, log, spline or linear. Three --shift-mK values translate and refit the source axes. The optional --pdf path must match the specified version. No extrapolation, addenda or automatic uncertainty distribution.

See ../baseline.sha256 for version checks. Input access is separate from the editable manuscript. Confirm rights before external release.
