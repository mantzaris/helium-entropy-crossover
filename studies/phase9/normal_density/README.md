# Normal response and inverse arms

Read [the report](REPORT.md), [derivations](DERIVATIONS.md) and [source assessment](LITERATURE.md). See configs/design.json for fixed inputs, src for computation, tests for independent identities and figures for vector output. Numerical tables are in results. Temperatures in kelvin unless a column indicates mK. Empty numerical fields denote an inapplicable or failed check as described in the report.

From the repository root with the local environment, choose a new output location.

~~~sh
.venv/bin/python -B studies/phase9/run.py normal_density runs/phase9/work/new-normal_density
.venv/bin/python -B studies/phase9/run.py normal_density studies/phase9 --test-only
~~~

Requires the two v1 ancillary files named in src/shell.py, at .external/public/anc. Select finite rows after two Latin-1 header lines for the composite, and finite triple columns 1–3 (zero-based) after three UTF-16 header lines for the pressure table. The parser checks both digests. Results contain derived comparisons, with no tabulation of the input spectra.

See ../baseline.sha256 for version checks. Input access is separate from the editable manuscript. Confirm rights before external release.
