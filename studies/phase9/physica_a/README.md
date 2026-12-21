# Order-dependent entropy maxima

Read [the report](REPORT.md), [derivations](DERIVATIONS.md) and [source assessment](LITERATURE.md). See configs/design.json for fixed inputs, src for computation, tests for independent identities and figures for vector output. Numerical tables are in results. Temperatures in kelvin unless a column indicates mK. Empty numerical fields denote an inapplicable or failed check as described in the report.

From the repository root with the local environment, choose a new output location.

~~~sh
.venv/bin/python -B studies/phase9/run.py physica_a runs/phase9/work/new-physica_a
.venv/bin/python -B studies/phase9/run.py physica_a studies/phase9 --test-only
~~~

The replay reads the digest-checked supplied viewer through src/helium_entropy/sources.py (set HELIUM_VIEWER to its authorized local location) and target arrays in runs/phase4/private, with results/resolution.csv and the target grid. The viewer SHA-256 is f52409d29366f9e25dc5d28cc62874d3b4e38f04b3fe0a17da1666f12c3f5f1a. The private arrays are normalized occupied-bin targets. The distinct forward fits play no role. The full integer proof takes about four minutes. For a failed interrupted proof preserve the partial output and restart in a fresh directory.

See ../baseline.sha256 for version checks. Input access is separate from the editable manuscript. Confirm rights before external release.
