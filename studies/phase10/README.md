# Phase 10 | Four author projects and their evidence

Start with the [scientific assessment](DECISIONS.md), [change ledger](CHANGES.csv), [five-paper boundaries](OVERLAP.csv) and [verification record](VERIFICATION.md). The [initial protocol](PROTOCOL.md) distinguishes prior review targets from tests performed here.

| Article | Analysis | Editable text | PDF | Supporting information | Claim map |
|---|---|---|---|---|---|
| Physical Review B | [SI correction and certificates](prb/REPORT.md) | [Outline](../../papers/PRB/main.tex) | [Main](../../papers/PRB/main.pdf) | [PDF](../../papers/PRB/supplement.pdf) | [B](../../papers/PRB/review/evidence.csv) |
| Physica A | [Orders and prediction](physica_a/REPORT.md) | [Draft](../../papers/PhysicaA/main.tex) | [Main](../../papers/PhysicaA/main.pdf) | [PDF](../../papers/PhysicaA/supplement.pdf) | [A](../../papers/PhysicaA/review/evidence.csv) |
| Journal of Low Temperature Physics | [Radial inverse problem](normal_density/REPORT.md) | [Draft](../../papers/JLTP/main.tex) | [Main](../../papers/JLTP/main.pdf) | [PDF](../../papers/JLTP/supplement.pdf) | [J](../../papers/JLTP/review/evidence.csv) |
| Cryogenics | [Pulse design](cryogenics/REPORT.md) | [Technical note](../../papers/Cryogenics/main.tex) | [Main](../../papers/Cryogenics/main.pdf) | [PDF](../../papers/Cryogenics/supplement.pdf) | [C](../../papers/Cryogenics/review/evidence.csv) |

The review folders remain private. Use the P10 rows first. PRB supersedes the earlier pressure-dependent values, including any old certificate in a historical archive. Use [the file comparison](prb/results/trace/dependencies.csv) for every regenerated Phase 5 or 6 item. Earlier phases retain their original conventions. Unaffected results of the other three studies remain in the Phase 9 directories. PRE is excluded.

## Reproduce from the full checkout

Use Python 3.12 with assertions, the local environment, the matching Git history and authorized caches. From the repository root the following single command regenerates the science, runs the frozen and present checks, repeats the portable proof, then creates and tests the five ZIPs. Choose a destination that does not exist.

~~~sh
.venv/bin/python -B studies/phase10/run.py runs/phase10/fresh --portable --packages
~~~

For the two existing completed numerical runs, check the computations against the frozen results and rerun the tests without repeating the searches. To reproduce the numerical pair from scratch run the command above twice with distinct destinations and compare their generated subdirectories. The optional flags only add the standalone proof and archive verification.

~~~sh
.venv/bin/python -B studies/phase10/run.py runs/phase10/comparison --compare runs/phase10/a runs/phase10/b
sha256sum --quiet -c studies/phase10/replays.sha256
.venv/bin/python -B studies/phase10/verify_release.py runs/phase10/new-exports
(cd runs/phase10/new-exports && sha256sum -c SHA256SUMS.txt)
~~~

The verification scripts refuse existing destinations. They check byte identity in this environment. Other platforms may require a numerical comparison of localized differences, especially BLAS-dependent optimization, PDF metadata and rendering. Do not replace a digest to resolve a mismatch. The release check deliberately expects the committed author previews. Future revisions should have their own record.

**Inputs and access.** See [dependency digests](dependencies.sha256) for the reprint at runs/phase5/sources/db, the versioned dispersion sources in .external/public, the 22 authorized p*.npy arrays in runs/phase4/private and prior algorithms and results. Preserve the source filenames, scale and row order. The archive contains derived values, commitments and this phase's code. It omits source data, old archives, earlier code trees and the private review script. It cannot reproduce source-dependent calculations in isolation. It can be read without them, and each paper can be compiled independently with its local assets and the TeX dependencies in its README. For verifier-only access with authorized arrays see [the portable instructions](physica_a/REPORT.md).

**Environment.** Tested with Python 3.12.3, NumPy 2.2.3, SciPy 1.15.2, pandas 2.2.3, mpmath 1.3.0, SymPy 1.14.0, Matplotlib 3.11.2 and pytest. Use the project environment including its historical numerical dependencies. Poppler 26.05.0 supplies layout extraction and raster checks. TeX Live 2023 with pdfTeX 1.40.25, BibTeX and latexmk 4.83 supplies REVTeX 4.2 and elsarticle. JLTP includes the local Springer class, style and notices. CPU execution, BLAS and OpenMP threads set to one, no GPU required. Allow about 28 minutes for the sum of one run's stages on the measured host, four more for the portable proof and extra time for builds. See [timings](TIMINGS.csv).
