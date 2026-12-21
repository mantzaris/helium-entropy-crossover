# Rafael, start here

Edit the five independent projects in [papers](papers/README.md). The two APS projects are author outlines. Physica A and JLTP are drafts. Cryogenics is a computational technical note. The [display map](studies/phase11/RESULTS.md) links each of 37 figures and 43 tables to TeX, a figure or cell export and supporting evidence. Start with the [final checks](studies/phase11/REPORT.md) and the [five-paper boundaries](studies/phase10/OVERLAP.csv).

## First checkout

The tested Linux environment uses CPython 3.12, a full TeX Live installation with pdfLaTeX, BibTeX and latexmk, Poppler utilities, Git and a Python virtual environment. On Ubuntu 24.04 the system packages are git, python3.12, python3.12-venv, texlive-full and poppler-utils. A full TeX installation is large. If these tools are present, no system installation is needed. Use a new directory and run

~~~sh
git clone --single-branch --branch main --no-tags https://github.com/mantzaris/helium-entropy-crossover.git
cd helium-entropy-crossover
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.lock
python scripts/collaborator.py doctor
python scripts/collaborator.py inventory
python scripts/collaborator.py check --quick
~~~

Inventory verifies the published snapshot, including the original ZIP and extracted files. Run it before making edits. The quick check builds all ten documents in temporary directories with no old PDFs or auxiliary files, then places fresh previews in **build/papers/**. It also checks the evidence and table map, 29 portable tests, citations, bylines and embedded fonts. No article download or user-specific source cache is required. Full verification repeats these checks and adds the high-precision solve and Physica A reconstruction and certificate replay.

~~~sh
python scripts/collaborator.py check --full --cache runs/phase11/arrays
~~~

To separate regeneration from replay, start with a fresh destination and use the two commands below. The full check above already does both. The verifier checks existing arrays against both digests before use. It never replaces an existing array directory.

~~~sh
python scripts/collaborator.py arrays --cache runs/phase11/independent
python studies/phase10/physica_a/src/verify_arrays.py runs/phase11/independent
~~~

Expect 22 complete NumPy arrays, 22 matching 86-row slices, 1,690 proof leaves and 323 downward switches. The independent verifier prints the filename, leaf count and switch count for each pressure. The [source guide](studies/phase11/SOURCES.md) explains the binary format, [Rafael's experiments](plan2/ExtraExperiments/), optional published inputs for PRB and Cryogenics, and the missing coarse forward solver.

## Where to edit

| Project | Main | Supplement | Start with |
|---|---|---|---|
| [PRE](papers/PRE/) | [TeX](papers/PRE/main.tex) | [TeX](papers/PRE/supplement.tex) | Table II and the common-generator test |
| [PRB](papers/PRB/) | [TeX](papers/PRB/main.tex) | [TeX](papers/PRB/supplement.tex) | Fig. 1 and the corrected Appendix C |
| [Physica A](papers/PhysicaA/) | [TeX](papers/PhysicaA/main.tex) | [TeX](papers/PhysicaA/supplement.tex) | Fig. 2 and Tables S3–S4 |
| [JLTP](papers/JLTP/) | [TeX](papers/JLTP/main.tex) | [TeX](papers/JLTP/supplement.tex) | Fig. 3, Theorem 2 and Appendix A |
| [Cryogenics](papers/Cryogenics/) | [TeX](papers/Cryogenics/main.tex) | [TeX](papers/Cryogenics/supplement.tex) | Fig. 3, Table S7 and Fig. S3 |

Every project has its own references.bib, figures and review directory. Each main.tex includes the article appendices. Select the article or supplement as the root file with pdfLaTeX. The **review** directories contain author questions, evidence ledgers and reserve material. Earlier notes about private bundles describe past packaging. They are now shared for review and stay out of journal uploads. Keep the [LaTeX base distribution](third_party/latex/README.md) with the JLTP class when redistributing.

For editing, build without the frozen evidence comparisons. For example, use

~~~sh
python scripts/collaborator.py build --paper JLTP
python scripts/collaborator.py build --all
~~~

Replace JLTP with PRE, PRB, PhysicaA or Cryogenics as needed. Inspect the two output PDFs beside the source previews before deliberately replacing previews in papers. The [display checker](studies/phase11/displays.py) detects source shifts and changes in linked numerical files. If an edit moves lines or changes a display, review its data, caption, units, label and evidence row first. Update the mapping if needed. Then run `python studies/phase11/displays.py --write` and inspect the diff. The release inventory describes the frozen handoff. Future edits will differ until the next reviewed snapshot.

## Verification scope and troubleshooting

- **PRE** checks exact ambiguity and signed spin certificates. **PRB** regenerates 3,403 continuum cells and checks the published witness, multipliers and SI convention. Use the [optional reprint replay](studies/phase11/SOURCES.md) to re-extract the measured rows and check every witness inequality directly.
- **Physica A** checks a chain over finite temperature rows. Full mode proves the switch count on these exact inputs. **JLTP** checks branch counts and reconstructs raw signed moments from all 36 sets of boundaries. **Cryogenics** checks grid losses, in-pulse coverage, 12-setting controls and the new table. The optional reprint replay recomputes the full grid.
- Use the committed lock in a fresh Python 3.12 environment. The entry point limits BLAS to one thread and ignores historical input overrides. Exact binary equality is sensitive to NumPy, math libraries, CPU and platform. On mismatch compare the doctor output with the [tested environment](studies/phase11/VERIFICATION.md), try the tested Linux x86-64 stack and a fresh cache. Never weaken the digests. Keep assertions enabled.
- A newer TeX installation can reflow pages. Inspect any preview difference. APS may report a journal-list setting and an empty year for its numbered supplemental placeholder. Resolve the deposit details at submission. Missing citations and references fail the check.
- Some older execution logs, project notes and plans describe private paths, commits, author inputs or earlier release restrictions. Treat them as historical records. Use this guide for the public checkout. The original historical verification programs remain intact.

## Working together

Work from a checkout of GitHub main. Start a session with `git status -sb` and, on a clean tree, `git pull --ff-only`. Coordinate concurrent edits to the same TeX files, review changes with `git diff` and stage the intended files explicitly. Leave virtual environments, downloaded articles, temporary builds and computed caches untracked. Share no private investigator history. Before submission the authors should decide correspondence, contribution statements, data terms, disclosures, venue requirements and final scientific wording.
