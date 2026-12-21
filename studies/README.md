# Helium entropy research

**[Phase 6 author review](phase6/README.md)** · Integrated PRB and PRE reports, proofs, evidence and reproduction.

**Phase 4 · [Comparative assessment](PHASE4_FINAL_ASSESSMENT.md)** · [Physical Review E](mathematics/phase4/README.md) · [Physical Review B](physics/phase4/README.md) · [Reproduction](phase4_reproduction.md) · [Verification](phase4_verification.md) · [Comparison](phase4_comparison.md)

The pressure survey qualifies the physical interpretation of a learned maximum and adds a fixed-generator test to the inverse problem. These research records preserve the [Phase 3 decision](PHASE3_FINAL_ASSESSMENT.md) and all earlier evidence.

## Phase 2 research record

**Start with the [publication decision](decision.md).** Develop the mathematics contribution first. Keep the spectral study independent while pursuing calibrated evidence. These reports are prepared for the investigators. No journal draft or public release is included.

| Study | Report | Technical evidence | Navigation |
| --- | --- | --- | --- |
| Inverse entropy | [Findings · 8 pages](mathematics/report/MATH_FINDINGS_REPORT.pdf) | [Appendix · 13 pages](mathematics/report/MATH_TECHNICAL_APPENDIX.pdf) | [Code and commands](mathematics/README.md) · [Status](mathematics/STATUS.md) · [Claims](mathematics/results/MATH_claims.csv) |
| Spectral physics | [Findings · 8 pages](physics/report/PHYSICS_FINDINGS_REPORT.pdf) | [Appendix · 14 pages](physics/report/PHYSICS_TECHNICAL_APPENDIX.pdf) | [Code and commands](physics/README.md) · [Status](physics/STATUS.md) · [Claims](physics/results/PHYS_claims.csv) |

## Who owns each result?

| Owner | Scientific question | Decisive evidence |
| --- | --- | --- |
| MATH | Can a shared explanation leave opposite orders possible? | [Four-outcome pair](mathematics/figures/MATH-F01/README.md) · [exact construction](mathematics/derivations/proofs.tex) |
| MATH | Which order is protected? Can separate wins coexist? | [Joint margins](mathematics/figures/MATH-F03/README.md) · [rational bound](mathematics/results/protection.csv) |
| MATH | What extra information helps? | [Probes](mathematics/figures/MATH-F05/README.md) · [noise and mesh](mathematics/figures/MATH-F07/README.md) |
| MATH | Do archived solutions enter the new class? | [Application and changed scale](mathematics/figures/MATH-F06/README.md) |
| PHYS | Does the exchange survive a moving center? | [Observation rule](physics/figures/PHYS-F02/README.md) · [proof](physics/derivations/proofs.tex) |
| PHYS | How do width, blur and mesh compete? | [Resolution](physics/figures/PHYS-F03/README.md) · [edge scaling](physics/figures/PHYS-F04/README.md) |
| PHYS | Where does the pressure prediction fail? | [Interpolation](physics/figures/PHYS-F05/README.md) · [mask failure](physics/figures/PHYS-F06/README.md) |
| PHYS | Can bulk agreement or a scattering signal locate a spectral root? | [Matched heat capacity](physics/figures/PHYS-F07/README.md) · [measurement controls](physics/figures/PHYS-F08/README.md) |

The [overlap register](overlap.csv) assigns one owner per contribution. The [initial inventory](INVENTORY.md) records the shared review. [Verification notes](verification.md) cover warnings, corrections and scope. Figures have vector PDFs, 310 dpi PNGs, coordinate tables, source hashes and captions in the [mathematics](mathematics/figures/README.md) and [physics](physics/figures/README.md) galleries.

## Offline review

From the directory containing this studies folder, the following checks require only standard Python for the first command. The second also requires TeX and Poppler. It uses the recorded tables of numbers, figure PDFs and editable TeX. It typesets into temporary storage and compares the extracted text of all four PDFs. It leaves the review files in place.

```bash
python3 studies/check_review.py
python3 studies/check_review.py --rebuild
```

The [numerical replay](replay.csv) compares 79 numerical files and the [render replay](render_replay.csv) compares 87 report and gallery files. All matched byte for byte in the tested project environment. Offline checking verifies the saved evidence. Running the numerical experiments requires the project checkout.

## Full numerical environment

Use the existing checkout and its original reproduction guide in docs/reproduce.md. The review archive is an overlay of the studies directory. It omits raw data, source correspondence, run caches, the private review commit's files and Git internals. An existing checkout with the phase-one results and original protocol is required for frozen checks. A full numerical replay needs the approved private files. From the repository root, reuse the project environment or install its locked dependencies as follows.

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.lock
python -m pip install --no-deps --target runs/plan2/cone -r studies/requirements-cone.lock
mkdir -p local/mpl runs/plan2
export PYTHONPATH="$PWD/src:$PWD/scripts:$PWD/studies:$PWD/runs/plan2/cone"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg MPLCONFIGDIR="$PWD/local/mpl" TMPDIR="$PWD/local"
```

The inherited C++ library and upstream files are prepared as in the original project. Use the pinned Python numerical stack and pdfLaTeX with Libertine, newtxmath, Source Sans Pro, geometry, microtype, fancyhdr, tabularx, booktabs, hyperref, enumitem and Poppler. The optional solver package directory is isolated from phase one. The experiments used CPU execution, four workers for independent cases and one numerical thread per worker. No GPU result is claimed.

Follow the [mathematics](mathematics/README.md) and [physics](physics/README.md) commands separately. The full driver checks each lock, stages results atomically and validates cached files before reuse. Changing code, numerical libraries, settings or destination can invalidate a cache. Logs and intermediate arrays belong in the ignored runs tree. Keep the two output directories distinct.

## Independent replay and combined tests

The existing freeze and forecast commands compare the receipts. A changed receipt is an error. The following full sequence assumes the original inputs are present. To repeat from scratch, use empty run destinations and keep the investigated study files as reference.

```bash
set -e
for track in mathematics physics; do
    if [ "$track" = mathematics ]; then short=math; else short=phys; fi
    export HELIUM2_OUT="$PWD/runs/plan2/replay_$short"
    driver="studies/$track/run.py"
    python "$driver" audit
    python "$driver" fixtures
    python "$driver" freeze
    if [ "$track" = physics ]; then python "$driver" forecast; fi
    python "$driver" all --resume
    python "$driver" verify
    python "$driver" report
    python "$driver" verify --reports
    unset HELIUM2_OUT
done
python -m pytest -q tests studies/mathematics/tests studies/physics/tests
python studies/compare_replay.py --reports
python studies/check_review.py --rebuild
```

The comparison script regenerates both digest registers after checking equality. A replay uses the same algorithms in another output directory. Algorithmic cross-checks are the separate analytical, optimization and integration paths described in the appendices. Repetition is distinct from experimental validation.

## Publication boundary

All phase-two work is local on main, descending from the private investigator-review commit 996d963. The public main revision eab06fc was verified by Git and the GitHub API. No branch, worktree, history rewrite or push was used. The existing plans and confidential sources remain outside the tracked studies.
