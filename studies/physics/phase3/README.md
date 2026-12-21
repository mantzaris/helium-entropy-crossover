# Thermodynamic information and the resolution of a phonon–roton crossing

**Physical Review B research record** · 19 December 2026

[Integrated report](report/PHYSICS_FINAL_RESEARCH_REPORT.pdf) · [Proofs and technical checks](report/PHYSICS_FINAL_TECHNICAL_APPENDIX.pdf) · [Claim ledger](results/PHYS-P3_claims.csv) · [Five figures](figures/README.md) · [Data eligibility](literature/data_inventory.csv) · [Comparison to prior work](literature/novelty.csv)

## Definition and scope

The observable is the location of equal optimized low- and high-energy occupied masses on a static radial dispersion. Use wave number in inverse angstroms and energy divided by the Boltzmann constant in kelvin. The radial measure is proportional to squared wave number. Maximize the mass of a window wholly inside either [0,5] or [7,10] K, with a common energy response, and bracket the log-ratio zero over 0.35–1.20 K. Window width is full width. Gaussian blur is an RMS width. Moving centers matter. A theorem about a single spectrum as temperature varies does not order two spectra when instrument resolution changes.

The [protocol](configs/protocol.json) was committed at e3d7519 before the new grids. Existing pressure outcomes, transfer failures and four paired shifts were seen. The static reference comes from a saturated-vapor-pressure composite. Physical neutron intensity requires the detailed-balance, line-weight, kinematic, detector and acceptance corrections in A13. No measured crossover is inferred.

## Experiments and records

* [Paired roots](results/reversal.csv), [refined zeros](results/crossings.csv), [thermal comparison](results/bulk_pairs.csv) and [root checks](results/resolution_checks.csv) concern a compensated deformation at fixed gap. Positive amplitude minus negative amplitude sets the sign. In these tables k counts units of 1/256 K and sigma is in mK. The finite scan screens sign changes and near contacts. It cannot exclude every missed tangency.
* The separate [catalogue](results/dictionary.json) has 145 spectra defined by the 11 [directions](results/directions.json). It keeps the same nodes, volume and branch signs with a 9 mK deformation cap. The [physical screen](results/physical_screen.csv) shows maximum measured-column discrepancies of 4.76 to 5.64 quoted standard errors per candidate. This is a sensitivity family without a simultaneous experimental fit.
* [Diameters](results/diameter.csv) enumerate every pair, with a larger-to-smaller ratio minus one on the 51-temperature grid. A uses heat capacity. B adds normal density, C acoustic slope, D four flank energies, E gap and F all additions. Each comparison starts from A. See A08 for budgets. The earlier signed ppm statistic instead fixes the negative-amplitude denominator. The [gain test](results/calibration.csv) allows one offset per curve. [Probe choice](results/one_probe.csv) is conditional on the family and response.
* [Independent extrema](results/independent_extremes.csv), [nonlinear search](results/nonlinear.csv) and [uniform checks](results/uniform.csv) separate finite enumeration from the continuous search. The 501-temperature test found small budget violations. Recomputing at 92 percent amplitude and bounding variation between mesh points preserves a 14.626 mK sharp example at one ppm, conditional on floating arithmetic. No optimality certificate for the full family is claimed.
* [Representation](results/representation.csv) records sigma in **kelvin** for compatibility with earlier forecasts. [Energy holdouts](results/holdouts.csv), [new masks](results/mask_validation.csv) and the [known bowl](results/bowl.csv) separate energy prediction from transfer of the crossing. The historical clean mask passed. Smoothing and center removal failed. The new quartic fails the same worst-case requirement even though it improves median point recovery.
* [Counting requirements](results/instrument.csv) are model-based. The loss-equivalent count is a detailed-balance conversion, without instrument-specific incident flux or expected beam time. Energy-gain data, covariance and broad-coverage response calibration are still needed for a direct test.

## Reproduction

From the checkout root, use Python 3.12 with the root requirements.lock and studies/requirements-cone.lock. The original environment uses the project virtual environment and the optional solver target runs/plan2/cone. Rendering also uses pdfLaTeX, BibTeX, Latin Modern, TeX Live and Poppler. Preserve the previous study inputs at baseline 4804d0f. The input checksum list includes this phase's protocol. The comparison reads every inherited input without changing it.

```bash
source .venv/bin/activate
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export PYTHONPATH="$PWD/studies:$PWD/src:$PWD/scripts:$PWD/runs/plan2/cone"
(cd studies/physics && sha256sum --quiet -c phase3/configs/inputs.sha256)
python studies/phase3_replay.py physics --replay
python -m pytest -q studies/physics/phase3/tests
P3_ART="$PWD/runs/phase3/replay/physics" python studies/phase3_build.py physics
python studies/phase3_check.py --replay --study physics
```

The replay writes under runs/phase3, with separate resumable task caches keyed by source and arguments. Use an empty replay location for a cold run. The default uses up to six CPU processes with one numerical-library thread each. PHASE3_WORKERS overrides the pool size. Results are deterministic in this environment. Different font or solver versions can change bytes.

To rebuild from derived results alone, run `python studies/phase3_build.py physics` from a working copy of the package. Use `--text` to reuse the supplied figures. Check an unmodified package with `python studies/phase3_check.py --study physics`. A numerical replay requires the full baseline and its locally available inputs.

Each figure directory contains the standalone explanation, vector PDF, 310 dpi PNG, points.csv and a SHA-256 receipt. [Figure decisions](figures/use.csv) give the regeneration command and proposed placement. [Search notes](literature/search.md) classify primary evidence and access limits. All result locators in the claim table are relative to this directory.
