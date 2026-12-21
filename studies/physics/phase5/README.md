# Helium spectral crossover · Phase 5

**Proceed as a conditional theory paper.** At the printed temperatures the adopted heat intervals are inconsistent with a positive static spectrum under the specified path model. The data and available error information do not establish a simultaneously admissible pair. The residual ambiguity in the liquid therefore has no defensible numerical estimate from these inputs alone.

[Decision](PRB_DECISION.md) · [Research report](report/PRB_RESEARCH_REPORT.pdf) · [Technical appendix](report/PRB_TECHNICAL_APPENDIX.pdf) · [Sources](literature/SOURCES.md) · [Claims](results/PHYS-P5_claims.csv) · [Reproduction](REPRODUCE.md) · [Verification](VERIFICATION.md)

## What can be quantified

The occupied mass integrates q² times the Bose occupation of one static isotropic branch through an energy window. The high and low maxima exchange order at a bracketed temperature. Peak order can depend on the response even with the same two underlying spectra. No entropy generator enters this definition.

1. The original 31.457 mK and smaller 5.756 mK examples reproduce. The older 14.626 mK alternative also reproduces. None passes the nominal joint test. Even the undeformed reference misses one measured dispersion knot by 5.2 printed widths.
2. Three adopted heat values suffice to reject the nominal fixed-temperature intervals in the assumed state conversion. Millikelvin-scale differences in temperature calibration materially change this test. Read A26–A28 before interpreting any scaled loss.
3. A33 gives a local theorem for simultaneous signs at finitely many resolutions. A34–A35 bound the diameter from both sides for a specified local deformation class. The measured mass alone does not impose that class. A37 checks the same restricted mixture across 18 variants with explicit counterexamples for its parents.
4. The recommended shape probe is the mean of two symmetric flank energies relative to the roton minimum. Its minimax value is highly sensitive to precision. The case for this scan comes from the volume of occupied modes near the minimum, beyond the value of the gap itself.
5. Earlier pressure transfer remains adverse. George-Rafael Domenikos supplied the pressure fits and controls credited in A16–A22. The author audit motivated the compensated distance ladder and pressure deletion diagnostic. Their phase-specific replications and the new joint analysis are distinguished in A39.

## Directory guide

* `configs/` holds the dated design, extension log, earlier input hashes and pre-audit freeze.
* `src/`, `tests/` and `run.py` implement the independent solver, censuses, optimizations, checks and figure machinery. `build.py` typesets both reports.
* `results/` includes the full joint grid, parameter vectors and diagnostics. [Table map](RESULTS.md) defines the fields, keys and reproduction chain. Empty numeric fields denote undefined or uncomputed quantities.
* `figures/` contains six vector plates, 360 dpi PNGs, coordinate tables and source hashes. Prior physics figures enter the reports from the adjacent immutable studies.
* `derivations/` and `report/src/` are editable TeX. Earlier A01–A22 are preserved with their historical scope. Read A23–A39 for the new evidence.
* `check.py` performs a portable standard-library check. `export.py` packages tracked physics outputs from a clean local commit. Source spectra, archival materials, local paths and other research directions stay outside the package.

This is a research and verification record. No journal manuscript, submission or public release is included.
