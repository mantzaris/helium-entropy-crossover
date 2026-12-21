# Helium entropy crossover

A computational investigation of resolution, inverse entropy and response in superfluid helium-4. This research record is for scientific collaboration and author review. No manuscript has been submitted through this project.

**[Rafael, start here](RAFAEL_START_HERE.md)** · [Editable projects](papers/README.md) · [All figures and tables](studies/phase11/RESULTS.md) · [Final checks](studies/phase11/REPORT.md) · [Experiment package and plans](plan2/)

| Journal and project | Status | Article | Supplement | Evidence |
|---|---|---|---|---|
| [Physical Review E](papers/PRE/) | Author outline | [PDF](papers/PRE/main.pdf) · [TeX](papers/PRE/main.tex) | [PDF](papers/PRE/supplement.pdf) · [TeX](papers/PRE/supplement.tex) | [Index](papers/PRE/review/evidence.csv) · [Notes](papers/PRE/review/REVIEWER_NOTES.md) |
| [Physical Review B](papers/PRB/) | Author outline | [PDF](papers/PRB/main.pdf) · [TeX](papers/PRB/main.tex) | [PDF](papers/PRB/supplement.pdf) · [TeX](papers/PRB/supplement.tex) | [Index](papers/PRB/review/evidence.csv) · [Notes](papers/PRB/review/REVIEWER_NOTES.md) |
| [Physica A](papers/PhysicaA/) | Draft | [PDF](papers/PhysicaA/main.pdf) · [TeX](papers/PhysicaA/main.tex) | [PDF](papers/PhysicaA/supplement.pdf) · [TeX](papers/PhysicaA/supplement.tex) | [Index](papers/PhysicaA/review/evidence.csv) · [Notes](papers/PhysicaA/review/REVIEWER_NOTES.md) |
| [Journal of Low Temperature Physics](papers/JLTP/) | Draft | [PDF](papers/JLTP/main.pdf) · [TeX](papers/JLTP/main.tex) | [PDF](papers/JLTP/supplement.pdf) · [TeX](papers/JLTP/supplement.tex) | [Index](papers/JLTP/review/evidence.csv) · [Notes](papers/JLTP/review/REVIEWER_NOTES.md) |
| [Cryogenics](papers/Cryogenics/) | Computational technical note | [PDF](papers/Cryogenics/main.pdf) · [TeX](papers/Cryogenics/main.tex) | [PDF](papers/Cryogenics/supplement.pdf) · [TeX](papers/Cryogenics/supplement.tex) | [Index](papers/Cryogenics/review/evidence.csv) · [Notes](papers/Cryogenics/review/REVIEWER_NOTES.md) |

## What the five studies establish

**[PRE](studies/mathematics/phase6/README.md)** An equilibrium family can fix an entropy ranking even when a pair alone permits reversal. With all 87 spin equilibria, 40 additional signs become protected and 32 pairwise reversals remain possible. Joint attainability requires one generator.

**[PRB](studies/phase10/prb/REPORT.md)** For one fixed pair, the signed crossing difference moves from +0.225158 to −0.085814 mK. The corrected heat-only multiplier lies between 1.37847146526388 and 1.37847146526399. This model reversal under relaxed allowances does not establish nominal experimental compatibility.

**[PhysicaA](studies/phase10/physica_a/REPORT.md)** The supplied arrays exhibit 323 downward switches in optimal grid temperature. On the 410 related odd-pressure cases, interpolation gives 9.23 mK mean absolute error versus 26.98 mK for the two-band rule. Interpolation uses neighboring optima. These are retrospective comparisons.

**[JLTP](studies/phase10/normal_density/REPORT.md)** Equal calorimetry can coexist with distinct normal response. The number of free branches controls how many recovered moments suffice. The single-level sharp bound concerns recovered moment errors. Its extension through twelve crossings is in reviewer reserve.

**[Cryogenics](studies/phase11/REPORT.md)** Moving reference designs meet the 1 mK target throughout a 3,801-setting grid for four smooth fits. Direct linear interpolation gives 138 two-site misses. The curves have shared origins and apparatus validation is outstanding.

Read the [corrected SI analysis](studies/phase10/prb/REPORT.md) before using historical PRB pressure-dependent numbers. See [scope and overlap](studies/phase10/OVERLAP.csv), [integrated research reports](studies/phase6/README.md), [current verification](studies/phase11/VERIFICATION.md) and [external inputs](studies/phase11/SOURCES.md). Instructions inside earlier snapshots describe the circumstances of those studies. The current setup guide supersedes them for this checkout.

## Attribution and earlier public record

George-Rafael Domenikos supplied the fitted pressure controls and experiment package. George-Rafael Domenikos and Alexander V. Mantzaris are listed in that order throughout. Emmanouil D. Rogdakis joins them on PRB. The projects draw on the [Domenikos, Chew and Leong framework](https://arxiv.org/abs/2604.24802v1) and [Domenikos archive](https://github.com/RDomenikos/Generative-Entropy-Superfluid-Helium/tree/601f6a6472ff1352e9b9ebb0dae6ba6842c641d9). Analysis, implementation and drafting were AI-assisted. Final scientific and submission decisions rest with the authors.

The original public investigation is documented in [status](docs/status.md), [protocol](docs/protocol.md), [provenance](data/manifest.csv) and [reproduction](docs/reproduce.md). Its [public gallery](figures/PUBLIC.md) and derived results remain available. Original external inputs are separate. Preserve third-party notices, including the [LaTeX base terms](third_party/latex/README.md). The [repository license](LICENSE) applies within its scope.

[Release inventory](RELEASE_INVENTORY.csv) records SHA-256 and size for every other tracked file.
