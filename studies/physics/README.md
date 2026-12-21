# Physics · Energy resolution in superfluid helium

Read the [findings](report/PHYSICS_FINDINGS_REPORT.pdf) and [technical appendix](report/PHYSICS_TECHNICAL_APPENDIX.pdf). Use the [proofs](derivations/proofs.tex), [figures and coordinates](figures/README.md), [claim register](results/PHYS_claims.csv), [source inventory](literature/data_inventory.csv), [precedents](literature/novelty.csv) and [status](STATUS.md) to trace each result. The model uses no inverse-entropy scores.

## Reproduce from the project root

Use the [shared setup](../README.md). A full replay also needs the locally authorized processed viewer and the v1 Godfrin files at the locations in the inherited reproduction guide. The full grid has eleven viewer pressure labels and an independent calculation on one reconstructed SVP spectrum. No input should be downloaded by a study command.

```bash
python studies/physics/run.py audit
python studies/physics/run.py fixtures
python studies/physics/run.py freeze
python studies/physics/run.py forecast
python studies/physics/run.py all --resume
python -m pytest -q studies/physics/tests
python studies/physics/run.py verify
python studies/physics/run.py report
python studies/physics/run.py verify --reports
```

For a separate run set the following destination **before** the complete sequence above. The audit and fixtures populate that directory. Existing receipts remain in the study. Unset the variable before starting another study.

```bash
export HELIUM2_OUT="$PWD/runs/plan2/independent_phys"
# Alternative subsets for partial access
python studies/physics/run.py fixtures
python studies/physics/run.py all --resume --synthetic-only
python studies/physics/run.py all --resume --no-external
unset HELIUM2_OUT
```

The synthetic subset covers edge fixtures, sampling, power laws, corrections and the sine boundary. The optional no-external path uses the viewer and retained geometry summaries, excludes raw SVP and measured pressure tables, and writes to a separate viewer_only child under the chosen destination or the run tree. It intentionally omits mixed sensitivity stages. To run only external extensions on a complete pressure output use the following command with the full inputs available.

```bash
python studies/physics/run.py all --resume --only consistency,interventions,bulk,masks,noise,secondary,deformation,smooth,diagnostics,enclose,instrument
```

Full verification and report generation require all outputs. The complete analysis runs in stage order. Examples of dependencies include roots before secondary and the pressure summaries before diagnostics. The loader validates the original reference hashes. [The protocol](configs/protocol.json) and [forecast receipt](configs/forecast_receipt.json) guard the design and forecast code. The receipt authenticates the model inputs and saved predictions. It does not freeze the implementation of the subsequent evaluation. A one-sided contact error was found, recorded and repaired after the initial comparison.

## Where to look

- [baseline.py](src/baseline.py) reproduces the original measurements of sector shares and switch statistics on the model. [forecast.py](src/forecast.py) derives local predictions before integrating the new observable.
- [engine.py](src/engine.py) implements momentum quadrature, cumulative inverses, response convolution and center search. [evaluation.py](src/evaluation.py) records the pressure grid, trajectory and root brackets. For sharp boxes use the half-open interval (left, right] and the supremum where the atom limit is unattained.
- [stress.py](src/stress.py), [comparison2.py](src/comparison2.py) and [uncertainty.py](src/uncertainty.py) contain the origin, sensitivity, sparse support, fit and simulation tests. [additional.py](src/additional.py) and [benchmarks.py](src/benchmarks.py) hold the later extensions and independent peak bounds.
- The [driver](src/program.py) supplies numerical gates and report values. The [gallery](src/graphics.py) and [TeX sources](report/src/) generate the review documents.

## Conventions in the tables

P is in hundredths of an atmosphere except that 0 denotes the separate SVP spectrum. The measured bar column follows the source. Lowercase t denotes hundredths of a kelvin in the inherited comparison, uppercase T denotes kelvin. Width is k/256 K and sigma is Gaussian standard deviation in kelvin. Integrated masses in roots.csv include the radial SI prefactor. In convergence.csv the prefactor cancels and is omitted. Signed model errors subtract direct integration. Blanks in dynamic rows mean the continuous diagnostic is unavailable. Unbracketed control roots remain empty. The saved temperature trajectories use a preliminary lattice search with local reevaluation of dynamic brackets. Use roots.csv for the refined frozen numbers.

The pressure reconstructions are sensitivity cases. Neither their spread nor the resolution scenarios in instrument.csv supply measured uncertainty intervals. The archive deliberately excludes source spectra, reconstruction arrays, detector files and correspondence.
