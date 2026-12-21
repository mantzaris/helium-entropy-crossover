# Input routes and limits

Use the [shared commands](../../RAFAEL_START_HERE.md) for the current release. All default builds and checks use repository files. An optional independent source replay uses a published reprint obtained separately. Keep downloaded originals outside version control and observe their terms. The project does not grant publication rights in upstream articles, data or third-party code.

## Packaged pressure controls

George-Rafael Domenikos supplied the [experiment directory](../../plan2/ExtraExperiments/Helium-4_pressure_update/), [original archive](../../plan2/ExtraExperiments/Helium-4_pressure_update.zip) and [brief](../../plan2/ExtraExperiments/Helium-4_pressure_brief.pdf). Verify the complete archive against the extracted files and [checksums](../../plan2/ExtraExperiments/Helium-4_pressure_update/SHA256SUMS.txt) with the inventory command. Open the [start page](../../plan2/ExtraExperiments/Helium-4_pressure_update/START_HERE.html) locally after cloning.

The [packaged explorer](../../plan2/ExtraExperiments/Helium-4_pressure_update/histograms/Histogram_explorer.html) supplies the 22 × 201 × 121 energy array. The decoded little-endian binary64 payload has SHA-256 `eb2c63323807d596ae9930305319d73faf534c942b5b8eea2db7aa4ba67e9b55`. No JavaScript runs during verification. The pressure keys are hundredths of atm. Temperature runs from 0.10 to 2.10 K in steps of 0.01 K, momentum from 0 to 3 inverse ångströms. Split chords at integer multiples of 1/64 K, use 12-point Gauss integration of the radial Bose weight on each piece, and normalize the 1930 bins per temperature. [Full and slice digests](../phase10/physica_a/results/inputs.csv) address NumPy files and raw bytes of rows 25 through 110 inclusive, respectively. Use only the basename of each historical path with the selected cache.

This reconstructs the Physica A inputs. The missing original coarse forward solver and unsaved forward states remain unavailable. PRE and PRB pressure claims retain their conditional scope. The original separate viewer and author audits are unnecessary for this route. For the broader historical context see [PRE provenance](../mathematics/phase6/literature/SOURCES.md), [Domenikos, Chew and Leong](https://arxiv.org/abs/2604.24802v1), and the [pinned prior release](https://github.com/RDomenikos/Generative-Entropy-Superfluid-Helium/tree/601f6a6472ff1352e9b9ebb0dae6ba6842c641d9). The [earlier manifest](../../data/manifest.csv) identifies individual documents, inputs, units and checksums. The current five-paper verification needs no upstream checkout.

## Optional independent PRB and Cryogenics source replay

[Donnelly and Barenghi, JPCRD 27, 1217 (1998)](https://doi.org/10.1063/1.556028) provides the [NIST reprint](https://srd.nist.gov/jpcrdreprint/1.556028.pdf). Use the 59-page PDF with its original text layer. An OCR copy can change both the digest and printed exponents. On Linux from the repository root, with the environment active, run

~~~sh
mkdir -p runs/phase11
curl -fLsS https://srd.nist.gov/jpcrdreprint/1.556028.pdf -o runs/phase11/db.pdf
echo 'c3e03d88b803d36628587638be98e0f3af1e6613b15f81e04eedcc17f3d5442e  runs/phase11/db.pdf' | sha256sum -c -
python scripts/collaborator.py external --db runs/phase11/db.pdf
~~~

The reprint digest is enforced again by the readers. Use T90 in K and molar heat capacity in J/(mol K), converted to mJ/(mol K) for pulse calculations. The PRB path uses Pa and Pa/K with the factor 0.1 from dyn/cm² applied **once**. The paper uses the independently [corrected coefficients, widths and bounds](../phase10/prb/REPORT.md). The optional replay checks the digest of the 66-row extraction, the signed lower ratio, all four heat atoms against all rows and both pulse procedures. The default PRB check uses published derived inequalities and a regenerated continuum proof. It cannot check original measurement transcription without this input.

## Optional dispersion sources

For the original spectral examples use [Godfrin et al., PRB 103, 104516 (2021)](https://doi.org/10.1103/PhysRevB.103.104516) and [version 1](https://arxiv.org/abs/2012.09067v1). Download the [source bundle](https://arxiv.org/src/2012.09067v1) to `.external/public/Godfrin.tar.gz` (SHA-256 `5ca3f8d6077b6aac7f70e14152f6d2fa7e4a3cd32b5604e42ed2fc10abed29d6`). Retain the specified members under `.external/public/` with their original line endings. Check against the first four entries of [dependencies.sha256](../phase10/dependencies.sha256).

| File below the source directory | Role |
|---|---|
| 2020-Dispersion-paper-v6d.tex | Publication conventions |
| anc/DispersionAllPressures.txt | Measured momenta in inverse ångströms, energies and quoted uncertainties in meV |
| anc/DispersionP0allRange.txt | Composite curve at saturated vapor pressure in the same momentum and energy units |
| anc/Cv-and-Entropy.txt | Published low-temperature comparisons, retain the table header units |

Do not mix alternate versions or infer a joint covariance matrix from marginal uncertainties. The [JLTP record](../phase10/normal_density/REPORT.md) describes the crossing partitions. [PRB sources and limitations](../physics/phase5/literature/SOURCES.md) and the [Phase 10 correction](../phase10/prb/REPORT.md) identify which previous numerical results to supersede. Historical searches also used solver environments, independent review files and a different project layout. They are recorded for provenance and are outside the default replay.
