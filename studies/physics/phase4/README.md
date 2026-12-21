# Occupied spectral windows under changes of pressure

**Physical Review B research record** · [Updated report](report/PHYSICS_UPDATED_RESEARCH_REPORT.pdf) · [Technical appendix](report/PHYSICS_UPDATED_TECHNICAL_APPENDIX.pdf) · [Claims](results/PHYS-P4_claims.csv) · [Figures](figures/README.md) · [Reproduction](../../phase4_reproduction.md)

The calorimetric inverse problem remains central. Pressure and score tests use a processed model shared with earlier work. They supply a countercheck of the interpretation of a marker. The earlier held-out decision is unchanged.

## Evidence map

| Question | Method | Results |
| --- | --- | --- |
| What data were available? | [Protocol](configs/protocol.json), [provenance](../../phase4_core.py) | [Source receipt](configs/inputs.json), [coarse solver search](results/source_match.csv) |
| Which heights and brackets follow from the dispersion? | [Direct integration](src/histogram.py) | [4,422 targets](results/target_grid.csv), [crossings](results/target_brackets.csv), [684 comparisons](results/histogram_checks.csv), [adaptive checks](results/direct_checks.csv) |
| Where are the peaks, missing neighbors and time limits? | [State reconstruction](src/paths.py) | [States](results/score_states.csv), [paths](results/paths.csv), [stage counts](results/stage_counts.csv), [qualifying peaks](results/peaks.csv) |
| Does tracking improve under a different inclusion rule? | [Paired errors](results/paired.csv) | [Grouped results](results/tracking.csv), [one pressure at a time](results/pressure_errors.csv), [fixed statistics](results/paired_fixed.csv), [dense controls](results/dense_fixed.csv) |
| Do reconstructed heights cross with the targets? | [Fine path check](../../mathematics/phase4/src/fine.py) | [Ratios and regional errors](results/fine_forward.csv), [brackets](results/forward_roots.csv), [reference audit](results/reference_audit.csv) |
| How does window definition change the result? | [Chord cells and centers](src/windows.py), [near-ties](src/near.py) | [All settings](results/windows.csv), [inversions](results/inversions.csv), [pressure order](results/pressure_order.csv), [spans](results/window_span.csv), [earlier overlap](results/phase2_roots.csv) |
| Do interventions isolate a mechanism? | [Controls](src/controls.py) | [Coverage](results/control_coverage.csv), [anchors](results/anchor_controls.csv), [sectors](results/sector_check.csv), [pilots](results/pilots.csv), [regional diagnostics](results/control_diagnostics.csv) |

P and t denote integer hundredths of atm and K. Integer lo, hi and peak temperatures use the same scale. Root estimates are in K, signed paired errors in mK. A missing peak remains missing. Bracket endpoints count as hits. In tracking.csv the 50 mK within-step criterion is retained for the original coarse scores even when the target is refined. Nearest-peak errors use the known target and cannot be forecast errors.

In windows.csv, k is a width in units of 1/256 K. phase is the positive fractional shift of a left edge. A blank phase denotes sliding. Centers and widths are energies divided by Boltzmann's constant, in K. A value of 1 for a competing-center gap may indicate no separated competitor. In pressure_order.csv max_rise is the largest signed adjacent increment and can be negative on a strictly decreasing path. In sector_check.csv cut90 and cut100 are discrepancies from supplied fractions, not population shares.

The first 23 claims refer to the [previous study](../phase3/results/). See the [updated source comparison](literature/extension.md) and [figure placement](figures/use.csv). The [matrix of primary contributions](../../phase4_overlap.csv) separates the physics from the mathematical bounds.
