# Single-level sharpness check

The normalized ratio $w^m/(4^{m-1}\delta)$ for alternating signed moments approaches unity as $h$ shrinks. Interior roots lie inside $(1-3h,1-h)$. For $m=1$ no interior root is needed. Every entry is a computational example. The analytic limit in Appendix A supplies the proof.

| Crossings | 0.01 | 0.002 | 0.0001 |
|---:|---:|---:|---:|
| 1 | 1.0 | 1.0 | 1.0 |
| 2 | 0.980073127103 | 0.996002918336 | 0.999800007291 |
| 3 | 0.960510375855 | 0.992020483001 | 0.999600051247 |
| 4 | 0.941338105645 | 0.988053971102 | 0.999400135194 |
| 5 | 0.922548523592 | 0.984103318973 | 0.999200259123 |
| 6 | 0.904133991047 | 0.980168463200 | 0.999000423026 |
| 7 | 0.886087021833 | 0.976249340623 | 0.998800626896 |
| 8 | 0.868400279202 | 0.972345888333 | 0.998600870724 |
| 9 | 0.851066572850 | 0.968458043674 | 0.998401154502 |
| 10 | 0.834078855995 | 0.964585744241 | 0.998201478223 |
| 11 | 0.817430222513 | 0.960728927878 | 0.998001841879 |
| 12 | 0.801113904129 | 0.956887532675 | 0.997802245461 |

The table truncates displayed ratios. [Full precision, roots and residuals](../../../../studies/phase11/results/sharp.csv) are checked by [two coordinate systems](../../../../studies/phase11/sharp.py). Run the shared quick checks for a fresh moment calculation. These are errors in recovered sublevel moments. Noise in a measured thermal curve would require a separate inverse estimate.
