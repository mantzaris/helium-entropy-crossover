# Source roles for the pressure extension

The [inherited literature comparison](../../phase3/literature/novelty.csv) and [eligibility record](../../phase3/literature/data_inventory.csv) remain in force.

* [Godfrin et al., Physical Review B 103, 104516 (2021)](https://doi.org/10.1103/PhysRevB.103.104516) supply the distinct experimental context. The [specific-heat discussion](https://arxiv.org/pdf/2012.09067#page=30) concerns equal thermal contributions near 0.77 K. It uses a different kernel and supplies no calibration of the occupied-bin exchange at 2.50 atm.
* [Domenikos, Chew and Leong](https://arxiv.org/abs/2604.24802v1) motivate the learned observable. The single-pressure paths come from [George-Rafael Domenikos's archived calculation](https://github.com/RDomenikos/Generative-Entropy-Superfluid-Helium/tree/601f6a6472ff1352e9b9ebb0dae6ba6842c641d9). Domenikos supplied the pressure survey, control studies and release-comparison records separately. Credit him for the supplied fits and the initial pressure comparison.
* Here we recompute the occupations, measure bracket sensitivity under missingness, compare actual forward and target peak heights, optimize finite windows and test grid origin and interpolation. The same processed inputs were available earlier. No new measurement, pressure validation or independent calorimetry is supplied.
