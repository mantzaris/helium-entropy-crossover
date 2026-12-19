META = {
    "F02": [
        "populations",
        "Counting excitations and measuring response",
        "How much does high momentum matter? For 86 reference slices, a split at the sampled maxon gives a 4.065% count share and 92.558% response share at 0.70 K. Their equalities bracket that temperature at 0.539 and 1.051 K. The slope maximum lies near 0.64 K under four stencils. These are one-branch integrals, with no independently matched bulk density for conversion to a total mass fraction.",
        "The high-q response rises well before the high-q number share.",
        "Main candidate",
    ],
    "F04": [
        "edges",
        "Smooth and sampled edges make different predictions",
        "Can a discretized well explain the fine-bin plateau? The first two panels use 832 chord clips over four spacings, four offsets, 13 scaled widths and four phases, displaying edge-pinned cases. At 3.91 mK the sampled prediction is 0.6975 K versus 0.6910 K from linear interpolation and 0.6539 K from a locally quadratic well. The reference cell scale is 23.38 mK. Residuals cover all four phases. The improved agreement is representation-specific.",
        "Chord lengths cross from slope one to one half as the resolution coarsens.",
        "Main candidate",
    ],
    "F05": [
        "witness",
        "Seven order comparisons rule out exact reconstruction",
        "Can a smooth strictly concave trace entropy fit the target with F7? On physical support the stronger 0.70 K certificate cancels all feature differences exactly on the binary table. Its 0.03193% TV floor rises to 0.03198% with disjoint packing and to about 0.03592% in a numerical reversal LP. These remain far below the 1.421% refit. The first 516-case screen distinguishes solver difficulties. A later exact search verifies all 516 obstructions, including the 21 originally unresolved cases. P denotes physical and L legacy support.",
        "Seven positive weights certify an obstruction, with a wide gap to attained TV.",
        "Main candidate",
    ],
    "F06": [
        "order",
        "The histograms allow opposite entropy rankings",
        "Is the temperature order forced? For 86 physical targets at native width the cumulative difference changes sign between ranks 3 and 160. Dark cells show numerical majorization. A separate common concave rule can select each of 51 temperatures from 0.70 through 1.20 K. The final two lines use individual normalized hinges. A moving path has a different admissible class. This finite calculation carries no error model for spectra.",
        "Two fixed concave rules reverse the ordering of the same pair of histograms.",
        "Main candidate",
    ],
    "F07": [
        "generator",
        "What changes when the generator moves?",
        "Cross-evaluate 61 archived RBF reconstructions. Each heat-map row uses one generator, and the diagonal changes both inputs. The summed absolute generator increments are about 11.5 times their distribution counterparts. The normalized score peaks at 0.84 K for cap 0.17524. The larger continuation class and the separate refit graph have different feasible sets and cost baselines. A lower enlarged cost cannot establish a second optimum in the released family.",
        "Generator variation dominates the diagonal and the admissible peak set depends on the model class.",
        "Main candidate",
    ],
    "F10": [
        "deletions",
        "Removing terms and rotating the representation",
        "What survives a deletion? Each cell summarizes 12 reference pilots, deleting a basis column alone or also the corresponding moment. A cross marks no comparable solution. Penalties use percentage points on eligible pairs. The screen includes 216 infeasible starts among 360 jobs. Lower panels distinguish freshly fitted coefficients and multipliers from rotated score terms. At 0.70 K the two terms sum to 0.01835 before and after rotation. Their individual values change. Sparse fits do not establish a reduced trajectory.",
        "Candidate deletions have unequal coverage and term attribution is coordinate-dependent.",
        "Diagnostic",
    ],
    "F17": [
        "noise",
        "Sensitivity to observation and sampling",
        "What changes under assumed observation errors? At native width, 50 mK Gaussian blur moves the sector switch to 0.7914 K. The graph shows free-boundary path budgets. For each event count the same 200 multinomial draws per state feed every decoder. Initial full-curve losses include 21 split empirical maxima at 10⁴ events. The RBF failures remain visible. These experiments condition on learned generators and do not quantify refit or experimental uncertainty.",
        "Broader kernels move the switch and missed states make many noisy peaks unresolved.",
        "Appendix",
    ],
    "F18": [
        "phonons",
        "Resolution can conceal a persistent Bose correction",
        "Does cooling make the acoustic population classical? Infinite linear dispersion gives a positive crossing at 1.78324 thermal units, continuum TV 8.80388% and count ratio 0.831907. A fixed physical bin absorbs both shapes at sufficiently low temperature. Native helium calculations at four temperatures retain the count deficit. Dotted slope guides are 3 and 4. The 0.10 K derivative is one-sided.",
        "Normalized curves merge under coarse binning while the count ratio stays below one.",
        "Appendix",
    ],
    "F19": [
        "generality",
        "Spectral-edge scaling beyond the helium example",
        "What generalizes to other spectra? Four radial models use eleven dyadic widths. Symbols are fitted slopes, lines the asymptotes. Dividing the critical moment by its leading power leaves a logarithm. The finest pinned-chain points compare 16 parameter sets with their coefficients. For matched edge fractions the upper edge loses all 704 comparisons. A common origin reverses 11 cases. Panel e uses Ω = 2 K, K = 1 K² and T = 4 K. This is a model check.",
        "The edge exponent transfers to a chain but the bin winner depends on alignment.",
        "Appendix",
    ],
    "C05": [
        "identification",
        "Exact obstruction and freedom of continuation",
        "Can the data identify the rule? The physical F7 table at 0.70 K has a seven-pair certificate, with an elementary TV bound of 0.03193%. At 1% excess graph cost, the independent native graph permits six maxima in two groups. Separately, adding nonnegative smooth tails forces the archived maximum to 0.90 K at lower cost. The graph and the enlarged class implement different restrictions. A lack of identification in the larger class does not imply failure of the smaller one.",
        "A finite obstruction coexists with low-cost ranking freedom outside the original family.",
        "Mathematical interpretation",
    ],
}
META["F22"] = [
    "calorimetry",
    "A provisional comparison with corrected calorimetry",
    "How close is the free-excitation heat capacity to a measurement-based description? Match the nominal SVP volume of 27.578 cm³/mol and use the indexed equation in Greywall’s erratum over 0.35–0.85 K. At 0.70 K the residual is −1.48%. The ±3 mK scenarios shift the temperature argument of the fit only. At the development pressures the 0.35 K spectra and pressure-to-volume map are proxies. The last panel compares speeds with ultrasound using published neutron errors. No raw corrected calorimetry points were recovered. The equation transcription needs checking against a printed copy.",
    "Calculated heat capacity follows the empirical trend with percent-scale discrepancies.",
    "Provisional external comparison",
]
PUBLIC_IDS = tuple(sorted(META))
try:
    from full_captions import FULL

    META.update(FULL)
except ModuleNotFoundError:
    pass
