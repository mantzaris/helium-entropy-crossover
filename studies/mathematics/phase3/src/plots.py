from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from phase3_common import *
from charts import *

out = Path(os.getenv("P3_ART", Path(__file__).resolve().parents[1]))


def graph(tag):
    h = Gallery(out, tag + "-P3")
    return h, h.panel, h.draw, h.D, h.finish


def cats(ax, names, r=0):
    ax.set_xticks(range(len(names)), names, rotation=r, ha="right" if r else "center")


def tag_y(ax, idx, names):
    ax.set_yticks(idx, names)


h, pan, plot, D, end = graph("MATH")
h.start(1, "Exact reversal with analytic generators")
z = D("analytic")
a = pan(0, "Signed change in the slope", "Probability u", "Derivative change × 10³")
sel = z.u <= 0.5
plot(z.u[sel], 1000 * z.slope[sel], "Analytic perturbation")
plot(np.arange(1, 16, 2) / 32, np.zeros(8), "Observed knots", 1, "o")
zero(a)
legend(a)
a = pan(
    1, "Both curvatures obey the bounds", "Probability u", "Negative second derivative"
)
plot(z.u[sel], z.curvature[sel], "Plus", 0)
plot(z.u[sel], 2 - z.curvature[sel], "Minus", 1, "--")
a.set_ylim(0.47, 1.53)
legend(a, 2)
a = pan(
    2,
    "Stationarity tolerance expands the range",
    "Uniform residual ε × 10³",
    "Score contrast × 10³",
)
z = D("residual")
for i, sgn in enumerate([1, -1]):
    plot(z.eps * 1000, sgn * z.upper * 1000, ["Upper", "Lower"][i], i)
a.axvline(1000 / 64, ls=":", c=colors[4], lw=1)
zero(a)
a = pan(
    3, "What remains with exact data", "Information supplied", "Score contrast × 10³"
)
for i, (u, label) in enumerate(
    [(1 / 160, "KKT"), (1 / 512, "Slopes"), (0.000379407389209, "Analytic pair")]
):
    plot([i, i], [-u * 1e3, u * 1e3], label, i, "o-" if i < 2 else "D", lw=2.6)
cats(a, ["KKT", "Slopes", "Analytic pair"])
zero(a)
a.set_xlim(-0.6, 2.6)
end(
    "The two four-cell tables have quadratic stationary slopes at all eight knots. Both analytic witnesses reverse the ranking. Lines in D are exact attainable intervals in the bounded-curvature class. Diamonds show two values only. The vertical line in C marks saturation at 1/64."
)
h.start(2, "What identifies a winner across matched systems?")
z = D("summary")
letters = list("ABCDEF")
a = pan(0, "Systems with one possible top", "Information regime", "Unique winner (%)")
for i, b in enumerate(["path", "graph", "small"]):
    r = z[z.group == b]
    plot(
        range(6),
        100 * r.unique / r.systems,
        ["360 paths", "30 graphs", "120 small"][i],
        i,
        ["o-", "s--", "^:"][i],
    )
cats(a, letters)
a.set_ylim(0, 106)
legend(a, 1, "lower right")
a = pan(
    1,
    "Path pairs with both signs witnessed",
    "Information regime",
    "Pairs out of 12,960",
)
r = z[z.group == "path"]
plot(range(6), r.reversal, "Reversible", 0, "o-")
plot(range(6), r.open_pairs, "Unresolved", 1, "s--")
cats(a, letters)
legend(a)
a = pan(
    2,
    "Common-generator challenger margins",
    "Zero-based graph or path ID",
    "Feasible advantage × 10⁶",
)
r = D("conic_check").query('case=="recorded"').sort_values(["group", "id"])
plot(range(6), r.lower * 1e6, "Reconstructed advantage", 1, "D")
a.set_yscale("log")
cats(a, ["G3", "G7", "G11", "020", "030", "038"])
a.set_ylim(0.048, 7)
a = pan(3, "One or two energy moments", "Number of levels", "Unique out of 60")
z = D("dimension_grid")
for i, (m, f) in enumerate([("C", 1), ("C", 2), ("F", 2)]):
    r = z[(z["mode"] == m) & (z.features == f)]
    plot(
        range(3),
        r.unique,
        [r"C · one", r"C · two", "F · two"][i],
        i,
        ["o-", "s--", "^-."][i],
    )
cats(a, ["8", "32", "128"])
a.set_ylim(30, 63)
legend(a, 1, "lower left")
end(
    "A uses majorization, B adds numerical curvature limits to the generator class, C also requires common exact optimality, D supplies exact slopes, E supplies slopes to 0.0001 and F relaxes C by 0.0001 without slopes. Paths 829020, 829030 and 829038 appear by suffix. The last already admits two tops in D. Conclusions are numerical on the stored systems."
)
h.start(3, "Spin 3/2 under energy and polarization constraints")
z = D("canonical")
a = pan(
    0, "Positive temperature control", "Mean axial energy / D", "Shannon entropy (nats)"
)
plot(z.energy, z.H, "Canonical", 0, "o-", ms=3)
z = D("spin")
a = pan(1, "Neighboring Shannon ranks", "Shannon contrast (nats)", "Inverse contrast")
for i, k in enumerate(["reversal", "protected", "open"]):
    r = z[z.tag == k]
    plot(
        r.physical,
        r.lo,
        ["Reversal", "Protected", "Permutation"][i],
        i,
        ["o", "s", "x"][i],
        ms=3.6,
    )
zero(a)
legend(a)
a = pan(
    2,
    "Both signs can remain compatible",
    "Pair in physical rank order",
    "Score bound × 10³",
)
plot(z.case, 1e3 * z.hi, "Upper", 0, "o", ms=2.7)
plot(z.case, 1e3 * z.lo, "Lower", 1, "s", ms=2.7)
zero(a)
legend(a, 2)
a = pan(
    3,
    "A restrictive class can fail first",
    "Pair in physical rank order",
    "Least residual × 10³",
)
plot(z.case, 1000 * z.narrow_eps, "[0.5, 1.5]", 1, "o", ms=3.3)
zero(a)
end(
    "Axial spin energy is proportional to the square of the magnetic quantum number. A uses only energy. B shows the lower endpoint for each of 86 neighboring comparisons, colored by the full interval. B–C use normalized curvature from 0.2 to 6 with two moments. D tests the narrower default range. The design grid is descriptive."
)
h.start(4, "Value and limits of slope information")
z = D("design")
a = pan(
    0,
    "Exact placement on the four-cell pair",
    "Number of added probes",
    "Score width × 10³",
)
for i, k in enumerate(["optimal", "greedy", "uniform", "widest"]):
    r = z[z.scheme == k]
    plot(r.n, r.width * 1e3, k.title(), i, ["o-", "s--", "^-.", "x:"][i], ms=3)
legend(a, 2)
a = pan(
    1,
    "How noise affects an active probe",
    "Fraction of gap traversed",
    "Width removed × 10⁴",
)
z = D("probe_grid").query("case==0 and gap==1")
for i, (k, r) in enumerate(z.groupby("noise")):
    plot(r.u, r.gain * 1e4, "±" + str(k), i, ["-", "--", ":"][i])
    a.fill_between(
        r.u, (r.initial - r.upper) * 1e4, r.gain * 1e4, alpha=0.15, color=colors[i]
    )
    plot(r.u, (r.initial - r.upper) * 1e4, "_outer" + str(k), i, ":", lw=0.45)
legend(a)
a = pan(2, "Simultaneous sharpness", "Refinement exponent j", "Diameter / upper bound")
z = D("joint_noise")
for i, j in enumerate([0, 2, 9]):
    r = z[z.ratio == j]
    plot(r.j, r.relative, "4ε/h = " + str(j), i, ["o-", "s--", "^:"][i], ms=2.8)
legend(a, 1, "lower right")
a = pan(
    3,
    "Targeted observations on 30 graphs",
    "Number of slope observations",
    "Median width × 10⁶",
)
z = D("graph_probes")
rr = z[z.noise == 0].groupby("design").width.median()
plot(range(5), rr.loc[["0", "1", "3", "8", "all"]] * 1e6, "Exact responses", 0, "o-")
plot(
    [3, 4],
    1e6 * z[z.noise > 0].groupby("design").width.median().loc[["8", "all"]],
    "±0.0001",
    1,
    "s--",
)
cats(a, ["0", "1", "3", "8", "All"])
legend(a)
end(
    "A compares planned and sequential placements at quadratic responses. B brackets the gain by an inner polygon and its dual correction. C holds the ratio of observation error to mesh fixed as the mesh shrinks. D uses each graph’s planted top and runner-up to select knots, an oracle design."
)

h.start(5, "Sampling error and additional equilibrium data")
a = pan(
    0, "Compatibility of count perturbations", "Draws per state", "Accepted out of 100"
)
d = D("sample")
for i, k in enumerate(["C", "F"]):
    r = d[d["mode"] == k]
    plot(r.N, r.admissible, ["Exact KKT", "Residual ≤ 0.003"][i], i, ["o-", "s--"][i])
a.set_xscale("log")
legend(a)
a = pan(
    1, "Recovery and unique identification", "Draws per state", "Systems out of 100"
)
plot(r.N, r.hit, "Planted score hits", 0, "o-")
plot(r.N, r.unique, "F unique top", 1, "s--")
a.set_xscale("log")
legend(a)
a = pan(2, "Adding energy-only equilibria", "Additional states", "Score width × 10³")
r = D("additional_equilibria")
plot(r.extra, r.inner * 1e3, "Attained", 0, "o-")
plot(r.extra, r.outer * 1e3, "Outer bound", 1, "--")
a.set_ylim(0, 13.5)
legend(a)
a = pan(
    3,
    "Probe count and top ambiguity",
    "Slope observations",
    "Possible leaders across 30 graphs",
)
r = D("graph_probes")
q = r[r.noise == 0].groupby("design").possible.sum()
plot(range(5), q.loc[["0", "1", "3", "8", "all"]], "Targeted", 2, "o-")
cats(a, ["0", "1", "3", "8", "All"])
a.set_ylim(29, 34)
a.set_yticks([30, 31, 32, 33])
end(
    "A–B replay 100 paths per count depth across three graphs. Recovery under the planted score differs from unique identification using noisy stationarity. C adds four-level energy-only equilibria, starting with a uniform control. Inner and outer widths nearly coincide. D counts jointly possible tops using targeted oracle responses."
)
h.index()
