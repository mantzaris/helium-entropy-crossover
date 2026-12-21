"""Physical Review E. Coordinates and captions accompany every panel."""

from phase4_core import *
from charts import Gallery, colors, marks, legend, zero

root = Path(os.getenv("P4_TABLES", S)) / "mathematics/phase4"
out = Path(os.getenv("P4_ART", root))
names = ["Spline", "Chebyshev", "RBF"]


class Plot(Gallery):
    def D(self, n):
        p = root / "results" / (n + ".csv")
        self.sources[n] = sha(p)
        return read(p)


g = Plot(out, "MATH-P4")
g.start(1, "Can a common generator account for the fitted decline?")
allb = g.D("bounds").query("P!=250 and mask=='raw' and selected==1")
a = allb.query("box=='default' and mult==1").sort_values("lower").copy()
a["rank"] = np.arange(len(a)) + 1
ax = g.panel(
    0,
    "Highest qualifying peak on each path",
    "Rank by lower bound",
    "Lower bound × 10⁴",
)
zero(ax)
for i, k in enumerate(FAMILIES):
    x = a[a.method == k]
    g.draw(x["rank"], x.lower * 1e4, names[i], i, marks[i], ms=4.1)
ax.set_yscale("symlog", linthresh=1)
ax.set_yticks([-100, -10, -1, 0, 1, 3], ["−100", "−10", "−1", "0", "1", "3"])
ax.set_ylim(-230, 6)
legend(ax, 1, "lower right")
ax = g.panel(
    1,
    "Sensitivity to both TV budgets",
    "Multiplier of each reported radius",
    "Positive lower bounds / 61",
)
for i, (key, title) in enumerate([("default", "[0.5, 1.5]"), ("wide", "[0.2, 6]")]):
    d = allb[allb.box == key].groupby("mult").protected.sum()
    g.draw(d.index, d, title, 2 + i, marks[i] + "-")
    for t, v in d.items():
        ax.annotate(
            str(v),
            (t, v),
            xytext=(0, 5),
            textcoords="offset points",
            ha="center",
            fontsize=7,
        )
ax.set_xticks([1, 1.25, 1.5, 2])
ax.set_ylim(0, 52)
legend(ax, 1, "lower left")
ax = g.panel(2, "Shared 0.40 to 0.45 K examples", "Pressure (atm)", "Lower bound × 10⁴")
for i, k in enumerate(FAMILIES):
    x = a[(a.method == k) & a.P.isin([1400, 1500, 2000])]
    g.draw(x.P / 100, x.lower * 1e4, names[i], i, marks[i], ms=6, alpha=0.88)
ax.set_xticks([14, 15, 20])
ax.set_xlim(13.5, 20.5)
ax.set_ylim(0, 2.05)
legend(ax, 3, "lower center")
ax = g.panel(
    3, "What the TV balls allow", "Rank by negative witness", "Signed example × 10⁴"
)
u = (
    g.D("two_sided")
    .query("box=='default' and slack<1e-8 and both==True")
    .sort_values("negative_test")
)
zero(ax)
for key, title, i in [("positive_test", "Rise", 2), ("negative_test", "Fall", 1)]:
    g.draw(range(1, len(u) + 1), 1e4 * u[key], title, i, marks[i], ms=4)
ax.set_yscale("symlog", linthresh=1)
ax.set_yticks(
    [-100, -10, -1, 0, 1, 10, 100], ["−100", "−10", "−1", "0", "1", "10", "100"]
)
ax.set_xticks([1, 5, 10, 15, 20])
ax.set_ylim(-350, 450)
legend(ax, 2, "lower right")
g.finish(
    "A and C show lower bounds on the dimensionless later-minus-peak trace entropy over separate native TV balls under curvature [0.5, 1.5]. Two paths have no eligible peak. B counts strict positive bounds across the two curvature boxes. D gives constructive examples of both signs for the 20 other pairs, with no inverse moment constraints. A and D use a symmetric log scale beyond one plotted unit. Shared pressure rows are dependent."
)

g.start(2, "What changes along the 2.50 atm path?")
p = g.D("phases")
for j, key in enumerate(["rise", "fall"]):
    z = p[p.phase == key].set_index("method").loc[FAMILIES]
    ax = g.panel(
        j,
        (
            "From 0.50 K to the score peak"
            if j == 0
            else "From the score peak to 0.90 K"
        ),
        "Representation",
        "Generator / total change (%)",
    )
    ax.axhline(100, c="#9cafbd", ls=":", lw=1.1)
    for i, (a0, b0) in enumerate(
        [
            ("generator_first", "Generator first"),
            ("generator_last", "Generator last"),
            ("generator", "Mean"),
        ]
    ):
        g.draw(
            np.arange(1, 4),
            z[a0] / z.total * 100,
            b0,
            [0, 1, 3][i],
            ["o", "s", "x"][i],
            ms=5.2 if i < 2 else 6,
            mew=1.1,
            fillstyle="none",
        )
    ax.set_xticks([1, 2, 3], names)
    ax.set_xlim(0.6, 3.4)
    ax.set_ylim((72, 110) if j == 0 else (97.5, 113))
    legend(ax, 2, "upper center")
ax = g.panel(
    2, "Same two saved forward states", "Representation", "Fixed difference × 10⁵"
)
z = g.D("actual_forward_order").query("selected==1")
for i, (k, l) in enumerate([("default", "[0.5, 1.5]"), ("wide", "[0.2, 6]")]):
    a = z[z.box == k].set_index("method").loc[FAMILIES]
    g.draw(np.arange(1, 4), a.lower * 1e5, l, i, marks[i], ms=5.5)
zero(ax)
ax.set_xticks([1, 2, 3], names)
ax.set_xlim(0.6, 3.4)
ax.set_ylim(-0.1, 3.5)
legend(ax, 2, "upper center")
ax = g.panel(3, "Dependence on generator scale", "Representation", "Window maximum (K)")
a = g.D("gauge_phases").query("which=='r' and start==50")
for j, (k, c) in enumerate([("raw", 0.1), ("J", 0.1), ("J", 0.3)]):
    b = a[(a.gauge == k) & np.isclose(a.cap_factor, c)].set_index("method")
    if len(b) == 0:
        continue
    g.draw(
        np.arange(1, 4),
        b.loc[FAMILIES].local_max_t / 100,
        "Raw" if j == 0 else "J, f = " + str(c),
        [0, 1, 3][j],
        ["o", "s", "x"][j],
        ms=5.5 if j != 2 else 7,
        fillstyle="none",
    )
ax.set_xticks([1, 2, 3], names)
ax.set_xlim(0.6, 3.4)
ax.set_ylim(0.40, 1.07)
legend(ax, 2, "upper center")
g.finish(
    "A and B report signed finite-difference ratios in the release normalization. The two component orders have the same total. C uses the normalized archived forward states at the raw maximum and the next 10 mK sample, with no coarse error budgets. D compares the sampled maximum within the 0.45–1.05 K window under alternative midpoint and chord normalizations (cap fraction f). Overlapping points denote agreement. These changes do not assign causal fractions."
)

g.start(3, "Matched substitute paths at two pressures")
coarse = g.D("refit_states")
dense = g.D("dense_refit_states")
for j, p in enumerate([250, 1500]):
    for i, (d, step) in enumerate([(coarse, 50), (dense, 10)]):
        a = d[
            (d.P == p)
            & (d.anchors == 12)
            & (d.iteration_cap == 24)
            & (d.step == "pass2")
        ]
        ax = g.panel(
            2 * j + i,
            f"{p / 100:.2f} atm, {step} mK grid",
            "Temperature (K)",
            "Score / accepted maximum",
        )
        for l, k in enumerate(FAMILIES):
            b = a[a.method == k]
            g.draw(
                b.t / 100,
                b.score / b.score.max(),
                names[l],
                l,
                marks[l] + "-" if i == 0 else "-",
                ms=3,
                lw=1.35,
            )
            if b.score.isna().sum():
                g.draw(
                    b.loc[b.score.isna(), "t"] / 100,
                    np.full(b.score.isna().sum(), -0.04),
                    "Missing " + names[l].lower(),
                    l,
                    "x",
                    ms=5,
                )
        ax.set_ylim(-0.095, 1.34)
        ax.set_xlim(0.07, 1.23)
        legend(ax, 3 if a.score.notna().all() else 2, "upper center")
g.finish(
    "New local solver experiments, with 12 training anchors, two 24-iteration passes per start and two block refinements. Each panel divides the fitted score by that path's maximum. Lines join consecutive samples only. Crosses mark missing states below zero. Changing the grid also changes the span of five-state blocks. These fits are separate from the supplied survey."
)
g.index()
