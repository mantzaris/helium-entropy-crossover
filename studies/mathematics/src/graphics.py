from charts import *
from certificates import pair, example, primitive, deriv
from fractions import Fraction as F


def gallery(out):
    H = Gallery(out, "MATH")
    panel = H.panel
    plot = H.draw
    D = H.D
    end = H.finish
    H.start(1, "The same derivatives allow opposite rankings")
    r = D("fixtures")
    p, q = np.array(pair(), float)
    ax = panel(0, "Two constrained tables", "Outcome index", "Probability")
    for j, (v, n) in enumerate(
        [(p, "p   mean 0.875, second 1.50"), (q, "q   mean 0.875, second 1.75")]
    ):
        plot(range(4), v, n, j, ["o-", "s--"][j])
    ax.set_xticks(range(4))
    legend(ax)
    ax = panel(1, "One shared curvature per sign", "Probability × 32", "Curvature")
    for k, s in enumerate([1, -1]):
        seg = example(s)
        plot(
            np.arange(20),
            [float(u[2]) for u in seg[:20]],
            "positive" if s == 1 else "negative",
            k,
            ["-", "--"][k],
            drawstyle="steps-post",
        )
    ax.set_ylim(0.38, 1.98)
    legend(ax, 2, "upper center")
    ax = panel(
        2, "Common slopes at all observed knots", "Probability × 32", "Derivative"
    )
    for i, b in enumerate([1, -1]):
        XX = [F(j, 32) for j in range(19)]
        plot(
            range(19),
            [float(deriv(x, example(b))) for x in XX],
            ["positive", "negative"][i],
            i,
            ["-", "--"][i],
        )
    knots = np.sort(np.r_[p, q]) * 32
    plot(knots, 0.5 - knots / 32, "observed", 4, "o")
    legend(ax)
    ax = panel(
        3,
        "Constructive lower and upper witnesses",
        "Sign of perturbation",
        r"$2048\,[S(p)-S(q)]$",
    )
    for k, mode in enumerate(["simple", "sharp"]):
        z = r.query('case==@mode and state=="p"')
        plot(
            z.sign,
            [float(F(a)) * 2048 for a in z.difference],
            ["two-pair witness", "sharp extremizer"][k],
            k,
            ["o-", "s--"][k],
        )
    ax.set_xticks([-1, 0, 1])
    zero(ax)
    legend(ax)
    end(
        "A common generator for each sign preserves every sampled slope. The simple perturbation gives ±1/2048. Moving excess curvature in all four contrast gaps attains ±1/512 under the fixed derivatives. These are exact constructed examples."
    )
    H.start(2, "An upper tail shifts a level. Interior gaps change order.")
    a = D("anchors")
    d = D("mesh")
    t = D("fixtures")
    ax = panel(
        0, "Tail extensions of the same observed rule", "Probability", "Curvature"
    )
    for k, z in enumerate([0.5, 1.5]):
        plot(
            [0, 0.4, 0.7, 1],
            [1, z, 2 - z, 2 - z],
            ["late excess", "early excess"][k],
            k,
            ["-", "--"][k],
            drawstyle="steps-post",
        )
    ax.axvline(0.4, color=colors[4], ls=":")
    legend(ax, 2)
    ax.set_ylim(0.38, 1.94)
    ax = panel(
        1, "Independent scores overlap", "State-specific tail position", "Raw score"
    )
    for i, n in enumerate(["p", "q"]):
        v = t.query('case=="tail" and state==@n')
        plot(v.sign, [float(F(z)) for z in v.score], n, i, ["o-", "s--"][i])
    legend(ax)
    ax.set_xticks([-1, 0, 1], ["late", "centered", "early"])
    ax = panel(
        2, "Anchoring leaves interior ambiguity", "Common cap", "Anchored contrast"
    )
    plot(a.a, a.minJ, "minimum", 0, "o-")
    plot(a.a, a.maxJ, "maximum", 1, "s--")
    zero(ax)
    legend(ax)
    ax = panel(3, "One unresolved gap leaves a floor", "Subdivisions", "Contrast width")
    for j, (key, v) in enumerate(d.groupby("design")):
        plot(v.n, v.width, key, j, ["o-", "s--", "^:"][j])
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    legend(ax)
    end(
        "Top panels use the mean-only pair. A shared tail translates both scores equally. Bottom panels use the quadratic-moment pair and fixed slopes. Targeting gaps with nonzero count differences contracts uncertainty faster than uniform subdivision."
    )
    H.start(3, "A possible pairwise winner can lose every joint contest")
    a = D("joint")
    t = D("orders")
    z = D("protection")
    ax = panel(0, "Pairwise margins", "Rival", "Maximum advantage × 10⁴")
    for j in range(3):
        u = a.query("state==@j and rival<3")
        plot(u.rival + 0.055 * (j - 1), 1e4 * u.margin, ["A", "S", "B"][j], j, marks[j])
    ax.set_xticks(range(3), ["A", "S", "B"])
    ax.set_ylim(-1, 8)
    zero(ax)
    legend(ax, 3)
    ax = panel(
        1, "One generator against both rivals", "Candidate", "Joint margin × 10⁴"
    )
    u = a.query("rival==3")
    plot(u.state, u.margin * 1e4, "margin", 0, "o", ms=6)
    ax.set_xticks(range(3), ["A", "S", "B"])
    zero(ax)
    ax = panel(2, "All six permutations", "Best to worst", "Order margin × 10⁴")
    plot(range(6), t.margin * 1e4, "permutations", 2, "D")
    ax.set_xticks(range(6), ["ASB", "ABS", "SAB", "SBA", "BAS", "BSA"])
    zero(ax)
    ax = panel(
        3,
        "Stationarity can protect an order",
        "Additional information",
        "Upper contrast × 10³",
    )
    plot([0, 1], [1e3 / 512, z.dual.iloc[0] * 1e3], "bounds", 1, "o-")
    ax.set_xticks([0, 1], ["curvature only", "with moments"])
    zero(ax)
    end(
        "The middle concatenation S beats A and B separately but cannot beat their average. Four strict orders are possible. Panel D uses a different incomparable pair. Its certified upper bound changes sign after adding the observed optimality constraints."
    )
    H.start(4, "Which assumptions identify the winner?")
    a = D("cone")
    v = D("path")
    r = D("paths")
    t = D("counts")
    ax = panel(
        0, "Latent gradients and KKT slack", "Residual tolerance", "Full width × 10³"
    )
    for i, (m, z) in enumerate(
        a.query("tol==1.e-10 or tol==1.e-11 or tol==0").groupby("m")
    ):
        zz = z.groupby("eps").lower.mean()
        plot(zz.index, 2e3 * zz, f"m={m:g}", i, marks[i] + "-", ms=3)
    ax.set_xscale("symlog", linthresh=1e-8)
    ax.set_ylim(-5, 130)
    legend(ax, 3, "upper left")
    ax = panel(
        1,
        "A discrete coupling can enforce an order",
        "Squared slope budget × 10³",
        "Best contrast",
    )
    plot(v.budget * 1e3, v.maximum, "full domain", 0)
    plot(v.budget * 1e3, v.observed_maximum, "observed, centered", 1, "--")
    zero(ax)
    legend(ax)
    ax = panel(2, "Known slopes protect many pairs", "Levels", "Mean forced pairs (%)")
    for j, (k, g) in enumerate(r.groupby("k")):
        u = g.groupby("n").forced.mean()
        plot(range(3), u * 100, ["one moment", "two moments"][j], j, marks[j] + "-")
    ax.set_xticks(range(3), ["8", "32", "128"])
    legend(ax)
    ax = panel(
        3, "Recovery from counted states", "Multinomial total", "Top recovered (%)"
    )
    from scipy.stats import binomtest

    for i, (N, d) in enumerate(t.groupby("N")):
        a, b = binomtest(int(d.hit.sum()), len(d)).proportion_ci()
        plot([i, i], [a * 100, b * 100], "binomial interval", 4)
        plot([i], [d.hit.mean() * 100], "hit rate", 2, "o")
    ax.set_xticks(range(3), ["1,000", "10,000", "100,000"])
    ax.set_ylim(0, 103)
    end(
        "A uses the four-outcome example. B uses the two-tail family. C averages 60 paths per point, with fixed derivatives. D shows 100 count draws per total on three cycling graph systems. Exact binomial intervals are descriptive working intervals, conditional on pooling."
    )
    H.start(5, "Place derivative probes where the tables differ")
    a = D("probes")
    d = D("reserved_design")
    m = D("mesh")
    p = D("perturb")
    ax = panel(0, "Six derivative designs", "Probe design", "Remaining width × 10³")
    ix = [0, 1, 2, 4, 5, 6]
    plot(range(6), a.width.iloc[ix] * 1000, "width", 0, "o")
    ax.set_xticks(
        range(6), ["none", "tail", "best", "grid 4", "best 4", "extra p"], rotation=20
    )
    ax = panel(
        1,
        "A calibrated sign resolves strict order",
        "Probe class",
        "Possible strict winners",
    )
    plot([0, 1, 2, 3], a.possible.iloc[[0, 2, 5, 7]], "count", 1, "s")
    ax.set_xticks(range(4), ["none", "best", "best 4", "score"])
    ax.set_yticks([1, 2])
    ax.set_ylim(0.7, 2.3)
    ax = panel(2, "Probe capacity on 30 graph paths", "Path", "Removed bound × 10⁴")
    for i, (n, r) in enumerate(d.groupby("design")):
        plot(r.rep, r.worst_removed_capacity * 1e4, n, i, marks[i], ms=3)
    legend(ax, 2)
    ax = panel(
        3,
        "After reoptimizing perturbed moments",
        "Maximum coordinate perturbation",
        "Opposite signs (%)",
    )
    z = p.groupby("radius").opposite.mean()
    plot(z.index, 100 * z, "reversals", 2, "o-")
    ax.set_xscale("log")
    ax.set_ylim(0, 106)
    end(
        "Designs use a mathematical slope oracle. In C the quantity is reduction of a relaxed capacity bound, not a guaranteed gain in the graph problem. D uses 100 paired perturbations per radius. The generators can remain rank-reversing after the maximizing tables move."
    )
    H.start(6, "Helium separates a target from a fitted maximizer")
    d = D("archived")
    a = D("audit").iloc[0]
    e = D("helium")
    ax = panel(
        0, "A continuation moves the maximum", "Temperature (K)", "Raw archived score"
    )
    plot(d.t / 100, d.original, "original", 0)
    plot(d.t / 100, d.shifted, "forced 0.90 K", 1, "--")
    legend(ax)
    ax = panel(1, "Two cost baselines", "Generator path", "Penalty × 10⁶")
    plot(
        range(4),
        np.array([a.archived_cost, a.domain_cost, a.enlarged_best, a.forced_cost])
        * 1e6,
        "cost",
        2,
        "D",
        ms=5,
    )
    ax.set_xticks(range(4), ["original", "below cap", "best", "forced"])
    ax = panel(2, "The cap matters for anchoring", "Temperature (K)", "Anchored score")
    for j, col in enumerate([x for x in d if x.startswith("J_")]):
        plot(d.t / 100, d[col], col[2:], j, ["-", "--", ":"][j])
    ax.set_ylim(top=205)
    legend(ax, 3, "upper left")
    ax = panel(
        3, "A new bounded-curvature class", "Temperature (K)", "Min. residual × 10³"
    )
    for j, (k, v) in enumerate(e.groupby("kind")):
        v = v.sort_values("t")
        plot(
            v.t / 100,
            1e3 * v.epsilon,
            k.replace("stored_unit", "unit fit"),
            j,
            ["-", "--"][j],
        )
    legend(ax)
    end(
        "The penalty below the cap is part of the original cost. A different continuation family gives the lower baseline. Panel D uses self moments and unit-normalized copies of the stored solutions. Solver estimates do not imply compatibility with the archived generator family."
    )
    H.start(7, "Two limits on the precision of a score difference")
    a = D("noise_mesh")
    b = D("slope_trace")
    ax = panel(
        0, "Admissible derivative differences", "Probability argument", r"$d_1-d_2$"
    )
    zero(ax)
    for i, j in enumerate([3, 4, 5]):
        z = b[b.j == j]
        plot(z.x, z.slope_difference, rf"$\delta=1/{2**j}$", i, ["-", "--", "-."][i])
    ax.set_ylim(-0.18, 0.14)
    legend(ax, 3, "lower center")
    ax = panel(
        1,
        "With noisy slope observations",
        r"Error radius $\epsilon$",
        "Contrast diameter",
    )
    plot(a.eps, a.bound, "Upper bound", 0, "o-", ms=4)
    plot(a.eps, a["size"], "Construction", 1, "x--", ms=4)
    ax.set_xscale("log")
    ax.set_yscale("log")
    legend(ax)
    ax = panel(
        2,
        "Sharp coefficient for noise",
        r"$j$ with $\delta=2^{-j}$",
        r"Attained width / $\epsilon$",
    )
    plot(a.j, a.ratio, "Rational example", 0, "o-")
    plot(a.j, np.repeat(4.0, len(a)), "Limit", 1, "--")
    ax.set_ylim(2.45, 4.15)
    legend(ax, loc="lower right")
    ax = panel(
        3,
        "Sharp coefficient for mesh spacing",
        r"Number of levels $N$",
        r"Exact width / $(R h)$",
    )
    plot(a.N, a.mesh_ratio, "Exact slopes", 2, "^-")
    plot(a.N, np.repeat(0.5, len(a)), "Limit", 1, "--")
    ax.set_xscale("log")
    ax.set_ylim(0.481, 0.503)
    legend(ax, loc="lower right")
    end(
        "The two examples use uniform tables with different support sizes. Panels A–C vary the slope error with h equal to the square of twice the observation radius. D uses exact derivatives with a uniform mesh. Each constant is sharp separately as the dimensions increase. A large uncertainty in magnitude can coexist with a fixed sign."
    )
    H.index()
