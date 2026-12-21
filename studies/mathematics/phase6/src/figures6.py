"""PRE composites. Plot only derived results, no original probability arrays."""

from graphic import *
from fractions import Fraction as Q

base = Path(__file__).resolve().parents[1]
out = Path(os.environ.get("ART6", base))


def frame(name):
    return pd.read_csv(base / "results" / (name + ".csv"))


def emit(f, j, title, desc, items, src):
    savefig(f, out, "MATH-P6-F0" + str(j), title, desc, items, src, "src/figures6.py")


def mark(a, x, y, st, color=navy, **kw):
    a.text(x, y, st, color=color, fontsize=8.8, **kw)


def spin():
    z = frame("spin_intervals")
    f, (a, b, c, d) = fig(5.24)
    tags = ["reversible", "protected", "tie"]
    colors = [cyan, red, muted]
    head(a, "A", "Effect of the equilibrium constraints", None)
    counts = []
    for i, (y, scope) in enumerate([(1, "pair"), (0, "all")]):
        l = 0
        for k, col in zip(tags, colors):
            n = int((z[scope + "_tag"] == k).sum())
            a.barh(
                y,
                n,
                left=l,
                height=0.53,
                color=col,
                edgecolor="white",
                label=k.capitalize() if not i else None,
            )
            mark(
                a,
                l + n / 2 if n > 2 else l + n + 1.9,
                y,
                str(n),
                "white" if n > 2 else muted,
                ha="center",
                va="center",
                weight="bold",
            )
            l += n
            counts.append(dict(scope=scope, category=k, n=n))
    a.set(
        yticks=[0, 1],
        yticklabels=["All 87", "Pair only"],
        ylim=(-0.48, 2.02),
        xlim=(0, 92),
        xlabel="Adjacent comparisons (86 total)",
    )
    a.legend(loc="upper left", ncol=3, handlelength=0.85, columnspacing=1, fontsize=8)
    head(b, "B", "Room for reversal shrinks", None)
    for state, col, sym in [
        ("stable", cyan, "o"),
        ("lost", red, "^"),
        ("protected", blue, "s"),
    ]:
        g = (
            z[z.changed]
            if state == "lost"
            else z[(z.pair_tag == ("reversible" if state == "stable" else state))]
        )
        if state == "stable":
            g = g[~g.changed]
        b.scatter(
            g.pair_lo * 1000,
            g.all_lo * 1000,
            s=18,
            marker=sym,
            facecolor="none" if sym == "s" else col,
            edgecolor=col,
            alpha=0.85,
            lw=0.75,
        )
    zero(b)
    zero(b, True)
    b.set(
        xlabel="Pair lower endpoint  (×10⁻³)", ylabel="All 87 lower endpoint  (×10⁻³)"
    )
    for ix, xy in [(50, (5, -14)), (68, (-24, 9))]:
        r = z.iloc[ix]
        b.annotate(
            str(ix),
            (1e3 * r.pair_lo, 1e3 * r.all_lo),
            xytext=xy,
            textcoords="offset points",
            weight="bold",
            fontsize=8,
            arrowprops=dict(arrowstyle="-", lw=0.7, color=navy),
        )
    b.set_ylim(bottom=1000 * z.all_lo.min() - 0.34, top=1000 * z.all_lo.max() + 0.42)
    for ax, ix, lab, verb in [
        (c, 50, "C", "retains both signs"),
        (d, 68, "D", "becomes protected"),
    ]:
        head(ax, lab, "Case " + str(ix) + " " + verb, "x")
        zero(ax, True)
        r = z.iloc[ix]
        for y, scope, col in [
            (1, "pair", muted),
            (0, "all", cyan if ix == 50 else red),
        ]:
            l, h = [r[scope + "_" + s] * 1000 for s in ["lo", "hi"]]
            ax.plot([l, h], [y, y], "-o", lw=3.4, color=col, markersize=5)
            mark(
                ax,
                (l + h) / 2,
                y + 0.22,
                f"[{marker(l)}, {marker(h)}]",
                col,
                ha="center",
                va="center",
                weight="bold",
            )
        ax.set(
            yticks=[0, 1],
            yticklabels=["All 87", "Pair only"],
            xlabel=r"$S_G(p_i)-S_G(p_{i+1})$  (×10⁻³)",
            ylim=(-0.42, 1.63),
        )
        ax.margins(x=0.12)
    emit(
        f,
        1,
        "Common equilibrium constraints in the spin ensemble",
        "87 spin-3/2 tables, 86 adjacent pairs in decreasing Shannon order. Curvature [0.2, 6]. B omits permutation ties. Circles keep both signs, triangles lose the reversal, open squares remain protected. C and D give outer endpoints rounded to plot precision. Inner uncertainty below 1.1e-9 score units. One reversing function may be chosen per comparison.",
        [
            ("A", pd.DataFrame(counts)),
            ("B", z[z.pair_tag != "tie"]),
            ("C", z.iloc[[50]]),
            ("D", z.iloc[[68]]),
        ],
        "results/spin_intervals.csv",
    )


def paths():
    x = frame("path_checks")
    z = x[x.pct == 100].copy()
    cases = frame("selection").query("P!=250")
    z["decision"] = np.select(
        [z.next_lower > 1e-12, z.excluded, z.common > 1e-12],
        ["Next sample", "Further rival", "Shared witness"],
        default="Separate only",
    )
    k = cases.merge(
        z[["P", "method", "decision", "peak"]],
        how="left",
        on=["P", "method"],
        validate="one_to_one",
    )
    k.decision = k.decision.fillna("No peak")
    f = plt.figure(figsize=(8.4, 5.75), layout="constrained")
    gs = f.add_gridspec(2, 2, height_ratios=[0.78, 1.12])
    a = f.add_subplot(gs[0, :])
    b = f.add_subplot(gs[1, 0])
    c = f.add_subplot(gs[1, 1])
    f.get_layout_engine().set(wspace=0.12, hspace=0.095, w_pad=0.08, h_pad=0.075)
    head(a, "A", "Selected coarse maximum by pressure and representation", None)
    methods = ["rbf", "chebyshev", "bspline"]
    p = sorted(k.P.unique())
    for name, col, mark0 in [
        ("Next sample", red, "s"),
        ("Further rival", gold, "D"),
        ("Shared witness", cyan, "o"),
        ("Separate only", blue, "^"),
        ("No peak", muted, "x"),
    ]:
        g = k[k.decision == name]
        a.scatter(
            [p.index(v) for v in g.P],
            [methods.index(v) for v in g.method],
            s=75,
            c=col,
            marker=mark0,
            label=f"{name} ({len(g)})",
        )
    a.set(
        xticks=range(21),
        xticklabels=[f"{i / 100:g}" for i in p],
        xlabel="Pressure (atm)",
        yticks=range(3),
        yticklabels=["RBF", "Chebyshev", "Spline"],
        ylim=(-0.57, 3.55),
        xlim=(-0.6, 20.6),
    )
    a.legend(
        loc="upper center",
        ncol=5,
        columnspacing=1.15,
        handletextpad=0.25,
        fontsize=8.2,
        markerscale=0.76,
    )
    head(b, "B", "Two exclusions missed by the next step")
    t = frame("all_competitors")
    pick = []
    for P, m, name, col, sym in [
        (600, "chebyshev", "6 atm · Chebyshev", blue, "o"),
        (1600, "bspline", "16 atm · spline", red, "^"),
    ]:
        g = t[(t.pct == 100) & (t.method == m) & (t.P == P)].copy()
        pick.append(g)
        b.scatter(
            g.rival / 100, g.rival_floor * 1e3, marker=sym, s=19, color=col, label=name
        )
        r = g.loc[g.rival_floor.idxmax()]
        b.scatter(
            r.rival / 100,
            r.rival_floor * 1e3,
            facecolor="none",
            edgecolor=col,
            lw=1.2,
            s=93,
        )
    zero(b)
    b.set(
        xlabel="Accepted rival temperature (K)", ylabel="Rival advantage bound  (×10⁻³)"
    )
    b.legend(loc="lower center", fontsize=8)
    head(c, "C", "How many peak locations survive?")
    v = frame("sensitivity")
    for key, col, sym, lab in [
        ("next_forced", muted, "o", "Next step"),
        ("excluded", red, "s", "Full path"),
    ]:
        y = 61 - v[key]
        c.plot(v.pct, y, marker=sym, color=col, ms=6, label=lab)
    c.plot(v.pct, v.shared, "D--", color=cyan, ms=4, label="One function")
    c.set(
        xlabel="Native TV radius used (%)",
        ylabel="Remaining paths out of 61",
        xticks=v.pct,
        yticks=range(15, 22),
        ylim=(14.55, 22.7),
    )
    c.legend(
        loc="upper left",
        ncol=3,
        fontsize=7.8,
        columnspacing=0.9,
        handlelength=1.6,
        handletextpad=0.4,
    )
    emit(
        f,
        2,
        "Full paths versus next samples",
        "Peak-location feasibility in independent TV balls. 21 pressures, 63 paths, 61 selected maxima. A and B use nominal radii. Next and further denote exclusions. Circles around extrema in B identify the strongest rigorous rival. A negative bound alone is inconclusive. C includes all accepted rivals, no temperature interpolation. Lines connect sensitivity runs. No common equilibrium requirement.",
        [("A", k), ("B", pd.concat(pick)), ("C", v)],
        "results/{selection,path_checks,all_competitors,sensitivity}.csv",
    )


def conflicts():
    f, (a, b, c, d) = fig(5.15)
    head(a, "A", "Two feasible curvature profiles")
    arr = json.loads((base / "results/curvature.json").read_text())
    items = []
    for label, col, name, sty in [
        ("common", cyan, "Shared on 17", "-"),
        ("separate", blue, "2 atm exception", "--"),
    ]:
        q = arr[label]["pieces"]
        xs = [float(Q(k[0])) for k in q] + [1.0]
        ys = [float(Q(k[2])) for k in q] + [float(Q(q[-1][2]))]
        items.append(pd.DataFrame(dict(rule=label, x=xs, k=ys)))
        a.step(
            np.array(xs) * 1000, ys, where="post", color=col, label=name, ls=sty, lw=2
        )
    a.set(
        xlim=(-0.1, 20),
        ylim=(0.3, 1.99),
        yticks=[0.5, 1, 1.5],
        xlabel="Probability  (×10⁻³)",
        ylabel="Curvature",
    )
    a.legend(
        loc="upper left", fontsize=8.4, ncol=2, handlelength=1.7, columnspacing=1.1
    )
    head(b, "B", "Each fails on the other path", "x")
    z = frame("path_checks")
    z = z[
        (z.pct == 100)
        & (
            ((z.method == "chebyshev") & (z.P == 200))
            | ((z.method == "bspline") & (z.P == 500))
        )
    ]
    for i, (col, key, lab) in enumerate(
        [(cyan, "common", "Shared"), (blue, "separate", "Separate")]
    ):
        y = np.array([1, 0]) + (0.145 if not i else -0.145)
        b.barh(y, z[key] * 1e6, height=0.235, color=col, label=lab)
        for j, v in zip(y, z[key] * 1e6):
            mark(
                b,
                v + np.sign(v) * 6,
                j,
                f"{v:+.1f}".replace("-", "−"),
                col,
                ha="left" if v > 0 else "right",
                va="center",
            )
    b.set(
        yticks=[0, 1],
        yticklabels=["5 atm\nspline", "2 atm\nChebyshev"],
        ylim=(-0.46, 1.9),
        xlabel="Worst peak lead  (×10⁻⁶)",
    )
    left = min(0, z.common.min(), z.separate.min()) * 1e6
    right = max(0, z.common.max(), z.separate.max()) * 1e6
    b.set_xlim(left - 0.29 * (right - left), right + 0.25 * (right - left))
    zero(b, True)
    b.legend(loc="upper left", ncol=2, fontsize=8.2, handlelength=1.05)
    curves = frame("conflict_curves")
    costs = frame("conflicts")
    for axis, pct, letter, label in [
        (c, 100, "C", "100% radii · 4 to 1"),
        (d, 90, "D", "90% radii · 25 to 7"),
    ]:
        head(axis, letter, label)
        g = curves[curves.pct == pct]
        x = g.x * 1000
        y = g.hinge
        for m, col in [(y >= 0, cyan), (y <= 0, red)]:
            axis.fill_between(x, y, 0, where=m, color=col, alpha=0.31, interpolate=True)
        axis.plot(x, y, color=navy, lw=1.3)
        zero(axis)
        lim = costs[(costs.pct == pct) & costs.used].ceiling.item()
        axis.set(xlim=(0, 30), xlabel="Probability  (×10⁻³)", ylabel="Weighted hinge")
        axis.margins(y=0.22)
        mark(
            axis,
            0.98,
            0.07,
            "Upper bound ≈ " + marker(1e6 * lim) + " × 10⁻⁶",
            red,
            ha="right",
            transform=axis.transAxes,
            weight="bold",
        )
    emit(
        f,
        3,
        "An exclusion for a shared rule",
        "A shows the low-probability segment of the normalized witnesses. B uses all accepted competitors, inward TV radii and peak minus rival. C and D show the average weighted hinge at outward radii on a plotting grid of 0.00025 in probability. Labels use the rational area calculation at every knot. A negative bound excludes tied peaks. The 90% comparison uses two different splines.",
        [
            ("A", pd.concat(items)),
            ("B", z),
            ("CD", curves),
            ("CD bounds", costs[costs.used]),
        ],
        "results/{conflict_curves,conflicts,path_checks}.csv and curvature.json",
    )


def design():
    f, (a, b, c, d) = fig(5.1)
    z = frame("probe_optima")
    head(a, "A", "Exact readings on four cells")
    g = z[z.example == "four"]
    a.plot(g.k, g.decimal * 1e3, "o-", color=cyan)
    a.set(
        xlabel="Additional derivative readings",
        ylabel="Worst width  (×10⁻³)",
        xticks=np.arange(0, 17, 4),
    )
    head(b, "B", "Effect of endpoint balance")
    h = z[z.example == "balance"].iloc[:9].copy()
    h["uncentered"] = [0.04 / (k // 2 + 1) + 0.04 / (k - k // 2 + 1) for k in h.k]
    b.plot(h.k, h.uncentered * 1e3, "s--", color=muted, label="Ignoring balance")
    b.plot(h.k, h.decimal * 1e3, "o-", color=red, label="Centered optimum")
    b.set(
        xlabel="Additional derivative readings",
        ylabel="Worst width  (×10⁻³)",
        xticks=range(9),
    )
    b.legend()
    er = json.loads((base / "results/exact_review.json").read_text())
    u = pd.DataFrame(
        dict(
            which=["Neither", "First", "Second", "Both"],
            width=[float(Q(v)) for v in er["complement"]],
        )
    )
    head(c, "C", "Two complementary probes")
    c.bar(u.which, u.width * 1000, color=[muted, cyan, muted, blue], width=0.64)
    for i, t in enumerate(u.width):
        mark(c, i, t * 1000 + 1.2, f"{t * 1000:.2f}", ha="center")
    c.set(
        ylabel="Worst width  (×10⁻³)", ylim=(0, 55), xlabel="Readings at 0.15 and 0.85"
    )
    head(d, "D", "Allocating 64 new readings")
    v = pd.DataFrame(
        dict(i=np.arange(len(er["dense_allocation"])), n=er["dense_allocation"])
    )
    v["left"] = [0] + [i / 20 for i in range(2, 19)]
    v["right"] = [i / 20 for i in range(2, 19)] + [1]
    v["active"] = (v.i != 0) & (v.i != len(v) - 1)
    for k, c0, name in [(True, cyan, "Nonzero count"), (False, red, "Zero count")]:
        w = v[v.active == k]
        d.bar(
            (w.left + w.right) / 2,
            w.n,
            width=(w.right - w.left) * 0.84,
            color=c0,
            label=name,
        )
    d.set(
        xlabel="Probability gap",
        ylabel="Probes allocated",
        xlim=(-0.015, 1.015),
        ylim=(0, 11.35),
        yticks=[0, 2, 4, 6, 8],
    )
    d.legend(
        ncol=2, columnspacing=1.1, handlelength=1.2, fontsize=8.1, loc="upper center"
    )
    emit(
        f,
        4,
        "Planning derivatives with endpoint balance",
        "Exact derivative observations, symmetric curvature [0.5,1.5], initially quadratic readings. A uses the four-cell tables. B uses (0.9,0.1) versus (0.5,0.5). C uses two fixed probes on a different three-cell pair. D uses B with 17 interior grid points from 0.10 through 0.90. Widths are in normalized trace score units. No observation noise.",
        [("A", g), ("B", h), ("C", u), ("D", v)],
        "results/probe_optima.csv and exact_review.json",
    )


if __name__ == "__main__":
    spin()
    paths()
    conflicts()
    design()
