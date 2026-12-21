"""Path-specific endpoint tests. Temperatures in K, heats in mJ per mole."""

import sys, json
from pathlib import Path
from itertools import product
from functools import lru_cache
import numpy as np, pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.interpolate import PchipInterpolator, CubicSpline
from numpy.polynomial import Polynomial as P, Chebyshev as Ch

sys.path[:0] = ["studies/phase9/cryogenics/src", "studies/phase9/shared"]
from liquid import recommended, tables, make, exact

etas = (0, 0.001, 0.005, 0.01)
starts = (0.4, 0.45, 0.5)
energies = (1.0, 2.0, 5.0, 10.0)
grid = list(product(starts, energies))
raw = tables()
truth = {k: make(*v) for k, v in raw.items()}
lo = max(t[0][0] for t in raw.values())
hi = min(t[0][-1] for t in raw.values())
rec = recommended()
# Polynomial approximation ONLY of the reference curve's cumulative integrals.
# Split on the log-spline break points. Direct quadrature cross-check below.
cuts = np.unique(np.r_[lo, rec.x[(rec.x > lo) & (rec.x < hi)], hi])


def primitive(j, n):
    vals = []
    s = 0.0
    for l, r in zip(cuts, cuts[1:]):
        p = Ch.interpolate(lambda x: x**j * rec(x), n, domain=[l, r]).integ(lbnd=l, k=s)
        vals.append(p)
        s = p(r)

    @lru_cache(200000)
    def val(x):
        if not lo <= x <= hi:
            raise ValueError("outside shared source support")
        return float(
            vals[min(np.searchsorted(cuts, x, side="right") - 1, len(vals) - 1)](x)
        )

    return val


F = primitive(0, 28)
M = primitive(1, 28)


def solve(g, l=lo, r=hi):
    if g(l) * g(r) > 0:
        raise ValueError("unbracketed within measured support")
    return brentq(g, l, r, xtol=2e-15)


@lru_cache(None)
def end(a, q):
    return solve(lambda t: F(t) - F(a) - q, a)


@lru_cache(None)
def distance(a, b, z):
    v = max(a, min(b, z))
    return M(a) + M(b) - 2 * M(v) + z * (2 * F(v) - F(b) - F(a))


def regions(a, b, x):
    boundary = [a] + [max(a, min((l + r) / 2, b)) for l, r in zip(x, x[1:])] + [b]
    return list(zip(boundary, boundary[1:], x))


def D(a, b, x):
    if len(x) == 1:
        return distance(a, b, x[0])
    return sum(distance(l, r, z) for l, r, z in regions(a, b, x))


@lru_cache(None)
def sites(a, q):
    b = end(a, q)

    def med(l, r):
        return end(l, (F(r) - F(l)) / 2)

    c = solve(lambda z: 2 * z - med(a, z) - med(z, b), a + 1e-7, b - 1e-7)
    return dict(
        median=(end(a, q / 2),),
        midpoint=((a + b) / 2,),
        fixed=(end(0.4, 5),),
        two=(med(a, c), med(c, b)),
    )


def bound(a, q, x, L=0.1, eta=0.001):
    b = end(a, q)

    def eq(t, sign):
        return (1 + sign * eta) * (F(t) - F(a)) + sign * L * D(a, t, x) - q

    left = solve(lambda t: eq(t, 1), a, b)
    if eq(hi, -1) < 0:
        return np.inf
    right = solve(lambda t: eq(t, -1), b, hi)
    return 1e3 * max(b - left, right - b)


def optimize(l, r, out, tag):
    # Each sublevel set in site location is an interval, from convexity of D
    # at both fixed endpoint offsets. Verify by independent feasibility inversion.
    def worst(z):
        return max(bound(a, q, (z,)) for a, q in grid)

    ans = minimize_scalar(
        worst, bounds=(l, r), method="bounded", options={"xatol": 2e-13}
    )
    z = min([l, r, ans.x], key=worst)

    def feasible(tau):
        left, right = l, r
        for a, q in grid:
            for s in (-1, 1):
                v = end(a, q) + s * tau / 1000
                if v > hi:
                    raise ValueError("requested test leaves measured support")
                h = F(v) - F(a)
                y = (s * (h - q) - 0.001 * h) / 0.1
                f = lambda z: distance(a, v, z) - y
                z = np.clip(end(a, h / 2), l, r)
                if f(z) > 0:
                    return None
                if f(l) > 0:
                    left = max(left, solve(f, l, z))
                if f(r) > 0:
                    right = min(right, solve(f, z, r))
                if left > right:
                    return None
        return left, right

    a0, b0 = 0, worst(z) + 1e-7
    assert feasible(b0)
    for _ in range(33):
        m = (a0 + b0) / 2
        if feasible(m):
            b0 = m
        else:
            a0 = m
    root = np.mean(feasible(b0))
    assert abs(worst(root) - b0) < 1e-7 and abs(worst(z) - b0) < 1e-5
    out.append(
        dict(
            domain=tag,
            low=l,
            high=r,
            site=root,
            scalar_site=z,
            lower_mK=a0,
            upper_mK=b0,
            worst_mK=worst(root),
        )
    )
    return root


def checked(s, a, q):
    # Historical endpoint via exact piecewise antiderivatives, no extrapolation.
    x, y = raw[s]
    b = solve(lambda t: exact(x, y, a, t) - q, a)
    assert abs(b - truth[s].final(a, q)) < 1e-11
    return b


checked = lru_cache(None)(checked)


def estimate(a, q, x, ratios, b):
    intervals = regions(a, hi, x)

    def energy(v):
        return sum(
            r * (F(max(l, min(u, v))) - F(l)) for r, (l, u, _) in zip(ratios, intervals)
        )

    if energy(hi) < q:
        return np.nan, 1000 * (energy(b) - q)
    return (solve(lambda v: energy(v) - q, a) - b) * 1000, 1000 * (energy(b) - q)


def run_folds(out):
    a, q = 0.4, 10.0
    z0 = end(a, q / 2)
    results = []
    for s, t in truth.items():
        others = [i for i in truth if i != s]
        b = checked(s, a, q)
        fit = lambda v: sum(exact(*raw[j], a, v) for j in others) / 2
        ratio = lambda z: t(z) / (0.5 * sum(truth[j](z) for j in others))
        for tag, f, z, R in [
            ("adaptive", fit, solve(lambda v: fit(v) - q / 2, a), ratio),
            ("fixed_site", fit, z0, ratio),
            ("fixed_curve", lambda v: F(v) - F(a), z0, lambda z: t(z) / rec(z)),
        ]:
            for eta in (-1, *etas):
                rows = []
                for e in [0] if eta <= 0 else [-eta, eta]:
                    r = 1 if eta == -1 else R(z) * (1 + e)
                    v = solve(lambda u: f(u) * r - q, a)
                    rows.append(
                        dict(
                            protocol=tag,
                            series=s,
                            site=z,
                            truth=b,
                            eta=eta,
                            perturb=e,
                            ratio=r,
                            estimate=v,
                            signed_mK=1000 * (v - b),
                            energy_uJ=1000 * (f(b) * r - q),
                            failed=abs(v - b) > 0.001,
                        )
                    )
                for row in rows:
                    row["worst_mK"] = max(abs(i["signed_mK"]) for i in rows)
                    results.append(row)
    df = pd.DataFrame(results)
    print(
        df.groupby(["protocol", "eta"]).worst_mK.max().unstack().round(6).to_string(),
        flush=True,
    )
    df.to_csv(out / "protocols.csv", index=False)


def ratio_slope(s, a, b):
    # On each joint knot interval let r=P exp(-g), up to a constant.
    # All internal extrema of r' are roots of a polynomial of degree <=10.
    x, y = raw[s]
    p = PchipInterpolator(x, y / x**3)
    knots = np.unique(np.r_[a, b, x[(x > a) & (x < b)], cuts[(cuts > a) & (cuts < b)]])
    maxima = []
    for l, r in zip(knots, knots[1:]):
        h = r - l
        j = x.searchsorted((l + r) / 2) - 1
        cap = P(p.c[:, j][::-1])(P([l - x[j], h])) * P([l, h]) ** 3
        # Reconstruct cubic log reference locally by its exact spline derivatives.
        g = rec.f.__closure__[0].cell_contents
        g = P(
            [float(g(l, k)) * h**k * np.log(10) / f for k, f in enumerate([1, 1, 2, 6])]
        )
        assert (
            np.max(
                abs(
                    1000
                    * np.exp(g(np.array([0.2, 0.6, 0.9])))
                    / rec(l + h * np.array([0.2, 0.6, 0.9]))
                    - 1
                )
            )
            < 5e-13
        )
        d = cap.deriv() - cap * g.deriv()
        f = d.deriv() - d * g.deriv()
        roots = [v.real for v in f.roots() if abs(v.imag) < 1e-8 and 0 < v.real < 1]
        for u in [0, 1, *roots]:
            maxima.append((abs(d(u) * np.exp(-g(u)) / (1000 * h)), l + u * h))
    return max(maxima)


def slopes(out):
    a, q = 0.4, 10.0
    z = end(a, q / 2)
    d = end(a, q)
    rows = []
    for s, v in truth.items():
        r = float(v(z) / rec(z))
        predicted = end(a, q / r)
        m, pos = ratio_slope(s, a, d + 0.001)
        t = np.linspace(a, d + 0.001, 6001)
        low = max(abs(np.diff(v(t) / rec(t)) / np.diff(t)))
        t = np.linspace(a, d + 0.001, 120001)
        fine = max(abs(np.diff(v(t) / rec(t)) / np.diff(t)))
        assert low <= m + 1e-10 and abs(m - fine) < 3e-5
        m1, peak = ratio_slope(s, a, predicted + 0.001)
        for eta in etas:
            # A nonunity reading is the observed ratio. Relative error model:
            # reading=true*(1+epsilon), |epsilon|<=eta.
            u, w = predicted - 0.001, predicted + 0.001
            left = (q - r / (1 - eta) * (F(u) - F(a))) / distance(a, u, z)
            right = (r / (1 + eta) * (F(w) - F(a)) - q) / distance(a, w, z)
            rows.append(
                dict(
                    series=s,
                    reading=r,
                    nominal_end=d,
                    estimated=predicted,
                    sample6001=low,
                    sample120001=fine,
                    peak_at=pos,
                    slope=m,
                    observed_slope=m1,
                    eta=eta,
                    allowed=min(left, right),
                    sufficient=m1 <= min(left, right),
                    actual_exact_mK=1000 * (predicted - checked(s, a, q)),
                )
            )
    g = pd.DataFrame(rows)
    print(
        g[g.eta == 0.001][
            ["series", "reading", "sample6001", "slope", "observed_slope", "allowed"]
        ].to_string(index=False),
        flush=True,
    )
    g.to_csv(out / "slopes.csv", index=False)


def checks():
    # Distinct integration routes for nominal heat, first moment and each historical source.
    from scipy.integrate import quad

    cross = {}
    for j, g in [(0, F), (1, M)]:
        alternate = primitive(j, 20)
        err = 0
        for t in np.linspace(lo, hi, 41):
            v = quad(
                lambda x: float(rec(x)) * x**j,
                lo,
                t,
                points=cuts[(cuts > lo) & (cuts < t)],
                epsabs=2e-13,
                epsrel=1e-13,
            )[0]
            err = max(err, abs(v - g(t)), abs(g(t) - alternate(t)))
        assert err < 1e-11
        cross["max_integral_difference_" + str(j)] = float(err)
    for a, q in grid:
        assert abs(end(a, q) - rec.final(a, q)) < 1e-12
    return cross


def placement(out):
    records = []
    z = optimize(lo, hi, records, "external")
    u = optimize(
        max(starts), min(end(a, q) for a, q in grid), records, "nominal_in_pulse"
    )
    # A separate retrospective check of reachability across all actual endpoints.
    reach = min(checked(s, a, q) for s in truth for a, q in grid)
    extra = dict(external=(z,), reachable=(u,))
    pd.DataFrame(records).to_csv(out / "minimax.csv", index=False)
    outrows = []
    exper = []
    for a, q in grid:
        b = end(a, q)
        for name, X in (sites(a, q) | extra).items():
            limits = [
                (abs(F(v) - F(a) - q) - 0.001 * (F(v) - F(a))) / D(a, v, X)
                for v in [b - 0.001, b + 0.001]
            ]
            outrows.append(
                dict(
                    start=a,
                    Q=q,
                    end=b,
                    design=name,
                    z1=X[0],
                    z2=X[-1] if len(X) > 1 else np.nan,
                    in_nominal=min(X) >= a and max(X) <= b + 1e-10,
                    in_all_sources=min(X) >= a
                    and max(X) <= min(checked(s, a, q) for s in truth) + 1e-10,
                    distance=D(a, b, X),
                    limit=min(limits),
                    bound_mK=bound(a, q, X),
                )
            )
            for s, v in truth.items():
                h = checked(s, a, q)
                for eta in etas:
                    trials = []
                    for errs in product([0] if not eta else [-eta, eta], repeat=len(X)):
                        ratios = [v(z) / rec(z) * (1 + e) for z, e in zip(X, errs)]
                        delta, en = estimate(a, q, X, ratios, h)
                        trials.append(
                            dict(
                                start=a,
                                Q=q,
                                design=name,
                                series=s,
                                actual=h,
                                nominal=b,
                                in_true=min(X) >= a and max(X) <= h,
                                eta=eta,
                                e1=errs[0],
                                e2=errs[-1] if len(X) > 1 else np.nan,
                                signed_mK=delta,
                                energy_uJ=en,
                                supported=np.isfinite(delta),
                                failed=abs(delta) > 1,
                            )
                        )
                    exper.extend(trials)
    g = pd.DataFrame(outrows)
    g.to_csv(out / "locations.csv", index=False)
    df = pd.DataFrame(exper)
    df.to_csv(out / "operating.csv", index=False)
    print(
        g.groupby("design")
        .agg(
            worst=("bound_mK", "max"),
            inside=("in_nominal", "sum"),
            inside_all=("in_all_sources", "sum"),
        )
        .to_string(),
        flush=True,
    )
    sums = (
        df.assign(err=abs(df.signed_mK))
        .groupby(["design", "eta", "start", "Q"])
        .agg(worst=("err", "max"), all_supported=("supported", "min"))
        .reset_index()
    )
    sums["passes"] = sums.all_supported & (sums.worst <= 1)
    sums.to_csv(out / "by_pulse.csv", index=False)
    assert all(sums.all_supported)
    print(
        sums.groupby(["design", "eta"])
        .agg(worst=("worst", "max"), passes=("passes", "sum"))
        .to_string(),
        flush=True,
    )
    return dict(external=z, reachable=u, min_observed_end=reach)


def budgets(out):
    rows = []
    for a, q in grid:
        b = end(a, q)
        minus = 1000 * (q - (F(b - 0.001) - F(a)))
        plus = 1000 * ((F(b + 0.001) - F(a)) - q)
        B = min(minus, plus)
        # Liquid amount n/n0 must be in [Q/H+, Q/H-].
        inc = q / (q - minus / 1000) - 1
        dec = 1 - q / (q + plus / 1000)
        rows.append(
            dict(
                start=a,
                Q=q,
                b=b,
                cold_uJ=minus,
                hot_uJ=plus,
                allow_uJ=B,
                pulse_pct=B / (10 * q),
                n_min=1 - dec,
                n_max=1 + inc,
                amount_pct=100 * min(inc, dec),
                avg_addenda_uJ_K=B / (b - a),
                avg_sink_exact_uJ_K=minus / (b - 0.001 - a),
                leak10_uW=B / 10,
                leak100_uW=B / 100,
                relax_fraction=B / (1000 * q),
                time_constants=np.log(q * 1000 / B),
                max_flow_umol_at_100J_mol=B / 100,
                delay_K=0.001,
            )
        )
    pd.DataFrame(rows).to_csv(out / "budget.csv", index=False)


def temperatures(out):
    # true T = u + d + g(u-.6), read capacities w.r.t. indicated u.
    # Joint cases move pulse and calibration together, differential cases
    # let the two thermometers disagree. Signs are enumerated, not sampled.
    configs = [("zero", 0, 0, 0, 0)]
    for e in (1, 2):
        for d in [-e, e]:
            configs.extend(
                [
                    ("shared", d, d, 0, 0),
                    ("opposed", d, -d, 0, 0),
                    ("site_only", 0, d, 0, 0),
                    ("pulse_only", d, 0, 0, 0),
                ]
            )
    for g in (-0.001, 0.001):
        configs.extend([("shared_gain", 0, 0, g, g), ("opposed_gain", 0, 0, g, -g)])
    rows = []
    for a, q in grid:
        for tag, dp, ds, gp, gs in configs:
            act = a + dp / 1000 + gp * (a - 0.6)
            for k, c in truth.items():
                actual = c.final(act, q)
                assert abs(c.heat(act, actual) - q) < 2e-10
                # Numeric change-of-variable check on a representative pulse.
                target = 0.6 + (actual - 0.6 - dp / 1000) / (1 + gp)
                if a == 0.4 and q == 10:
                    from scipy.integrate import quad

                    tr = lambda u: u + dp / 1000 + gp * (u - 0.6)
                    points = 0.6 + (c.x - 0.6 - dp / 1000) / (1 + gp)
                    assert (
                        abs(
                            quad(
                                lambda u: c(tr(u)) * (1 + gp),
                                a,
                                target,
                                points=points[(points > a) & (points < target)],
                                epsabs=1e-11,
                            )[0]
                            - q
                        )
                        < 1e-10
                    )
                for eta in etas:
                    for e in [0] if not eta else [-eta, eta]:
                        z = end(0.4, 5)
                        t = z + ds / 1000 + gs * (z - 0.6)
                        r = c(t) * (1 + gs) * (1 + e) / rec(z)
                        ok = (
                            lo <= act <= hi
                            and lo <= t <= hi
                            and lo <= actual <= hi
                            and (F(hi) - F(a)) * r >= q
                        )
                        err = 1000 * (end(a, q / r) - target) if ok else np.nan
                        rows.append(
                            dict(
                                start=a,
                                Q=q,
                                series=k,
                                mode=tag,
                                pulse_mK=dp,
                                site_mK=ds,
                                gain_pulse=gp,
                                gain_site=gs,
                                eta=eta,
                                eps=e,
                                actual_K=actual,
                                target_u=target,
                                supported=ok,
                                error_mK=err,
                                failed=abs(err) > 1,
                            )
                        )
    t = pd.DataFrame(rows)
    t.to_csv(out / "thermometry.csv", index=False)
    df = t.assign(
        abs_err=t.error_mK.abs(), scale=t[["pulse_mK", "site_mK"]].abs().max(axis=1)
    )
    df.groupby(["start", "Q", "mode", "scale", "eta"]).agg(
        worst=("abs_err", "max"), unsupported=("supported", lambda a: sum(~a))
    ).reset_index().to_csv(out / "axes_summary.csv", index=False)
    assert df[df["mode"] == "zero"].supported.all()
    print("unsupported temperature cases", sum(~t.supported), flush=True)


def boundaries(out):
    # Continuous sign-bracketing within the specified operating range.
    # Use source primitives in each original local coordinate for fast inversions.
    from scipy.interpolate import PPoly

    Q = {}
    for s, (x, y) in raw.items():
        cols = PchipInterpolator(x, y / x**3).c.T
        poly = np.stack(
            [
                np.pad(
                    (P(c[::-1]) * P([z, 1]) ** 3).coef,
                    (0, 7 - len((P(c[::-1]) * P([z, 1]) ** 3).coef)),
                )[::-1]
                for z, c in zip(x, cols)
            ]
        ).T
        Q[s] = PPoly(poly, x, extrapolate=False).antiderivative()

    @lru_cache(None)
    def value(a, q):
        b = end(a, q)
        z = end(a, q / 2)
        vals = {
            "unity_median": bound(a, q, (z,)),
            "unity_fixed": bound(a, q, (end(0.4, 5),)),
        }
        for k, site in [("fixed", end(0.4, 5)), ("median", z)]:
            error = []
            for s, t in truth.items():
                f = Q[s]
                h = solve(lambda v: f(v) - f(a) - q, a)
                if q in energies:
                    assert abs(h - checked(s, a, q)) < 2e-12
                r = t(site) / rec(site)
                for e in (-1, 1):
                    error.append(
                        [1e3 * abs(end(a, q / (r * (1 + e * eta))) - h) for eta in etas]
                    )
            for eta, v in zip(etas, np.max(error, axis=0)):
                vals[k + "_" + str(eta)] = v
        return vals

    rows = []
    edges = []
    for a in starts:
        x = np.linspace(1, 10, 181)
        d = pd.DataFrame([dict(start=a, Q=q, **value(a, q)) for q in x])
        rows.append(d)
        for k in d.columns[2:]:
            y = d[k].to_numpy() - 1
            for j in np.flatnonzero(y[1:] * y[:-1] <= 0):
                e = solve(lambda q: value(a, q)[k] - 1, x[j], x[j + 1])
                edges.append(
                    dict(
                        start=a,
                        method=k,
                        low=x[j],
                        high=x[j + 1],
                        Q=e,
                        direction="loss" if y[j] < 0 else "gain",
                        abs_residual=abs(value(a, e)[k] - 1),
                    )
                )
    pd.concat(rows).to_csv(out / "sweep.csv", index=False)
    pd.DataFrame(edges).to_csv(out / "edges.csv", index=False)
    print("bracketed tolerance crossings", len(edges), flush=True)


if __name__ == "__main__":
    target = Path(sys.argv[1])
    out = target / "results"
    out.mkdir(parents=True, exist_ok=False)
    info = checks()
    run_folds(out)
    slopes(out)
    info.update(placement(out))
    budgets(out)
    temperatures(out)
    boundaries(out)
    (out / "checks.json").write_text(json.dumps(info, indent=2) + "\n")


def graphics(out):
    from plotting import plt, colors, mk, line, label, save

    protocols = pd.read_csv(out / "protocols.csv")
    ranks = pd.read_csv(out / "by_pulse.csv")
    loc = pd.read_csv(out / "locations.csv")
    slopes = pd.read_csv(out / "slopes.csv")
    spec = pd.read_csv(out / "sweep.csv")
    fig = plt.figure(figsize=(6.35, 4.9), layout="constrained")
    (a, b), (c, d) = fig.subplots(2, 2)
    x = np.linspace(0.4, end(0.4, 10), 251)
    for i, k in enumerate(["midpoint", "median", "two"]):
        X = sites(0.4, 10)[k]
        y = rec(x) * np.min(abs(x[:, None] - X), axis=1)
        line(a, i, x, y, ["Midpoint", "Heat median", "Two sites"][i])
    label(
        a,
        "(a)  Distance weighted by heat",
        "Temperature (K)",
        r"$C_0\,\mathrm{dist}$ (mJ/mol)",
    )
    a.legend(loc="upper left")
    groups = protocols.groupby(["protocol", "eta"]).worst_mK.max().unstack()
    for i, k in enumerate(["adaptive", "fixed_site", "fixed_curve"]):
        b.plot(
            np.arange(5) + (i - 1) * 0.13,
            groups.loc[k].to_numpy(),
            ls="none",
            marker=mk[i],
            color=colors[i],
            label=[
                "Fold curve, fold site",
                "Fold curve, fixed site",
                "Fixed curve and site",
            ][i],
            ms=4.7,
        )
    b.set_xticks(np.arange(5), ["None", "Exact", "0.1%", "0.5%", "1%"])
    label(
        b,
        "(b)  Three calibration protocols",
        "Relative reading error",
        "Worst error (mK)",
    )
    b.set_ylim(0, 3.9)
    b.legend(loc="upper right", fontsize=6.9)
    for i, (s, g) in enumerate(truth.items()):
        line(c, i, x, 100 * (g(x) / rec(x) - 1), s)
    label(c, "(c)  The ratio is not constant", "Temperature (K)", "Ratio minus one (%)")
    c.axvline(end(0.4, 5), lw=0.9, color="#5e646b", ls=":")
    c.legend(loc="best", ncol=1, fontsize=7)
    for i, k in enumerate(["fixed", "median", "external", "two"]):
        g = ranks.query("design==@k and eta==0.001").groupby("Q").worst.max()
        line(
            d,
            [1, 0, 3, 2][i],
            g.index,
            g,
            ["0.704 K", "Median", "0.618 K", "Two sites"][i],
            1,
        )
    d.set_xticks(energies)
    label(d, "(d)  Transfer at 0.1%", "Pulse (mJ/mol)", "Worst error (mK)")
    d.set_ylim(0, 2.3)
    d.legend(loc="upper right", ncol=2, columnspacing=0.6, fontsize=6.9)
    for ax in (b, d):
        ax.axhline(1, color="#2c3841", ls=":", lw=0.9)
    save(fig, out.parent / "figures", "design")
    fig, axes = plt.subplots(
        2, 2, figsize=(6.35, 4.5), layout="constrained", sharex=True
    )
    for i, start in enumerate(starts):
        v = spec[spec.start == start]
        for ax, key in zip(
            axes.flat, ["unity_median", "unity_fixed", "median_0.001", "fixed_0.001"]
        ):
            line(ax, i, v.Q, v[key], f"{start:.2f} K", 37)
    for ax, name in zip(
        axes.flat,
        [
            "(a)  Bound, moving median",
            "(b)  Bound, site at 0.704 K",
            "(c)  Historical, moving median",
            "(d)  Historical, site at 0.704 K",
        ],
    ):
        ax.axhline(1, color="#2c3841", ls=":", lw=0.9)
        ax.set_xticks([1, 2, 4, 6, 8, 10])
        ax.set_xlim(1, 10)
        ax.set_ylim(bottom=0)
        ax.set_title(name)
    axes[0, 0].legend(fontsize=6.9)
    axes[0, 0].set_ylabel("Bound (mK)")
    axes[1, 0].set_ylabel("Worst error (mK)")
    for ax in axes[1]:
        ax.set_xlabel("Pulse (mJ/mol)")
    save(fig, out.parent / "figures", "operating")
    pd.DataFrame(
        dict(
            T=x,
            **{
                k: rec(x) * np.min(abs(x[:, None] - X), axis=1)
                for k, X in sites(0.4, 10).items()
                if k != "fixed"
            },
            **{s: 100 * (g(x) / rec(x) - 1) for s, g in truth.items()},
        )
    ).to_csv(out / "design_points.csv", index=False)


def verify(out):
    g = pd.read_csv(out / "operating.csv")
    hist = pd.read_csv(out / "protocols.csv")
    q = g.query("start==.4 and Q==10 and design=='fixed'").sort_values(["series", "e1"])
    r = hist.query("protocol=='fixed_curve' and eta>=0").sort_values(
        ["series", "perturb"]
    )
    for k in ["energy_uJ", "signed_mK"]:
        np.testing.assert_allclose(q[k], r[k], atol=2e-9, rtol=0)
    for row in pd.read_csv(out / "locations.csv").itertuples():
        if row.design != "median":
            continue
        assert abs(F(row.z1) - F(row.start) - row.Q / 2) < 2e-12
        assert (
            row.distance
            <= min(distance(row.start, row.end, z) for z in np.linspace(lo, hi, 151))
            + 1e-11
        )
    # Compare sweep inversions to independent history integrals, and all-site limits.
    t = pd.read_csv(out / "sweep.csv")
    for m in ["median", "fixed"]:
        for row in pd.read_csv(out / "by_pulse.csv").query("design==@m").itertuples():
            v = t.query("start==@row.start and Q==@row.Q").iloc[0]
            key = m + "_" + (str(row.eta) if row.eta else "0")
            assert abs(row.worst - v[key]) < 1e-8
    # Single-error residual margins for a precommitted endpoint prediction.
    # Extra energy may move the true endpoint within the predicted ±tau interval.
    rows = []
    for r in hist.query("protocol=='fixed_curve' and eta>=0").itertuples():
        c = truth[r.series]
        down = (10 - c.heat(0.4, r.estimate - 0.001)) * 1000
        up = (c.heat(0.4, r.estimate + 0.001) - 10) * 1000
        rows.append(
            dict(
                series=r.series,
                eta=r.eta,
                e=r.perturb,
                signed_mK=r.signed_mK,
                cold_room_uJ=down,
                hot_room_uJ=up,
                symmetric_room_uJ=min(down, up),
            )
        )
    g = pd.DataFrame(rows)
    g.to_csv(out / "headroom.csv", index=False)
    print("remaining microjoules", g.groupby("eta").symmetric_room_uJ.min().to_dict())


if __name__ == "__main__":
    verify(out)
    graphics(out)
