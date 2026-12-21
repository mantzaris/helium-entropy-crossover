"""Complete energy partitions, critical-level convention and three density routes."""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq

sys.path[:0] = ["studies/phase9/normal_density/src", "studies/phase9/shared"]
from shell import field, Map, read, integrate

lo, hi = 8.7, 10.3
L, R = 1.5, 2.2
scan = np.linspace(8.71, 10.29, 201)


def critical(f, kind):
    z = f.derivative().roots(discontinuity=False, extrapolate=False)
    z = z[np.isfinite(z)]
    # PCHIP is monotone on every knot interval. Zero derivatives at knots
    # can appear twice in floating arithmetic. Flat pieces are retained.
    z = np.array([v for v in z if min(abs(f.x - v)) > 1e-9])
    if kind != "cubic":
        assert len(z) == 0
    else:
        other = []
        for k, d, v in zip(f.x, np.diff(f.x), f.c.T):
            for r in np.roots(np.polyder(v)):
                if abs(r.imag) < 1e-15 and 1e-9 < r.real < d - 1e-9:
                    other.append(k + r.real)
        np.testing.assert_allclose(sorted(z), sorted(other), rtol=0, atol=2e-13)
    return np.unique(np.r_[f.x, L, R, z])


def count(y, u):
    return int(np.sum((y[:-1] - u) * (y[1:] - u) < 0))


def events(y, u):
    # Segment interiors containing a root + tied vertices and level intervals.
    a = y[:-1] - u
    b = y[1:] - u
    flat = (a == 0) & (b == 0)
    equal = y == u
    root = int(
        np.sum(a * b < 0)
        + sum(equal)
        - sum(flat)
        - np.sum(flat & np.r_[True, ~flat[:-1]])
    )
    # Remove zero-measure points. Half-segment states are those just inside
    # its endpoints. Both are occupied for equality on the entire piece.
    z = np.column_stack((np.where(a == 0, b, a), np.where(b == 0, a, b))).ravel() <= 0
    return root, int(sum(flat)), int(sum(z[1:] != z[:-1]))


def partition(out):
    cells = []
    exceptional = []
    bands = []
    hits = []
    for method in ["linear", "pchip", "cubic"]:
        f = field(method)
        x = critical(f, method)
        y = f(x)
        inside = (x >= L) & (x <= R)
        cuts = np.unique(np.r_[lo, y[(y > lo) & (y < hi)], hi])
        assert min(np.diff(cuts)) > 1e-10
        for t in cuts:
            for area, v in [("all", y), ("segment", y[inside])]:
                roots, flat, changes = events(v, t)
                exceptional.append(
                    dict(
                        method=method,
                        t=t,
                        domain=area,
                        equal_vertices=sum(v == t),
                        isolated_roots=roots,
                        flat_pieces=flat,
                        changes=changes,
                    )
                )

        def two(t):
            roots = f.solve(float(t), extrapolate=False, discontinuity=False)
            assert np.all(np.isfinite(roots)) and min(np.diff(roots)) > 1e-10
            assert max(abs(f(roots) - t)) < 1e-11
            n = count(y[inside], t)
            m = count(y, t)
            assert (n, m) == (sum((roots > L) & (roots < R)), len(roots))
            assert np.array_equal(np.sign(f(roots, 1)), (-1.0) ** np.arange(m))
            return n, m

        for a, b in zip(cuts, cuts[1:]):
            n, m = two((a + b) / 2)
            cells.append(
                dict(
                    method=method,
                    low=a,
                    high=b,
                    length=b - a,
                    segment=n,
                    full=m,
                    scan=sum((scan > a) & (scan < b)),
                )
            )
            if n != 2 or m != 3:
                if bands and (
                    bands[-1]["method"],
                    bands[-1]["high"],
                    bands[-1]["segment"],
                    bands[-1]["full"],
                ) == (method, a, n, m):
                    bands[-1]["high"] = b
                else:
                    bands.append(dict(method=method, low=a, high=b, segment=n, full=m))
        for e in scan:
            assert min(abs(e - cuts)) > 1e-11
            n, m = two(e)
            hits.append(dict(method=method, level=e, segment=n, full=m))
    for i in bands:
        i.update(
            width=i["high"] - i["low"], scan=sum((i["low"] < scan) & (scan < i["high"]))
        )
    for name, data in [
        ("cells", cells),
        ("levels", exceptional),
        ("bands", bands),
        ("scan", hits),
    ]:
        pd.DataFrame(data).to_csv(out / (name + ".csv"), index=False)
    d = pd.DataFrame(cells)
    tab = (
        d.groupby(["method", "segment", "full"])
        .agg(
            cells=("length", "size"), length=("length", "sum"), samples=("scan", "sum")
        )
        .reset_index()
    )
    print(tab.to_string(index=False))
    assert np.allclose(tab.groupby("method").length.sum(), 1.6)
    tab.to_csv(out / "coverage.csv", index=False)


def cumulative(f, m, n):
    # Integrate changes in k^5/5 over energy. Each upward crossing is a
    # right endpoint of a sublevel component. No root matching across cells.
    k = np.unique(np.r_[L, f.x[(f.x > L) & (f.x < R)], R])
    y = f(k)
    u, w = np.polynomial.legendre.leggauss(n)

    def grid(z):
        d = np.diff(z)[:, None] / 2
        return (z[:-1, None] + (1 + u) * d).ravel(), (d * w).ravel()

    q, v = grid(f.x)
    p = 1 / np.expm1(f(q) / 0.7)
    ref = v @ (q**4 * p * (1 + p))
    cuts = np.unique(np.r_[m.knots, y[(y > lo) & (y < hi)]])
    e, d = grid(cuts)
    delta = np.zeros_like(e)
    for a, b, c, h in zip(k, k[1:], y, y[1:]):
        j = (e - c) * (e - h) < 0
        if not np.any(j):
            continue
        r = a + (e[j] - c) * (b - a) / (h - c)
        # Compute the bump explicitly without using Map.K or its derivative.
        i = np.searchsorted(m.knots, e[j]) - 1
        g = np.diff(m.knots)[i]
        t = (e[j] - m.knots[i]) / g
        s = 0.01 * ((hi - lo) ** -1 * g) ** m.power * (4 * t * (1 - t)) ** 3
        delta[j] += np.sign(h - c) * r**5 * np.expm1((5 / 3) * np.log1p(s / r**3)) / 5
    assert min(delta) > 0
    p = 1 / np.expm1(e / 0.7)
    return d @ (delta * p * (1 + p) * (1 + 2 * p) / 0.7) / ref * 1e6


def response(out):
    f = field()
    x, y, s = read(True)
    pins = f(x[(x >= L) & (x <= R)])
    data = []
    assert sum(abs(f(x) - y) > s + 1e-12) == 111
    for n in (6, 10, 16, 24):
        ref = integrate(Map(f, 0), n, T=0.7)[0]
        for power in (0, 1, 2):
            m = Map(f, 0.01, pins=pins if power else (), power=power)
            direct, jac = [
                integrate(m, n, t, T=0.7)[0] / ref - 1 for t in [False, True]
            ]
            cum = cumulative(f, m, n)
            shift = max(abs(m.K(x) - x))
            if power:
                assert shift < 2e-14 and len(m.knots) == 154
            assert m.margin() > 0
            q = np.linspace(0, 3.6, 4001)
            same = (q < L) | (q > R) | (f(q) < lo) | (f(q) > hi)
            assert (m.K(q[same]) == q[same]).all()
            data.append(
                dict(
                    n=n,
                    power=power,
                    margin=m.margin(),
                    max_anchor_shift=shift,
                    heat=direct[0],
                    pullback_heat=jac[0],
                    direct_ppm=direct[1] * 1e6,
                    pullback_ppm=jac[1] * 1e6,
                    cumulative_ppm=cum,
                )
            )
            if n >= 16:
                assert (
                    max(abs(direct[1] * 1e6 - cum), abs(jac[1] * 1e6 - cum)) < 1e-7
                    and max(abs(direct[0]), abs(jac[0])) < 1e-12
                )
    df = pd.DataFrame(data)
    print(df.tail(3).to_string(index=False))
    df["passes_1e_7_ppm"] = (
        np.maximum(
            abs(df.direct_ppm - df.cumulative_ppm),
            abs(df.pullback_ppm - df.cumulative_ppm),
        )
        < 1e-7
    ) & (np.maximum(abs(df.heat), abs(df.pullback_heat)) < 1e-12)
    assert not df.query("n==10 and power==1").passes_1e_7_ppm.item()
    df.to_csv(out / "three_routes.csv", index=False)


if __name__ == "__main__":
    out = Path(sys.argv[1]) / "results"
    out.mkdir(parents=True, exist_ok=False)
    partition(out)
    response(out)


def extremal(out):
    """Check the local implicit equations and actual raw errors independently."""
    from scipy.optimize import root
    from scipy.special import roots_legendre

    rows = []
    # Work in centered coordinates for the solve and use direct antiderivatives
    # of the original moments at high precision for independent readback.
    import mpmath as mp

    mp.mp.dps = 65
    for m in (1, 2, 3, 4, 5, 6, 8):
        d = m - 1
        start = np.r_[-np.cos(np.arange(1, m) * np.pi / m), 4.0 ** (-d)]
        for h in (0.002, 0.01, 0.04):
            c = 1 - 2 * h

            def residual(v):
                z = np.r_[-1, v[:-1], 1]
                w = np.diff(z) / 2
                t, q = roots_legendre(18)
                x = z[:-1, None] + w[:, None] * (t + 1)
                a = (
                    w[:, None]
                    * q[None, :]
                    * (-1.0) ** np.arange(d, -1, -1)[:, None]
                    * np.sqrt(c + h * x)
                    / 2
                )
                return np.array(
                    [
                        np.sum(a * x**j)
                        - (-1) ** (d - j) * v[-1] * (1 + c) ** j * h ** (d - j)
                        for j in range(m)
                    ]
                )

            def jac(v):
                return np.array(
                    [
                        [
                            (-1) ** (d - i) * z**j * np.sqrt(c + h * z)
                            for i, z in enumerate(v[:-1])
                        ]
                        + [-((-1) ** (d - j)) * (1 + c) ** j * h ** (d - j)]
                        for j in range(m)
                    ]
                )

            sol = root(residual, start, jac=jac, tol=1e-12, options={"factor": 0.2})
            assert (
                max(abs(residual(sol.x))) < 2e-14
                and min(np.diff(np.r_[-1, sol.x[:-1], 1])) > 0
            )
            H = mp.mpf(str(h))
            C = 1 - 2 * H

            def fun(*v):
                z = [C + H * u for u in [-1, *v[:-1], 1]]
                return [
                    sum(
                        (-1) ** (d - i)
                        * (b ** (j + mp.mpf("1.5")) - a ** (j + mp.mpf("1.5")))
                        / (2 * j + 3)
                        for i, (a, b) in enumerate(zip(z, z[1:]))
                    )
                    - (-1) ** (d - j) * v[-1] * H**m
                    for j in range(m)
                ]

            ans = mp.findroot(fun, tuple(sol.x), tol=mp.mpf("1e-58"))
            assert max(map(abs, fun(*ans))) < mp.mpf("1e-55")
            W = ((C + H) ** mp.mpf("1.5") - (C - H) ** mp.mpf("1.5")) / 3
            delta = ans[m - 1] * H**m
            ratio = W**m / (4**d * delta)
            if m == 1:
                assert abs(ratio - 1) < mp.mpf("1e-55")
                ratio = mp.mpf(1)
            else:
                assert 0 < ratio < 1
            rows.append(
                dict(
                    m=m,
                    h=h,
                    b=str(ans[m - 1]),
                    limit=4.0**-d,
                    mass=str(W),
                    delta=str(delta),
                    saturation=float(ratio),
                    root_spread=float(max(abs(x - y) for x, y in zip(ans, sol.x))),
                )
            )
    pd.DataFrame(rows).to_csv(out / "constant.csv", index=False)


def graphic(out):
    from plotting import plt, colors, save, label

    fig = plt.figure(figsize=(6.3, 4.12), layout="constrained")
    grid = fig.add_gridspec(3, 1, height_ratios=[1.2, 1, 1])
    data = pd.read_csv(out / "bands.csv")
    titles = [
        "(a)  Four internal crossings, five on the full curve",
        "(b)  Lower band detail",
        "(c)  Upper band detail",
    ]
    for i, (a, b) in enumerate([(8.7, 10.3), (8.74, 8.82), (10.005, 10.3)]):
        ax = fig.add_subplot(grid[i])
        for j, k in enumerate(["linear", "pchip", "cubic"]):
            d = data.query("method==@k")
            for r in d.itertuples():
                ax.broken_barh(
                    [(r.low, r.width)],
                    (2 - j - 0.27, 0.54),
                    facecolors=colors[j],
                    edgecolors="none",
                )
                if i == 0 and r.width < 0.003:
                    ax.plot(
                        (r.low + r.high) / 2,
                        2 - j,
                        marker="|",
                        ms=9,
                        color=colors[j],
                        mew=0.9,
                    )
        v = scan[(scan > a) & (scan < b)]
        ax.scatter(v, v * 0 + 3, marker="|", s=33, color="#73808c", linewidths=0.65)
        f = data.query("method=='linear'")
        z = v[
            np.any((v[:, None] > f.low.values) & (v[:, None] < f.high.values), axis=1)
        ]
        ax.scatter(z, z * 0 + 3, marker="o", s=17, color="#172937", zorder=4)
        ax.set(
            yticks=[3, 2, 1, 0],
            yticklabels=["Scan", "Chords", "PCHIP", "Cubic"],
            xlim=(a, b),
            ylim=(-0.55, 3.56),
        )
        ax.ticklabel_format(axis="x", style="plain", useOffset=False)
        ax.grid(axis="y", visible=False)
        ax.tick_params(axis="y", length=0)
        label(ax, titles[i], "Energy / $k_{\\mathrm{B}}$ (K)" if i == 2 else "")
    save(fig, out.parent / "figures", "crossings")


if __name__ == "__main__":
    extremal(out)
    graphic(out)
