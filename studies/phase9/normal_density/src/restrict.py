"""Restrictions and moment recovery. No raw measurements written."""

from shell import *
from scipy.optimize import brentq
import pandas as pd
import sys


def differences(m, tt, n=12):
    # Integrate by parts with respect to k. Work in differences for small s.
    z = m.cuts()
    z = z[(z >= m.L) & (z <= m.R)]
    u, g = roots_legendre(n)
    k = (z[:-1, None] + np.diff(z)[:, None] * (u + 1) / 2).ravel()
    w = (np.diff(z)[:, None] * g / 2).ravel()
    E = m.f(k)
    D = m.f(k, 1)
    s = m.s
    b = m.B(k)
    r = s * b / k**3
    delta = k**5 * np.expm1((5 / 3) * np.log1p(r)) / 5
    first = s * k * k * b / 3
    t = tt[:, None]
    a = 1 / np.expm1(E / t)
    dv = a * (1 + a) * (1 + 2 * a) / t
    factor = hb**2 * 1e50 / (6 * pi**2 * kb * tt)
    return factor * (dv @ (w * D * delta)), factor * (dv @ (w * D * first))


def diagnostics(m):
    f = m.f
    x, y, u = read(True)
    initial = f(x)
    final = f(m.inverse(x))
    shift = abs(initial - final)
    z = m.cuts()
    z = z[(z >= m.L) & (z <= m.R)]
    k = (z[:-1, None] + np.diff(z)[:, None] * (np.arange(41) + 0.5) / 41).ravel()
    s = m.s
    K = m.K(k)
    d = f(k, 1)
    dd = f(k, 2)
    v = (3 * k * k + s * m.B(k, 1) * d) / (3 * K * K)
    a = (6 * k + s * (m.B(k, 2) * d * d + m.B(k, 1) * dd) - 6 * K * v * v) / (3 * K * K)
    add = dd / v**2 - d * a / v**3 - dd
    return dict(
        max_shift_mK=1000 * shift.max(),
        rms_shift_mK=1000 * np.mean(shift**2) ** 0.5,
        moved=int((shift > 1e-10).sum()),
        shift_widths=max(shift / u),
        base_widths=max(abs(initial - y) / u),
        final_widths=max(abs(final - y) / u),
        base_out=int((abs(initial - y) > u + 1e-12).sum()),
        final_out=int((abs(final - y) > u + 1e-12).sum()),
        min_dK=v.min(),
        sample_added_curvature=max(abs(add)),
        sample_total_curvature=max(abs(dd + add)),
        min_cert=m.margin(),
        gaps=len(m.knots) - 1,
    )


def suite(out):
    x, y, u = read(True)
    rows = []
    plot = []
    cumul = []
    res = []
    tt = np.arange(35, 86) / 100
    for kind in ("linear", "pchip", "cubic"):
        f = field(kind)
        ref = integrate(Map(f, 0), 12, True, tt)
        xs = x[(x >= 1.5) & (x <= 2.2)]

        def do(case, s, band=(8.7, 10.3), n=3, pins=(), power=2):
            m = Map(f, s, band, n, pins=pins, power=power)
            row = dict(
                kind=kind, case=case, s=s, a=band[0], b=band[1], n=n, power=power
            )
            if m.margin() <= 0:
                rows.append(dict(**row, min_cert=m.margin(), status="uncertified"))
                return
            h = diagnostics(m)
            val = integrate(m, 12, True, T)
            div = ref[[0, 15, 25, 35, 45, 50]]
            heat = abs(val[:, 0] / div[:, 0] - 1).max()
            d, first = differences(m, tt)
            ppm = 1e6 * d / ref[:, 1]
            err = max(
                abs(1e6 * (val[:, 1] / div[:, 1] - 1) - ppm[[0, 15, 25, 35, 45, 50]])
            )
            assert err < 2e-6 and heat < 2e-12 and h["min_dK"] > 0
            if s:
                assert (s * ppm > 0).all()
            rows.append(
                dict(
                    **row,
                    **h,
                    status="checked",
                    heat_rel=heat,
                    ppm70=ppm[35],
                    ppm_peak=ppm[np.argmax(abs(ppm))],
                    linear70=1e6 * first[35] / ref[35, 1],
                    err_ppm=err,
                )
            )
            if kind == "linear" and case in ["base", "fixed", "slope"] and s != 0:
                plot.extend(dict(case=case, s=s, T=t, ppm=v) for t, v in zip(tt, ppm))

        for s in (0, 0.001, -0.001, 0.01, -0.01, 0.03, -0.03, 0.1):
            do("base", s)
        for band in [(8.7, 9.5), (9.5, 10.3), (10.3, 11.1), (8.7, 11.1)]:
            do("support", 0.01, band)
        for n in (2, 4, 6):
            do("smooth", 0.01, n=n)
        for name, power in [("slope", 1), ("fixed", 2)]:
            do(name, 0.01, pins=f(xs), power=power)
        # Independent shape restriction. Sampled added curvature at matched material points.
        for cap in (1.0, 10.0, 50.0):

            def cost(s):
                return diagnostics(Map(f, s))["sample_added_curvature"] - cap

            s = 0.04 if cost(0.04) < 0 else brentq(cost, 0, 0.04, xtol=1e-12)
            do("cap" + str(int(cap)), s)
        if kind == "linear":
            m = Map(f, 0.01)
            for e in np.linspace(8.71, 10.29, 201):
                roots = f.solve(e, extrapolate=False)
                r = np.sort(roots[(roots >= m.L) & (roots <= m.R)])
                assert len(r) >= 2 and len(r) % 2 == 0
                moment = lambda v, j: np.sum(v[1::2] ** j - v[::2] ** j) / j
                cumul.append(
                    dict(
                        E=e,
                        arms=len(r),
                        volume=moment(r, 3),
                        moved_volume=moment(m.K(r), 3),
                        extra_fifth=moment(m.K(r), 5) - moment(r, 5),
                    )
                )
                if len(r) != 2:
                    continue
                l, h = r
                # Solve for both arms from the two enclosed moments.
                A = h**3 - l**3
                B = h**5 - l**5
                q = brentq(lambda t: (t**3 + A) ** (5 / 3) - t**5 - B, 0, 3)
                res.append(abs(q - l))
    d = pd.DataFrame(rows)
    d.to_csv(out / "restrictions.csv", index=False)
    pd.DataFrame(plot).to_csv(out / "response.csv", index=False)
    assert max(res) < 1e-10
    pd.DataFrame(cumul).to_csv(out / "shell_moments.csv", index=False)
    print("inverse error", max(res))
    print(
        d[(d.kind == "linear")][
            [
                "case",
                "s",
                "ppm70",
                "max_shift_mK",
                "shift_widths",
                "sample_added_curvature",
                "min_cert",
            ]
        ]
        .round(7)
        .to_string(index=False)
    )


def triple(out):
    # E=k((k^2-4)^2+1.5). Three inverse arms, compact perturbation.
    a, b = np.sort(np.sqrt(np.roots([5, -24, 17.5])))

    def phi(k):
        return k * ((k * k - 4) ** 2 + 1.5)

    levels = np.linspace(4, 8, 401)
    X = np.array(
        [
            [brentq(lambda z: phi(z) - e, l, h) for l, h in [(0, a), (a, b), (b, 3)]]
            for e in levels
        ]
    )
    u = (levels - 4) / 4
    Y = X.copy()
    Y[:, 0] = np.cbrt(X[:, 0] ** 3 + 0.0005 * (4 * u * (1 - u)) ** 3)
    for y, x in zip(Y, X):
        A = x[0] ** 3 - x[1] ** 3 + x[2] ** 3 - y[0] ** 3
        B = x[0] ** 5 - x[1] ** 5 + x[2] ** 5 - y[0] ** 5
        y[1] = brentq(lambda l: (l**3 + A) ** (5 / 3) - l**5 - B, y[0], b, xtol=1e-15)
        y[2] = np.cbrt(y[1] ** 3 + A)
    assert (np.diff(Y, axis=1) > 0).all() and (
        np.diff(Y, axis=0) * [1, -1, 1] > 0
    ).all()
    diff = lambda j: ((Y**j - X**j) @ [1, -1, 1]) / j
    df = pd.DataFrame(
        dict(
            E=levels,
            **{f"arm{i + 1}": v for i, v in enumerate(X.T)},
            **{f"dk{i + 1}": v for i, v in enumerate((Y - X).T)},
            d3=diff(3),
            d5=diff(5),
            d7=diff(7),
        )
    )
    print("triple", df.iloc[:, 4:].abs().max().to_dict())
    df.to_csv(out / "triple.csv", index=False)
    # Coalescing boundary examples for the sharp uniform exponent.
    rows = []
    for m in range(1, 6):
        for h in 2.0 ** -np.arange(3, 9):
            x = 0.5 + h * np.sort(np.cos(np.arange(m + 1) * pi / m))
            v = [np.diff(x ** (1.5 + j) / (3 + 2 * j)) for j in range(m)]
            err = max(abs(np.array(v) @ ((-1) ** np.arange(m))))
            rows.append(dict(m=m, h=h, err=err, volume=sum(v[0])))
    pd.DataFrame(rows).to_csv(out / "sharpness.csv", index=False)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    triple(out)
    suite(out)
