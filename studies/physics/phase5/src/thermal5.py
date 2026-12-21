"""Full-interval check by completely monotone transforms and Bernstein enclosures."""

from math import comb
from fractions import Fraction
from lab import *


@lru_cache(None)
def transform():
    # Equispaced data -> Bernstein controls on the complete seven-step panel.
    den = 7**7
    a = [
        [Fraction(comb(7, k) * j**k * (7 - j) ** (7 - k), den) for k in range(8)]
        + [Fraction(j == k) for k in range(8)]
        for j in range(8)
    ]
    for j in range(8):
        a[j] = [x / a[j][j] for x in a[j]]
        for k in range(8):
            if k != j:
                a[k] = [x - a[k][j] * y for x, y in zip(a[k], a[j])]
    return np.array([[float(x) for x in row[8:]] for row in a])


def interval(q, p, m, panels=144):
    # Positive common factor omitted. Interpolate C/beta^2.
    beta = np.linspace(1 / 0.85, 1 / 0.35, 7 * panels + 1)
    h = beta[1] - beta[0]
    t = 1 / beta
    assert max(np.diff(q)) < 0.05000001 and q[-1] <= 3.60001
    mat = transform()

    def controls(e):
        vals = heat(q, e, t, 10) / (FACTOR * beta**2)
        # Enclose Taylor truncation of q integration on the complex disk.
        qerr = 2 * 26 * q[-1] * 12.0 ** (-20) / (1 - 1 / 12) / beta[0] ** 2
        # F(beta-delta) <= qmax^3 / (3*(beta-delta)^2), since f <= 1.
        # Tighter by monotonicity, using one Gauss integral at beta_min/2.
        delta = beta[0] * 0.5
        cap = heat(q, e, [1 / delta], 10)[0] / (FACTOR * delta**2) + 4 * qerr
        terr = (8 * h / (np.e * delta)) ** 8 * cap / 8
        ix = 7 * np.arange(panels)[:, None] + np.arange(8)
        ctrl = vals[ix] @ mat.T
        return vals, ctrl, terr, qerr * abs(mat).sum(1).max()

    v, a, r1, u1 = controls(p)
    z, b, r2, u2 = controls(m)
    assert np.minimum(a, b).min() > 0

    # A single positive denominator makes every pointwise ratio a convex average.
    def bound(u, v, d1, d2):
        return np.max((u + d1) / (v - d2) - 1)

    raw = max(max(v / z), max(z / v)) - 1
    poly = max(bound(a, b, 0, 0), bound(b, a, 0, 0))
    limit = max(bound(a, b, r1 + u1, r2 + u2), bound(b, a, r2 + u2, r1 + u1))
    # Floating-point pad is empirical, distinct from analytic truncation.
    pad = 2e-10
    return dict(
        nodes=len(t),
        sample_ppm=raw * 1e6,
        bernstein_ppm=poly * 1e6,
        interp_abs=max(r1, r2),
        quad_abs=max(u1, u2),
        trunc_ppm=(limit - poly) * 1e6,
        pad_ppm=pad * 1e6,
        upper_ppm=(limit + pad) * 1e6,
    )


def dense(q, p, m, panels=144):
    t = np.linspace(0.35, 0.85, 501)

    def discrepancy(t):
        return np.log(heat(q, p, t, 14) / heat(q, m, t, 14))

    r = discrepancy(t)
    ids = np.where((abs(r[1:-1]) >= abs(r[2:])) & (abs(r[1:-1]) >= abs(r[:-2])))[0] + 1
    peaks = [(abs(r[j]), t[j]) for j in (0, len(t) - 1)]
    for i in ids:
        f = minimize_scalar(
            lambda x: -abs(discrepancy([x])[0]),
            bounds=(t[i - 1], t[i + 1]),
            method="bounded",
            options={"xatol": 1e-10},
        )
        peaks.append((-f.fun, f.x))
    val, T = max(peaks)
    s = interval(q, p, m, panels)
    assert np.expm1(val) * 1e6 <= s["upper_ppm"]
    return dict(
        mesh501_ppm=np.expm1(max(abs(r))) * 1e6,
        refined_ppm=np.expm1(val) * 1e6,
        at_K=T,
        local_extrema=len(ids),
        **s,
    )


if __name__ == "__main__":
    from independent import root

    q, e, *_ = data()
    results = []
    bench = ladder()
    for tag, (p, m, _) in bench.items():
        results.append(dict(pair=tag, **dense(q, p, m)))
    print(save("independent_thermal", results).to_string(index=False))
    p, m, _ = bench["original"]

    def diff(s):
        return (root(q, p, s)["root"] - root(q, m, s)["root"]) * 1e3

    r = brentq(diff, 27.5, 30, xtol=1e-9)
    rows = [dict(sigma=s, d_mK=diff(s)) for s in [r - 0.001, r, r + 0.001]]
    print(save("independent_contact", rows))
