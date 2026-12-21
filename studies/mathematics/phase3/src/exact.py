"""Independent scalar integrations. No optimizer and no phase-two certificate imports."""

from fractions import Fraction as R
from itertools import pairwise
import mpmath as mp
from ranking import OUT, csv, dump

p, q = [[R(i, 32) for i in row] for row in ((13, 11, 7, 1), (15, 9, 5, 3))]
n = [1, -3, 3, -1]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def kernel(t, P, Q):
    return sum(min(t, u) for u in P) - sum(min(t, u) for u in Q)


def integrate(P, Q, step, price=R(0)):
    X = sorted(set(P + Q + [0, 1]))
    knots = []
    for l, r in pairwise(X):
        c = sum(a for a, x in zip(step, P + Q) if x >= r) - price
        a, b = kernel(l, P, Q) + c, kernel(r, P, Q) + c
        if a * b < 0:
            knots.append(l + (r - l) * a / (a - b))
    u = price
    for l, r in pairwise(sorted(X + knots)):
        t = R(l + r, 2)
        z = kernel(t, P, Q) + sum(a for a, x in zip(step, P + Q) if x > t) - price
        u += z * (r - l) * (R(3, 2) if z > 0 else R(1, 2))
    return u


def residual(e):
    b = max(R(0), (4 - 256 * e) / 10)
    X = [0, 1, 3, 5, 7, 9, 11, 13, 15, 32]
    L = [R(1, 2), b, 0, 3 * b, 1, 2 - 3 * b, 2, 2 - b, R(17, 2)]
    patches = []
    for (a, r), h in zip(pairwise(X), L):
        u = r - h if a in (5, 9) else a
        patches.append((R(u, 32), R(u + h, 32)))
    assert sum(v - u for u, v in patches) == R(1, 2)

    def drop(x):
        return x / 2 + sum(max(0, min(v, x) - u) for u, v in patches)

    def primitive(x):
        return x * x / 4 + sum(
            (max(R(0), x - u) ** 2 - max(R(0), x - v) ** 2) / 2 for u, v in patches
        )

    g = lambda x: x * primitive(R(1)) - primitive(x)
    null = [dot(n, [primitive(R(1)) - drop(t) for t in P]) for P in [p, q]]
    assert (
        null == [(4 - 10 * b) / 32, -(4 - 10 * b) / 32] and max(map(abs, null)) <= 8 * e
    )
    primal = sum(map(g, p)) - sum(map(g, q))
    step = [b * z / 32 for z in n + [-k for k in n]]
    assert (
        primal
        == integrate(p, q, step) + e * sum(map(abs, step))
        == (8 - 10 * b * b) / 1024
    )
    return dict(
        eps=float(e),
        upper=float(primal),
        fraction=str(primal),
        b=float(b),
        null=float(null[0]),
        price=float(sum(map(abs, step))),
    )


def fixed(P, Q, X):
    # Exact Wasserstein-style dual by minimizing at every coefficient breakpoint.
    a = [sum(u >= r for u in P) - sum(u >= r for u in Q) for r in X[1:]]
    h = [r - l for l, r in pairwise(X)]
    z = [(r - l) * (1 - l - r) / 2 for l, r in pairwise(X)]
    radius = [v * v / 8 for v in h]
    bound = min(sum(w * abs(c - t) for c, w in zip(a, radius)) for t in a)
    # primal by transfers, verify integral of every chosen slope
    v = [c - w for c, w in zip(z, radius)]
    needed = -sum(v)
    for i in sorted(range(len(a)), key=lambda i: -a[i]):
        u = min(needed, 2 * radius[i])
        v[i] += u
        needed -= u
    assert not sum(v) and dot(a, v) == dot(a, z) + bound
    for i, (l, r) in enumerate(pairwise(X)):
        H = r - l
        D = H / 2
        B = H * (R(1, 2) - l) - H**2 / 4 - v[i]
        assert 0 <= H - D / 2 - B / D <= H - D
    return dot(a, v)


def verify():
    assert dot(p, n) == dot(q, n) == 0 and dot(p, p) == dot(q, q)
    assert fixed(p, q, sorted(set(p + q + [R(0), R(1)]))) == R(1, 512)
    first, other = [[R(i, 16) for i in row] for row in ((1, 2, 3, 10), (1, 1, 5, 9))]
    z = [R(i, 432) for i in [2, 3, -6, 1, 12, 12, -48, 24]]
    assert sum(z[:4]) == sum(z[4:]) == dot(z[:4], first) == dot(z[4:], other) == 0
    assert integrate(first, other, z, -R(1, 216)) == -R(83, 13824)
    P, Q = [[v * R(2, 5) for v in w] for w in [p, q]]
    A = P * 2 + [R(1, 10)] * 2
    B = Q * 2 + [R(1, 10)] * 2
    U = P + Q + [R(9, 100), R(11, 100)]
    X = sorted(set(A + B + U + [R(0), R(1)]))
    assert fixed(U, A, X) == fixed(U, B, X) == R(19, 80000)
    # All mixed terms cancel; only the adjacent pair .09,.10,.11 remains.
    assert fixed(U + U, A + B, X) / 2 == -R(3, 40000)
    mp.mp.dps = 85
    pi = mp.pi
    f = lambda t: mp.sin(2 * pi * t) * mp.cos(16 * pi * t)
    x = [mp.mpf(v.numerator) / v.denominator for v in p + q]
    a = mp.fsum([s * mp.quad(f, [0, t]) for t, s in zip(x, [1] * 4 + [-1] * 4)]) / (
        36 * pi
    )
    b = 2 * mp.fsum(mp.cos(14 * pi * t) for t in x[:4]) / (567 * pi**2)
    assert abs(a - b) < mp.mpf("1e-80") and a < 0
    return dict(
        quadrature=str(a),
        cosines=str(b),
        precision=mp.mp.dps,
        protected="-83/13824",
        winner="-3/40000",
        fixed="1/512",
    )


def noise():
    for j in range(5, 30):
        for r in [0, 1, 2, 5, 9]:
            h = R(1, 2**j)
            delta = r * h / 2
            if 2 * h + 2 * delta >= R(1, 2):
                continue
            # e(t+1/2)=-e(t). On [0,h] use the upper tent, then decrease and use lower tents.
            t = delta * h + h * h / 4
            D = t / h - 2 * (t - (2 ** (j - 1) - 1 - r) * t)
            bound = 2 * delta + h / 2
            assert D == bound * (1 - 2 * h - 2 * delta) and D <= bound
            yield dict(
                j=j,
                h=float(h),
                ratio=r,
                eps=float(delta / 2),
                diameter=float(D),
                exact=str(D),
                relative=float(D / bound),
            )


if __name__ == "__main__":
    dump(OUT / "exact.json", verify())
    csv(OUT / "residual.csv", [residual(R(i, 8192)) for i in range(257)])
    csv(OUT / "joint_noise.csv", list(noise()))
