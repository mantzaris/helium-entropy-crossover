"""Independent finite examples, exact gap supports and measurement-design audit."""

from m6 import *
from itertools import pairwise, product
import mpmath as mp
import numpy as np
from scipy.optimize import linprog

p, q = [[Q(v, 32) for v in r] for r in ((13, 11, 7, 1), (15, 9, 5, 3))]
n = [1, -3, 3, -1]


def dot(v, w):
    return sum(a * b for a, b in zip(v, w, strict=True))


def cells(P, extra=()):
    knots = sorted(set([Q(0), Q(1), *extra, *sum(P, [])]))
    return [(x, y, [sum(t > x for t in r) for r in P]) for x, y in pairwise(knots)]


def increments(P, prices, extra=()):
    gaps = cells(P, extra)
    b = [dot(v, prices) for x, y, v in gaps]
    r = [(y - x) ** 2 / 8 for x, y, v in gaps]
    z = [(y - x) * (1 - y - x) / 2 for x, y, v in gaps]
    # Dual price at a weighted median and a primal filling with exact balance.
    err, t = min((sum(abs(a - j) * v for a, v in zip(b, r)), j) for j in set(b))
    v = [s + (1 if w > t else -1) * rr for s, rr, w in zip(z, r, b)]
    h = -sum(v)
    for j, w in enumerate(b):
        if w == t:
            d = min(h, 2 * r[j])
            v[j] += d
            h -= d
    assert (
        sum(v) == 0
        and all(abs(a - b) <= e for a, b, e in zip(v, z, r))
        and dot(b, v) == dot(b, z) + err
    )
    return dot(b, v), v


def integrate(P, Q0, extras, mu=Q(0)):
    # Price of the pointwise supremum, without inserting the suggested primal knots.
    total = mu
    for u, v, _ in cells([P, Q0]):
        c = sum(k for k, z in zip(extras, P + Q0) if z >= v) - mu
        a, b = [
            sum(min(t, x) for x in P) - sum(min(t, x) for x in Q0) + c for t in (u, v)
        ]
        total += (a + b) * (v - u) / 4
        if min(a, b) >= 0:
            total += (a + b) * (v - u) / 2
        elif max(a, b) > 0:
            total += max(a, b) ** 2 * (v - u) / (2 * abs(a - b))
    return total


def elicit(eps):
    b = max(Q(0), (4 - 256 * eps) / 10)
    # Coordinates in units 1/32. Independently integrate the proposed step curvature
    # via exact trapezoids of its antiderivative, then remove the endpoint chord.
    E = [
        (0, Q(1, 2)),
        (1, 1 + b),
        (7 - 3 * b, 7),
        (7, 8),
        (9 + 3 * b, 11),
        (11, 13),
        (13, 15 - b),
        (15, Q(47, 2)),
    ]
    knots = sorted(
        set(map(Q, [0, 32, *[x for h in E for x in h], 1, 3, 5, 7, 9, 11, 13, 15]))
    )
    D = {Q(0): Q(0)}
    G = {Q(0): Q(0)}
    for a, c in pairwise(knots):
        r = Q(1, 2) + sum(l <= a and c <= h for l, h in E)
        assert r <= Q(3, 2)
        D[c] = D[a] - (c - a) * r / 32
        G[c] = G[a] + (c - a) * (D[a] + D[c]) / 64
    assert D[32] == -1
    values = [[G[32 * v] - v * G[32] for v in row] for row in [p, q]]
    residual = max(abs(dot(n, [D[32 * v] for v in row])) for row in [p, q]) / 8
    assert residual <= eps
    radius = sum(values[0]) - sum(values[1])
    price = [b * z / 32 for z in n] + [-b * z / 32 for z in n]
    upper = integrate(p, q, price) + eps * sum(map(abs, price))
    assert radius == upper == (8 - 10 * b * b) / 1024
    return dict(
        eps=str(eps),
        numeric=float(eps),
        residual=str(residual),
        radius=str(radius),
        lower=float(-radius),
        upper=float(radius),
        b=str(b),
    )


def probe(P, budget=0, extra=()):
    gaps = cells(P, extra)
    b = [t[0] - t[1] for x, y, t in gaps]
    ans = []
    for z in sorted(set(b)):
        a = [abs(v - z) * (t[1] - t[0]) ** 2 / 4 for v, t in zip(b, gaps)]
        k = [0] * len(a)
        for _ in range(budget):
            j = max(range(len(a)), key=lambda i: a[i] / (1 + k[i]) / (2 + k[i]))
            k[j] += 1
        ans.append((sum(w / (v + 1) for w, v in zip(a, k)), z, k))
    return min(ans)


def anchored(sign, observe):
    # Work in y=32u, perturbation E=32 (G'-G0'). Objective integral multiplier
    # c=sign*b - tau * (I[y<8] - I[y<16]/2). Endpoint constraint int E=0.
    tau = Q(8, 125) if observe else Q(32, 499)
    knots = {0, 1, 3, 5, 7, 9, 11, 13, 15, 32}
    if observe:
        knots |= {8, 16}
    # Upper proof in each zero-endpoint interval by the 1/2-Lipschitz
    # support (price on integral of E'). Split at sign changes exactly.
    dual = Q(0)
    numer = Q(0)
    den = Q(32)
    mass = Q(0)

    def costs(x):
        b = sum(t * 32 > x for t in p) - sum(t * 32 > x for t in q)
        a = Q(1, 2) if x < 8 else Q(-1, 2) if x < 16 else 0
        return sign * b, a

    for l, r in pairwise(sorted(knots)):
        span = sorted(set([l, r] + [x for x in (8, 16) if l < x < r]))
        parts = []
        H = Q(0)
        for j, k in reversed(list(pairwise(span))):
            b, a = costs(j)
            v = H + (k - j) * (b - tau * a)
            parts.append((j, k, v, H, b, a))
            H = v
        # Choose a median of the integrated coefficient H.
        if l == 7 and r == 9:
            t = tau / 4
        elif l == 15 and r == 32:
            t = Q(0)
        else:
            t = H / 2
        runs = []
        for j, k, u, v, b, a in parts:
            u -= t
            v -= t
            if u * v < 0:
                x = j + (k - j) * abs(u) / (abs(u) + abs(v))
                runs.extend([(j, x, u, Q(0), b, a), (x, k, Q(0), v, b, a)])
            else:
                runs.append((j, k, u, v, b, a))
        e = Q(0)
        for j, k, u, v, b, a in sorted(runs):
            dual += (k - j) * (abs(u) + abs(v)) / 4
            if u == v == 0 and k == 32:
                # Continue to zero in the next unit, then restore total integral by a tent.
                assert abs(e) <= Q(1, 2)
                mass += e / 2
                e = Q(0)
                assert abs(mass) < Q((k - j - 1) ** 2, 8)
                mass = Q(0)
                continue
            right = e + (k - j) * Q(int(u + v > 0) - int(u + v < 0), 2)
            area = (k - j) * (e + right) / 2
            mass += area
            numer += b * area
            den += a * area
            e = right
        assert e == 0
    assert mass == 0 and dual == 32 * tau and numer == tau * den
    return dict(
        readings=observe,
        sign=sign,
        numerator=str(sign * numer / 1024),
        denominator=str(den / 1024),
        ratio=str(sign * tau),
    )


def joint():
    S = lambda v: [Q(2, 5) * x for x in v]
    A = S(p) * 2 + [Q(1, 10)] * 2
    B = S(q) * 2 + [Q(1, 10)] * 2
    X = S(p + q) + [Q(11, 100), Q(9, 100)]
    P = [A, X, B]
    c = cells(P)
    rows = []
    C = np.array([v for _, _, v in c], float).T
    limits = [
        (
            float((y - x) * (1 - y - x) / 2 - (y - x) ** 2 / 8),
            float((y - x) * (1 - y - x) / 2 + (y - x) ** 2 / 8),
        )
        for x, y, v in c
    ]
    for j in range(3):
        J = [i for i in range(3) if i != j]
        r = [increments(P, [int(i == j) - int(i == l) for i in range(3)])[0] for l in J]
        A0 = C[J] - C[j]
        lp = linprog(
            np.r_[C[0] * 0, -1],
            np.c_[A0, np.ones(2)],
            [0, 0],
            A_eq=[np.r_[np.ones(len(c)), 0]],
            b_eq=[0],
            bounds=limits + [(None, None)],
            method="highs",
        )
        assert lp.success
        alpha = [Q(str(-v)).limit_denominator(10000) for v in lp.ineqlin.marginals]
        assert min(alpha) >= 0 and sum(alpha) == 1
        price = [Q(1) if i == j else -alpha[J.index(i)] for i in range(3)]
        exact = increments(P, price)[0]
        assert abs(-lp.fun - float(exact)) < 1e-13
        # Recover a rational primal and check every coordinate and every rival.
        v = [Q(str(a)).limit_denominator(10**8) for a in lp.x[:-1]]
        assert sum(v) == 0 and all(
            abs(a - (y - x) * (1 - y - x) / 2) <= (y - x) ** 2 / 8
            for (x, y, _), a in zip(c, v)
        )
        assert (
            min(sum((t[j] - t[l]) * b for (_, _, t), b in zip(c, v)) for l in J)
            == exact
        )
        rows.append(
            dict(
                candidate="ASB"[j],
                rival1="ASB"[J[0]],
                first=str(r[0]),
                rival2="ASB"[J[1]],
                second=str(r[1]),
                joint=str(exact),
                alpha=str(alpha[0]),
            )
        )
    return rows


def analytic():
    mp.mp.dps = 80
    c = mp.pi

    def delta(u):
        return (
            (1 - mp.cos(18 * c * u)) / (36 * c) - (1 - mp.cos(14 * c * u)) / (28 * c)
        ) / (36 * c)

    def dk(u):
        return (
            -(
                2 * mp.cos(2 * c * u) * mp.cos(16 * c * u)
                - 16 * mp.sin(2 * c * u) * mp.sin(16 * c * u)
            )
            / 36
        )

    t = lambda x: mp.mpf(x.numerator) / x.denominator
    v = mp.fsum(delta(t(x)) for x in p) - mp.fsum(delta(t(x)) for x in q)
    assert v < 0
    alt = sum(
        mp.quad(lambda z: (min(t(x), z) - z * t(x)) * dk(z), [0, t(x), 1]) * sg
        for row, sg in [(p, 1), (q, -1)]
        for x in row
    )
    assert abs(alt - v) < mp.mpf("1e-75")
    x = np.linspace(0, 1, 801)
    values = [
        dict(
            u=u,
            H=float(delta(u)),
            Gp=float(u * (1 - u) / 2 + delta(u)),
            Gm=float(u * (1 - u) / 2 - delta(u)),
            kplus=float(1 + dk(u)),
            kminus=float(1 - dk(u)),
        )
        for u in x
    ]
    save("analytic_curve", values)
    return mp.nstr(v, 45)


def run():
    a, b = [[Q(x, 16) for x in z] for z in [[1, 2, 3, 10], [1, 1, 5, 9]]]
    price = [Q(x, 432) for x in [2, 3, -6, 1, 12, 12, -48, 24]]
    assert all(sum(v) == dot(v, r) == 0 for v, r in [(price[:4], a), (price[4:], b)])
    val = integrate(a, b, price, -Q(1, 216))
    assert val == Q(-83, 13824)
    assert all(dot(n, row) == 0 and sum(row) == 1 for row in [p, q])
    assert dot(p, p) == dot(q, q)
    radius = increments([p, q], [1, -1])[0]
    assert radius == increments([p, q], [-1, 1])[0] == Q(1, 512)
    # Separate LP at fixed slopes.
    f = cells([p, q])
    h = np.array([float(y - x) for x, y, v in f])
    d = np.array([float((1 - y - x) / 2) for x, y, v in f])
    c = [v[0] - v[1] for x, y, v in f]
    for s in [1, -1]:
        lp = linprog(
            np.array(c) * s,
            A_eq=[np.ones(len(c))],
            b_eq=[0],
            bounds=list(zip(d * h - h * h / 8, d * h + h * h / 8)),
        )
        assert lp.success and abs(lp.fun + float(radius)) < 1e-13
    e = [elicit(Q(j, 8192)) for j in range(161)]
    assert Q(e[0]["radius"]) == Q(1, 160) and Q(e[-1]["radius"]) == Q(1, 128)
    save("residual_curve", e)
    jointrows = joint()
    save("joint_example", jointrows)
    assert Q(jointrows[1]["joint"]) == Q(-3, 40000)
    anchors = [anchored(s, obs) for obs in (False, True) for s in [-1, 1]]
    save("anchors", anchors)
    counter = [[Q(9, 10), Q(1, 10)], [Q(1, 2)] * 2]
    base = probe(counter)[0]
    mid = probe(counter, 0, [Q(3, 10)])[0]
    assert base == Q(8, 100) and mid == Q(45, 1000)
    out = []
    for name, X in [
        ("four", [p, q]),
        ("balance", counter),
        (
            "shifted",
            [[Q(28, 100), Q(2, 100), Q(70, 100)], [Q(36, 100), Q(32, 100), Q(32, 100)]],
        ),
    ]:
        for k in range(17):
            val0, t, alloc = probe(X, k)
            out.append(
                dict(
                    example=name,
                    k=k,
                    width=str(val0),
                    decimal=float(val0),
                    price=t,
                    allocation=" ".join(map(str, alloc)),
                )
            )
    save("probe_optima", out)
    dense = [Q(j, 20) for j in range(2, 19)]
    width, t, alloc = probe(counter, 64, dense)
    assert width <= Q(1, 504) < Q(1, 500)
    A, B = Q(3, 20), Q(17, 20)
    comp = [probe(X, 0, g)[0] for g in [[], [A], [B], [A, B]]]
    assert comp == [Q(n, 20000) for n in [932, 763, 932, 597]]
    result = dict(
        fixed=str(radius),
        hidden=e[0]["radius"],
        kkt_upper=str(val),
        cosine=analytic(),
        joint=jointrows[1]["joint"],
        midpoint=str(mid),
        dense_min=str(width),
        dense_price=t,
        dense_allocation=alloc,
        complement=[str(v) for v in comp],
    )
    dump("exact_review", result)
    print(result, anchors)


if __name__ == "__main__":
    run()
