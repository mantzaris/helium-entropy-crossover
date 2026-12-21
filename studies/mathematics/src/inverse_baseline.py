from common import *
from fractions import Fraction as F
from scipy.optimize import minimize_scalar


def audit(out):
    from verify_orders import verify
    from helium_entropy.physics import state
    from helium_entropy.forward import encode
    from helium_entropy.library import Library
    from helium_entropy.sources import archive

    z = state(250, 70)
    a = read("order_active").query("support=='physical' and feature=='F7' and t==70")
    ix, f, *_ = encode(z, "F7", "physical")
    pairs = np.searchsorted(np.flatnonzero(ix), a[["first", "second"]].values)
    p = z.p[ix] / z.p[ix].sum()
    wt = verify(p, f, pairs)
    assert np.allclose(wt, a.weight) and read("order_grid").certified.sum() == 516
    w = read("witness").query("support=='physical' and case==1")
    pr = np.searchsorted(np.flatnonzero(ix), w[["first", "second"]].values)
    v = verify(p, f, pr)
    floor = np.min(p[pr[:, 0]] - p[pr[:, 1]]) / 2
    assert abs(floor - 0.0003192986) < 1e-9
    rec = (
        read("forced")
        .query("method=='rbf' and cap_factor==.1 and eps>0 and t==90")
        .iloc[0]
    )
    graph = read("graph").query("budget==.01").groupby("width").admissible.sum()
    assert graph[4] == 6 and graph[16] == 1
    lib = Library.legacy("rbf")
    with np.load(archive("rbf") / "paths/w00625_zero_rbf.npz") as ar:
        b = ar["beta"][35:96]
        r = ar["forward"][35:96]
    tab = read("continuation_rbf_1")
    assert max(lib.top, r.max()) < rec.cap and len(r) == 61
    a = rec.cap
    delta = tab.delta.values
    cuts = np.unique(
        np.r_[0, 1e-5 * np.expm1(np.linspace(0, lib.L, 501)), lib.top, a, 1]
    )
    x, g = np.polynomial.legendre.leggauss(18)
    u = (cuts[:-1, None] + np.diff(cuts)[:, None] * (1 + x) / 2).ravel()
    weights = (np.diff(cuts)[:, None] * g / 2).ravel()
    h = lambda t: (1 - a) ** 3 * t - np.maximum(t - a, 0) ** 3
    old = lib.phi(u) @ b.T
    alt = old + h(u)[:, None] * delta
    cost = lambda y: weights * np.sum(np.diff(y, axis=1) ** 2, axis=1) / 0.01
    A = cost(old).sum()
    B = cost(alt).sum()
    above = cost(old)[u > a].sum() / A
    assert abs(B / rec.forced - 1) < 1e-8 and abs(A / rec.base - 1) < 1e-8
    assert abs(above - rec.tail_share) < 1e-7
    sc = np.array([sum(lib.phi(v) @ c) for v, c in zip(r, b)])
    shifted = sc + h(r).sum(1) * delta
    assert np.argmax(shifted) == 45
    for cap in (a, rec.cap * 1.5, 0.35):
        val, mid = lib.phi([cap, cap / 2]) @ b.T
        J = (sc - val / cap) / (mid - val / 2)
        new = (shifted - (val + delta * h(cap)) / cap) / (
            mid - val / 2 + delta * (h(cap / 2) - h(cap) / 2)
        )
        tab[f"J_{cap:.4f}"] = J
        tab[f"Jchange_{cap:.4f}"] = new - J
    tab["mass_error"] = r.sum(1) - 1
    tab["max_coordinate"] = r.max(1)
    tab["score_error"] = shifted - tab.shifted
    tab["stored_eligible"] = abs(tab.mass_error) < 1e-10
    csv(out / "archived.csv", tab)
    vals = dict(
        cases=516,
        exact_min_weight=min(v),
        elementary_TV=floor,
        packed_TV=read("joint_packing").union_floor.iloc[0],
        cap=a,
        archived_cost=A,
        forced_cost=B,
        tail_share=above,
        domain_cost=cost(old)[u <= a].sum(),
        enlarged_best=rec.unconstrained,
        change=B / A - 1,
        premium=B - rec.unconstrained,
        native=graph[4],
        coarse=graph[16],
        raw_error=max(abs(tab.mass_error)),
        forced_margin=shifted[45] - np.delete(shifted, 45).max(),
    )
    csv(out / "audit.csv", [vals])
    print(vals)
    return ["audit.csv", "archived.csv"]


def integ(u, segments):
    return sum(
        k
        * (
            (min(u, b) ** 2 - min(u, a) ** 2) / 2
            + u * (b - max(a, u)) * (b > u)
            - u * (b * b - a * a) / 2
        )
        for a, b, k in segments
    )


def primitive(u, segments):
    slope = sum(k * (b - a) * (1 - (a + b) / 2) for a, b, k in segments)
    return slope * u - sum(
        k * (max(u - a, 0) ** 2 - max(u - b, 0) ** 2) / 2 for a, b, k in segments
    )


def deriv(u, segs):
    return sum(
        k * ((b - a) * (1 - (a + b) / 2) - max(0, min(u, b) - a)) for a, b, k in segs
    )


def example(sign=1, extreme=False):
    cells = {1: 1, 2: -1, 15: -1, 16: 1}
    if extreme:
        cells = {1: 1, 2: -1, 5: -1, 6: 1, 9: -1, 10: 1, 13: 1, 14: -1}
    return [
        (F(j, 32), F(j + 1, 32), 1 + sign * F(cells.get(j, 0), 2)) for j in range(32)
    ]


def pair():
    return [[F(x, 32) for x in row] for row in ((13, 11, 7, 1), (15, 9, 5, 3))]


def fixtures(out):
    p, q = pair()
    r = []
    assert [sum(i * x for i, x in enumerate(z)) for z in [p, q]] == [F(7, 8)] * 2
    assert [sum(i * i * x for i, x in enumerate(z)) for z in [p, q]] == [
        F(3, 2),
        F(7, 4),
    ]
    for mode in ("simple", "sharp"):
        for sign in [-1, 0, 1]:
            seg = example(sign, mode == "sharp")
            for x in p + q + [F(0), F(1)]:
                assert deriv(x, seg) == F(1, 2) - x and integ(x, seg) == primitive(
                    x, seg
                )
            s, t = [sum(integ(x, seg) for x in z) for z in (p, q)]
            assert s - t == F(sign, 2048 if mode == "simple" else 512)
            if not sign:
                assert s == t == F(171, 512)
            n = np.array([-1.0, 3.0, -3.0, 1.0])
            for z in (p, q):
                v = np.array(z, float)
                assert abs(n @ v) < 1e-14
                obj = lambda h: -sum(float(primitive(x, seg)) for x in v + h * n)
                fit = minimize_scalar(
                    obj,
                    bounds=(max(-v[n > 0] / n[n > 0]), min(-v[n < 0] / n[n < 0])),
                    method="bounded",
                    options={"xatol": 1e-14},
                )
                assert abs(fit.fun - obj(0)) < 1e-13
                r.append(
                    dict(
                        case=mode,
                        sign=sign,
                        state="p" if z == p else "q",
                        score=str(s if z == p else t),
                        difference=str(s - t),
                        move=fit.x,
                        regret=obj(0) - fit.fun,
                    )
                )
    for sign in (-1, 0, 1):
        seg = [
            (F(0), F(2, 5), F(1)),
            (F(2, 5), F(7, 10), 1 + F(sign, 2)),
            (F(7, 10), F(1), 1 - F(sign, 2)),
        ]
        for n, v, den in [("p", [40, 30, 20, 10], 350), ("q", [34, 28, 22, 16], 366)]:
            s = sum(integ(F(k, 100), seg) for k in v)
            assert s == F(den + 45 * sign, 1000)
            r.append(dict(case="tail", sign=sign, state=n, score=str(s)))
    csv(out / "fixtures.csv", r)
    return ["fixtures.csv"]
