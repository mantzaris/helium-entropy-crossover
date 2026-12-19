"""Finite hinge-game separation and least-cost enlarged continuations."""

import numpy as np
from scipy.optimize import linprog, lsq_linear
from .library import Library
from .physics import state
from .sources import *


def hinge_matrix(p):
    t = np.unique(np.r_[p.ravel(), 0.5])
    t = t[t > 0]
    H = []
    for a in p:
        b = np.sort(a)
        k = np.searchsorted(b, t)
        H.append(
            (np.r_[0, b.cumsum()][k] + (len(a) - k - 1) * t)
            / (0.5 * np.minimum(t, 1 - t))
        )
    return t, np.array(H)


def hinge_game(H, j, active):
    # Zero-sum game. Dual prices of the temperature constraints separate every unused knot.
    k = np.arange(len(H)) != j
    C = H[j] - H[k]
    for _ in range(100):
        n = len(active)
        result = linprog(
            np.r_[np.zeros(n), -1],
            A_ub=np.c_[-C[:, active], np.ones(k.sum())],
            b_ub=np.zeros(k.sum()),
            A_eq=np.r_[np.ones(n), 0][None],
            b_eq=[1],
            bounds=[(0, None)] * n + [(None, None)],
        )
        if not result.success:
            return np.nan, np.nan, active, None
        v = -result.ineqlin.marginals @ C
        low = np.min(C[:, active] @ result.x[:-1])
        if max(v) - low < 1e-7 or v.argmax() in active:
            return low, max(v), active, result.x[:-1]
        active = np.unique(np.r_[active, v.argmax()])
    return low, max(v), active, None


def ranking():
    t = np.arange(35, 121)
    p = np.stack([state(250, int(i)).p for i in t])
    L = np.sort(p)[:, ::-1].cumsum(axis=1)
    d = L[35] - L[45]
    print("crossing", d[2], d[159])
    dominance = np.array([np.min(u - L, axis=1) >= -1e-12 for u in L], int)
    write(RES / "dominance.csv", pd.DataFrame(dominance, columns=t).assign(t=t))
    write(RES / "lorenz.csv", dict(rank=np.arange(len(d)) + 1, diff=d))
    knots, H = hinge_matrix(p)
    active = np.unique(
        np.searchsorted(knots, np.geomspace(1e-13, knots.max(), 160))
    ).clip(0, len(knots) - 1)
    rows = []
    mix = []
    for j in range(len(t)):
        lo, hi, active, m = hinge_game(H, j, active)
        rows.append(
            dict(
                t=t[j],
                margin=lo,
                dual_upper=hi,
                active=len(active),
                knots=len(knots),
                competitors=dominance[j].sum() - 1,
            )
        )
        if m is not None:
            for a, b in zip(active, m):
                if b > 0:
                    mix.append(dict(t=t[j], knot=knots[a], weight=b))
    write(RES / "rankings.csv", rows)
    write(RES / "hinges.csv", mix)
    j, k = 35, 45
    write(
        RES / "reversal.csv",
        dict(
            t=t,
            prefer70=H[:, (H[j] - H[k]).argmax()],
            prefer80=H[:, (H[k] - H[j]).argmax()],
        ),
    )


def continuation():
    cross = np.load("runs/reference/cross.npz")
    data = []
    cost = []
    contrib = []
    # Longest common portion containing every point of the primary search.
    ts = np.arange(45, 106)
    ix = ts - 10
    z = np.load(archive("rbf") / "source/inputs/w00625_zero.npz")
    p = z["counts"][ix]
    p /= p.sum(1)[:, None]
    p[p < 1e-13] = 0
    p /= p.sum(1)[:, None]
    for name in ["rbf", "bspline", "chebyshev"]:
        lib = Library.legacy(name)
        s = np.load(archive(name) / "paths" / f"w00625_zero_{name}.npz")
        assert s["available"][ix].all()
        B = s["beta"][ix]
        r = s["forward"][ix]
        cap = max(lib.top, r.max(), p.max(), np.nanmax(s["forward"]))
        for f in [0.1, 0.3]:
            a = cap + f * (1 - cap)
            c = (1 - a) ** 3
            ga = (lib.phi([a]) @ B.T).ravel()
            den = (lib.phi([a / 2]) @ B.T).ravel() - ga / 2
            assert min(den) > 0
            for which in ["p", "r"]:
                M = cross[name + "_" + which][np.ix_(ix, ix)]
                for score, Y in [
                    ("raw", M),
                    ("J", (M - ga[:, None] / a) / den[:, None]),
                ]:
                    diag = Y.diagonal()
                    dist = 0.5 * (Y.diagonal(1) - diag[:-1] + diag[1:] - Y.diagonal(-1))
                    gen = 0.5 * (Y.diagonal(-1) - diag[:-1] + diag[1:] - Y.diagonal(1))
                    np.testing.assert_allclose(dist + gen, np.diff(diag), atol=1e-12)
                    for i, t in enumerate(ts):
                        data.append(
                            dict(
                                method=name,
                                cap_factor=f,
                                cap=a,
                                den=den[i],
                                which=which,
                                score=score,
                                t=t,
                                value=diag[i],
                                dist=np.r_[np.nan, dist][i],
                                gen=np.r_[np.nan, gen][i],
                                fixed50=Y[5, i],
                                fixed70=Y[25, i],
                                fixed100=Y[55, i],
                            )
                        )
            u, w, F = lib.metric()
            # Split quadrature at cap as well for exact piecewise-polynomial tails.
            x, g = np.polynomial.legendre.leggauss(12)
            keep = u < lib.top
            u = np.r_[
                u[keep],
                lib.top + (x + 1) * (a - lib.top) / 2,
                a + (x + 1) * (1 - a) / 2,
            ]
            w = np.r_[w[keep], g * (a - lib.top) / 2, g * (1 - a) / 2]
            F = lib.phi(u)
            h = (c * u - np.maximum(0, u - a) ** 3) * np.sqrt(w)
            G = (B @ F.T) * np.sqrt(w)
            dv = np.diff(G, axis=0)
            base = (dv**2).sum() / 0.01
            dc = dv @ h / (h @ h)
            uncon = base - (dc @ dc) * (h @ h) / 0.01
            target = s["entropy"][ix]
            D = np.diff(np.eye(len(ts)), axis=0)
            for j, t in enumerate(ts):
                for eps in [0.0, 1e-8]:
                    other = np.arange(len(ts)) != j
                    upper = (target[j] - target[other] - eps) / c
                    sol = lsq_linear(
                        D[:, other],
                        -dc,
                        bounds=(-np.inf, upper),
                        method="bvls",
                        tol=1e-13,
                    )
                    delta = np.zeros(len(ts))
                    delta[other] = sol.x
                    delta -= delta.min()
                    shifted = target + c * delta
                    assert (
                        sol.success and max(shifted[other]) <= shifted[j] - eps + 1e-11
                    )
                    v = ((dv + np.diff(delta)[:, None] * h) ** 2).sum() / 0.01
                    cost.append(
                        dict(
                            method=name,
                            t=t,
                            eps=eps,
                            cap=a,
                            cap_factor=f,
                            base=base,
                            tail_share=(dv[:, u > a] ** 2).sum() / 0.01 / base,
                            unconstrained=uncon,
                            forced=v,
                            price=v - uncon,
                            relative_change=v / base - 1,
                            amplitude=max(delta),
                            required_bump=(max(target[other]) - target[j] + eps) / c,
                        )
                    )
                    if j == 45 and eps > 0:
                        write(
                            RES / f"continuation_{name}_{int(10 * f)}.csv",
                            dict(t=ts, delta=delta, original=target, shifted=shifted),
                        )
        for j, t in enumerate(ts):
            diff = abs(p[j] - r[j])
            active = diff > 1e-18
            sec = ((lib.phi(r[j, active]) - lib.phi(p[j, active])) @ B[j]) / (
                r[j, active] - p[j, active]
            )
            L = np.ptp(lib.phi([0.0, max(p[j].max(), r[j].max())], 1) @ B[j])
            actual = abs(cross[name + "_p"][ix[j], ix[j]] - target[j])
            contrib.append(
                dict(
                    t=t,
                    method=name,
                    actual=actual,
                    bound=L * diff.sum() / 2,
                    secant=np.ptp(sec) * diff.sum() / 2,
                    S=target[j],
                )
            )
    write(RES / "identifiability.csv", data)
    write(RES / "forced.csv", cost)
    c = pd.DataFrame(contrib)
    for x in ["bound", "secant"]:
        c["retain_" + x] = c.S + c[x] >= (c.S - c[x]).groupby(c.method).transform("max")
    assert np.all(c.actual <= c.bound + 1e-11)
    write(RES / "localization.csv", c)


def run():
    continuation()
    ranking()
