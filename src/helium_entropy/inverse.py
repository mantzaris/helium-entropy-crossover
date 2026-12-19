"""Ordering alternatives and quantitative error floors."""

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import eye, vstack, hstack, csr_matrix
from fractions import Fraction as Q
from .physics import state
from .forward import features, baseline
from .sources import RES, write, TEMPS
from itertools import combinations
import sympy as sp

PAIRS = [
    np.array(
        [[214, 8], [554, 235], [235, 555], [286, 565], [2, 294], [595, 355], [415, 629]]
    ),
    np.array(
        [[61, 42], [549, 40], [87, 39], [9, 240], [6, 548], [247, 573], [275, 462]]
    ),
]


def order(p, f):
    i = np.argsort(-p)
    D = np.diff(f[i], axis=0)
    same = np.diff(p[i]) == 0
    if same.all():
        return 0, np.zeros(f.shape[1])
    s = abs(D).max(0)
    D = D / np.where(s > 0, s, 1.0)
    v = linprog(
        np.zeros(f.shape[1]),
        A_ub=-D[~same],
        b_ub=-np.ones(sum(~same)),
        A_eq=D[same] if same.any() else None,
        b_eq=np.zeros(sum(same)) if same.any() else None,
        bounds=(None, None),
        options={"time_limit": 0.5, "maxiter": 2500},
    )
    if v.success and (
        min(D[~same] @ v.x) < 0.99999 or np.max(abs(D[same] @ v.x), initial=0) > 1e-7
    ):
        return 4, None
    return v.status, v.x


def exact(f, p, pairs):
    a, b = pairs.T
    assert np.all(p[a] > p[b])
    M = sp.Matrix(
        [
            [
                sp.Rational(float(f[j, k])) - sp.Rational(float(f[i, k]))
                for i, j in pairs
            ]
            for k in range(f.shape[1])
        ]
        + [[1] * len(a)]
    )
    y = sp.Matrix([0] * f.shape[1] + [1])
    v = M.gauss_jordan_solve(y)[0]
    assert M * v == y and min(v) > 0
    return v


def moment_bound(p, f, a, b, tol=0.0):
    n = len(p)
    # r=p+d+ - d-, so d- <= p and d+ >=0.
    H = csr_matrix(np.c_[np.ones(n), f].T)
    H = hstack([H, -H])
    g = np.zeros(n)
    g[a] = 1
    g[b] = -1
    B = csr_matrix(np.r_[g, -g][None])
    y = np.array([p[b] - p[a]])
    if tol:
        B = vstack([B, H.tocsr()[1:], -H.tocsr()[1:]])
        y = np.r_[y, np.full(2 * f.shape[1], tol)]
        H = H.tocsr()[:1]
    opt = linprog(
        np.ones(2 * n) / 2,
        A_ub=B,
        b_ub=y,
        A_eq=H,
        b_eq=np.zeros(H.shape[0]),
        bounds=np.c_[np.zeros(2 * n), np.r_[np.full(n, np.inf), p]],
        options={
            "primal_feasibility_tolerance": 1e-10,
            "maxiter": 2500,
            "time_limit": 1.5,
            "dual_feasibility_tolerance": 1e-10,
        },
    )
    return opt.fun if opt.success else np.nan


def find_witness(p, f, ids):
    # A strict subset suffices. Only certify the final active rows with exact arithmetic.
    a, b = np.triu_indices(len(ids), 1)
    a, b = ids[a], ids[b]
    a, b = np.where(p[a] > p[b], a, b), np.where(p[a] > p[b], b, a)
    g = p[a] - p[b]
    ix = np.argsort(-g)
    a, b, g = a[ix], b[ix], g[ix]
    F = f[b] - f[a]
    lo = 0
    hi = len(g)
    best = None
    for _ in range(17):
        if lo >= hi:
            break
        k = (lo + hi) // 2
        A = F[: k + 1]
        scale = abs(A).max(0)
        A = A[:, scale > 0] / scale[scale > 0]
        # Minimize uniform slack. The row prices of this small-column LP
        # yield the alternative certificate when a zero projection is optimal.
        result = linprog(
            np.r_[np.zeros(A.shape[1]), 1.0],
            A_ub=np.c_[-A, -np.ones(len(A))],
            b_ub=-np.ones(len(A)),
            bounds=[(None, None)] * A.shape[1] + [(0.0, None)],
            method="highs-ds",
            options={"time_limit": 2.0, "maxiter": 2000},
        )
        if result.success and result.fun > 0.99:
            j = np.where(result.ineqlin.marginals < 0)[0]
            pairs = np.c_[a[j], b[j]]
            try:
                exact(f, p, pairs)
            except (AssertionError, ValueError, TypeError):
                lo = k + 1
                continue
            hi = k
            best = pairs
        else:
            lo = k + 1
    return best


def run():
    out = []
    witness = []
    bounds = []
    for t in TEMPS:
        print(t, flush=True)
        z = state(250, t)
        for support in ["physical", "legacy"]:
            ix = z.D > 0 if support == "physical" else z.p >= 1e-13
            p = z.p[ix] / z.p[ix].sum()
            e = z.E[ix]
            for name in ["F7", "log", "F5"]:
                f = features(e, z.D[ix] / z.D.sum(), name)
                status, _ = order(p, f)
                row = dict(
                    t=t,
                    support=support,
                    feature=name,
                    n=len(p),
                    rank=np.linalg.matrix_rank(f - f.mean(0)),
                    status=status,
                )
                if t in (50, 70, 80, 100):
                    r, _ = baseline(z, name, support=support)
                    row["achieved"] = abs(r[ix] - p).sum() / 2
                    if t == 70 and name == "F7":
                        for k, pairs in enumerate(PAIRS):
                            assert ix[pairs].all()
                            loc = np.searchsorted(np.flatnonzero(ix), pairs)
                            v = exact(f, p, loc)
                            a, b = loc.T
                            D = f[b] - f[a]
                            M = np.vstack([D[:, :6].T, np.ones(len(a))])
                            M /= abs(M).max(1)[:, None]
                            cond = np.linalg.cond(M, np.inf)
                            vmin = float(min(v))
                            for (i, j), (u, l), weight in zip(pairs, loc, v):
                                witness.append(
                                    dict(
                                        support=support,
                                        case=k,
                                        first=i,
                                        second=j,
                                        pa=p[u],
                                        pb=p[l],
                                        gap=p[u] - p[l],
                                        weight=float(weight),
                                        exact_residual=0,
                                        condition=cond,
                                        relative_stability=vmin
                                        / (float(max(v)) + vmin)
                                        / cond,
                                    )
                                )
                            row[f"floor{k}"] = min(p[a] - p[b]) / 2
                            if k == 1:
                                for tol in [0.0, 1e-6]:
                                    vals = [
                                        moment_bound(p, f, i, j, tol) for i, j in loc
                                    ]
                                    row[
                                        "moment_floor" if not tol else "noisy_floor"
                                    ] = min(vals)
                    # Rotate through energy bands plus locally dense low-energy bins.
                    pool = np.where(e < 9.95)[0]
                    ids = np.unique(
                        np.r_[
                            pool[::11],
                            pool[(e[pool] > 8.45) & (e[pool] < 8.90)],
                            pool[::11],
                        ]
                    )
                    group = []
                    for rep in range(4 if t == 70 and name == "F7" else 1):
                        a = find_witness(p, f, ids)
                        if a is None:
                            break
                        group.append(a)
                        ids = ids[~np.isin(ids, a)]
                        for u, l in a:
                            bounds.append(
                                dict(
                                    t=t,
                                    support=support,
                                    feature=name,
                                    rep=rep,
                                    first=np.flatnonzero(ix)[u],
                                    second=np.flatnonzero(ix)[l],
                                    gap=p[u] - p[l],
                                )
                            )
                    if group:
                        row["packed"] = sum(
                            min(p[g[:, 0]] - p[g[:, 1]]) / 2 for g in group
                        )
                        assert row["packed"] <= row["achieved"] + 1e-9
                out.append(row)
    write(RES / "feasibility.csv", out)
    write(RES / "witness.csv", witness)
    write(RES / "packing.csv", bounds)
