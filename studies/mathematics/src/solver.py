"""Exact gap geometry, sparse fixed-gradient LP, and latent-gradient conic program."""

from common import *
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, csr_matrix
import clarabel as cl
import itertools
from fractions import Fraction as F


def counts(tables, extra=()):
    x = np.unique(np.r_[0.0, np.concatenate(tables), np.array(extra), 1.0])
    assert x[0] == 0 and x[-1] == 1 and all(abs(sum(p) - 1) < 1e-10 for p in tables)
    C = np.array(
        [len(p) - np.searchsorted(np.sort(p), x[:-1], side="right") for p in tables]
    )
    return x, C


def box(x, d, m=0.5, L=1.5, means=None):
    h = np.diff(x)
    assert min(h) > 0 and abs(d[0] - d[-1] - 1) < 1e-9
    k = (d[:-1] - d[1:]) / h if means is None else means
    if np.min(k) < m - 1e-8 or np.max(k) > L + 1e-8:
        raise ValueError("incompatible slopes")
    center = (d[:-1] + d[1:]) * h / 2
    radius = (k - m) * (L - k) * h * h / (2 * (L - m)) if L > m else np.zeros_like(h)
    radius = np.maximum(0, radius)
    return center - radius, center + radius


def greedy(c, l, u, total=0):
    a = l.copy()
    D = total - sum(a)
    assert -1e-10 <= D <= sum(u - l) + 1e-10
    ix = np.argsort(-np.asarray(c), kind="stable")
    cap = (u - l)[ix]
    a[ix] += np.minimum(cap, np.maximum(D - np.r_[0, np.cumsum(cap)[:-1]], 0))
    return float(c @ a), a


def lp(C, l, u, strict=True):
    # Each row is one signed score advantage. The dual is a mixture of rows.
    C = np.atleast_2d(C)
    m = len(C)
    n = len(l)
    base = (l + u) / 2
    h = (u - l) / 2
    scale = max(min(np.max(h), 1e-4), 1e-9)
    A = np.c_[-C, np.ones(m)]
    eq = np.r_[np.ones(n), 0][None, :]
    b = C @ base / scale
    r = linprog(
        np.r_[np.zeros(n), -1.0],
        A_ub=csr_matrix(A),
        b_ub=b,
        A_eq=csr_matrix(eq),
        b_eq=[-sum(base) / scale],
        bounds=list(zip(-h / scale, h / scale)) + [(None, None)],
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not r.success:
        raise ArithmeticError(r.message)
    v = base + scale * r.x[:n]
    z = -r.ineqlin.marginals
    z = np.maximum(z, 0)
    z /= sum(z)
    upper = greedy(z @ C, l, u)[0]
    assert abs(v.sum()) < 1e-9 and max(l - v) < 1e-9 and max(v - u) < 1e-9
    return min(C @ v), upper, v, z


def interpolate(x, d, v, m, L):
    # Return start and length of the high-curvature subinterval in each gap.
    h = np.diff(x)
    if L == m:
        return np.zeros_like(h), np.zeros_like(h)
    D = (d[:-1] - d[1:] - m * h) / (L - m)
    B = (d[:-1] * h - m * h * h / 2 - v) / (L - m)
    if (
        min(D) < -1e-9
        or max(D - h) > 1e-9
        or np.any(B < D * D / 2 - 1e-10)
        or np.any(B > h * D - D * D / 2 + 1e-10)
    ):
        raise ValueError("invalid gap")
    D = np.clip(D, 0, h)
    return np.clip(
        h - D / 2 - np.divide(B, D, out=np.zeros_like(B), where=D > 1e-14), 0, h - D
    ), D


def conic(P, Ft, contrasts, m=0.5, L=1.5, eps=0, tol=1e-10, extra=(), whiten=False):
    """Maximize worst contrast with one shared generator. Normalize each gap to unit length."""
    x, C = counts(P, extra)
    h = np.diff(x)
    J = len(h)
    R = L - m
    assert m < 1 < L and all(len(p) == len(f) for p, f in zip(P, Ft))
    vec = np.atleast_2d(contrasts)
    nlam = sum(f.shape[1] for f in Ft)
    n = 2 * J + nlam + 1
    I = np.eye(n)
    X = I[:J]
    B = I[J : 2 * J]
    z = I[-1]
    # Green kernel for a normalized table on the two endpoints of each gap
    K = np.array([np.minimum.outer(p, x).sum(axis=0) - x * sum(p) for p in P])
    scores = R * ((K[:, 1:] * h) @ X - (np.diff(K, axis=1) * h) @ B)
    base = m * (K[:, 1:] + K[:, :-1]) @ h / 2
    eq = [h @ X]
    eb = [(1 - m) / R]
    ine = list(z - vec @ scores)
    ib = list(vec @ base)
    cuts = 2 * J
    sections = []
    for p, f in zip(P, Ft):
        mat = -R * ((x[None, 1:] <= p[:, None]) * h) @ X
        mat[:, cuts : cuts + f.shape[1]] = -f
        sections.append(slice(cuts, cuts + f.shape[1]))
        cuts += f.shape[1]
        for j, y in enumerate(p):
            if y == 0 or eps > 0:
                ine.append(mat[j])
                ib.append(m * y + eps)
            if y and eps > 0:
                ine.append(-mat[j])
                ib.append(-m * y + eps)
            if y and not eps:
                eq.append(mat[j])
                eb.append(m * y)
    lin = np.vstack([eq, ine])
    rhs = np.r_[eb, ib]
    # ||(sqrt(2)X,B-1)|| <= 1+B and same with X-B
    A = [lin]
    b = [rhs]
    if whiten:
        U, S, V = np.linalg.svd(lin[: len(eq)], full_matrices=False)
        keep = S > max(S) * 1.0e-12
        transform = U[:, keep].T / S[keep, None]
        A = [np.vstack((V[keep], ine))]
        b = [np.r_[transform @ np.array(eb), ib]]
        assert max(abs(U[:, ~keep].T @ eb), default=0) < 1.0e-10
    cones = [
        cl.ZeroConeT(sum(keep) if whiten else len(eq)),
        cl.NonnegativeConeT(len(ine)),
    ]
    for j in range(J):
        for v in (B[j], X[j] - B[j]):
            A.append(np.vstack([-v, -np.sqrt(2) * X[j], -v]))
            b.append(np.array([1.0, 0.0, -1.0]))
            cones.append(cl.SecondOrderConeT(3))
    settings = cl.DefaultSettings()
    settings.verbose = False
    settings.max_iter = 300
    settings.tol_gap_abs = settings.tol_feas = settings.tol_gap_rel = tol
    res = cl.DefaultSolver(
        csc_matrix((n, n)),
        -z,
        csc_matrix(np.vstack(A)),
        np.concatenate(b),
        cones,
        settings,
    ).solve()
    if str(res.status) not in ("Solved", "AlmostSolved"):
        return dict(status=str(res.status), lower=np.nan, upper=np.nan)
    y = np.array(res.x)
    a = y[:J]
    b = y[J : 2 * J]
    # Recover bang-bang interval coordinates and recompute scores by Green integration.
    aa = np.clip(a, 0, 1)
    pos = np.clip(
        1 - aa / 2 - np.divide(b, aa, out=np.zeros_like(b), where=aa > 1e-15), 0, 1 - aa
    )
    area = aa * (1 - pos - aa / 2)
    d0 = m / 2 + R * sum(h * ((1 - x[1:]) * aa + h * area))
    d = d0 - np.r_[0, np.cumsum((m + R * aa) * h)]
    v = d[:-1] * h - h * h * (m / 2 + R * area)
    g = np.r_[0, np.cumsum(v)]
    s = C @ v
    lo = min(vec @ s)
    residual = []
    regret = []
    for p, f, sl in zip(P, Ft, sections):
        zeta = d[np.searchsorted(x, p)] - d0 - f @ y[sl]
        err = max(np.where(p > 0, abs(zeta), np.maximum(zeta, 0)))
        residual.append(err)
        regret.append(min(2 * err, len(p) * err**2 / (2 * m)))
    violation = max(
        abs(g[-1]),
        abs(d[0] - d[-1] - 1),
        max(residual) - eps,
        max(abs(a - aa)),
        max(abs(b - area)),
        max(abs(s - (base + scores @ y))),
    )
    # Independently projected dual mixture; integrate the positive part of the residual affine kernel.
    prices = np.asarray(res.z[: len(rhs)])
    if whiten:
        prices = np.r_[
            transform.T @ np.asarray(res.z[: sum(keep)]),
            np.asarray(res.z[sum(keep) : sum(keep) + len(ine)]),
        ]
    prices[len(eq) :] = np.maximum(prices[len(eq) :], 0)
    prices[len(eq) : len(eq) + len(vec)] /= sum(prices[len(eq) : len(eq) + len(vec)])
    rem = z - prices @ lin

    def posint(a, b):
        if a >= 0 and b >= 0:
            return (a + b) / 2
        if max(a, b) <= 0:
            return 0.0
        return max(a, b) ** 2 / (2 * abs(a - b))

    dual = prices @ rhs + sum(posint(u + q, u) for u, q in zip(rem[:J], rem[J : 2 * J]))
    for p, f, sl in zip(P, Ft, sections):
        if np.linalg.matrix_rank(f[p > 0]) < f.shape[1]:
            dual = np.nan
            break
        dual += np.linalg.norm(rem[sl] @ np.linalg.pinv(f[p > 0]), 1) * (1 + eps)
    return dict(
        status=str(res.status),
        lower=lo,
        upper=dual,
        gap=dual - lo,
        solver_dual=-res.obj_val_dual,
        solver_primal=-res.obj_val,
        violation=violation,
        regret=max(regret),
        x=x,
        d=d,
        g=g,
        s=s,
        starts=x[:-1] + pos * h,
        lengths=h * aa,
        multipliers=y[2 * J : -1],
        prices=prices,
        eps=eps,
        margin=y[-1],
        interval_error=max(abs(b - area)),
    )


def mineps(P, Ft, m=0.5, L=1.5):
    x, _ = counts(P)
    h = np.diff(x)
    n = len(h) + sum(f.shape[1] for f in Ft) + 1
    rows = []
    k = len(h)
    for p, f in zip(P, Ft):
        a = np.zeros((len(p), n))
        a[:, : len(h)] = -(x[None, 1:] <= p[:, None]).astype(float) * h
        a[:, k : k + f.shape[1]] = -f
        k += f.shape[1]
        rows.extend([a, -a[p > 0]])
    A = np.vstack(rows)
    A[:, -1] = -1
    r = linprog(
        np.r_[np.zeros(n - 1), 1.0],
        A_ub=csr_matrix(A),
        b_ub=np.zeros(len(A)),
        A_eq=np.r_[h, np.zeros(n - len(h))][None, :],
        b_eq=[1.0],
        bounds=[(m, L)] * len(h) + [(None, None)] * (n - 1 - len(h)) + [(0, None)],
        method="highs",
    )
    return r.fun if r.success else np.nan
