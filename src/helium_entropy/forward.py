"""Conditional estimators receive support, covariates and encoded moments."""

from types import SimpleNamespace
import numpy as np
from scipy.special import logsumexp, softmax, entr
from scipy.optimize import least_squares
from .physics import window, response

SELECT = {
    "F1": [0],
    "F3": [0, 4, 7],
    "F5": [0, 1, 2, 4, 7],
    "noDOS": [0, 1, 2, 7],
    "F7": [0, 1, 2, 3, 4, 5, 6],
    "log": [0, 1, 2, 3, 4, 7, 6],
}


def features(e, d, name="F7"):
    x = e / 15
    return np.column_stack(
        [
            x,
            x * x,
            x**3,
            (e >= 7) & (e < 10),
            np.log(np.maximum(d, 1e-300)),
            np.exp(-0.5 * ((e - 13.5) / 0.7) ** 2),
            np.maximum(e - 15, 0) / 15,
            np.log(x),
        ]
    )[:, SELECT[name]]


def encode(z, name="F7", support="physical", prior=False, delete=None, p=None):
    if p is None:
        p = z.p
    ix = z.D > 0 if support == "physical" else p >= 1e-13
    d = z.D[ix] / z.D.sum()
    f = features(z.E[ix], d, name)
    if delete is not None:
        f = np.delete(f, delete, axis=1)
    if prior and 4 in SELECT[name]:
        f = np.delete(f, SELECT[name].index(4), axis=1)
    b = p[ix] / p[ix].sum()
    return ix, f, b @ f, d if prior else None


def span(f, m):
    A = f - f.mean(0)
    s = np.linalg.norm(A, axis=0)
    s[s == 0] = 1
    _, v, b = np.linalg.svd(A / s, full_matrices=False)
    rank = sum(v > v[0] * 1e-12)
    B = b[:rank].T / s[:, None] / v[:rank]
    return np.ascontiguousarray((f - m) @ B * np.sqrt(len(f)))


def shannon(f, m, d=None):
    X = span(f, m)
    b = np.zeros(X.shape[1])
    l = 0 if d is None else np.log(d)
    for iteration in range(100):
        a = X @ b + l
        r = softmax(a)
        g = r @ X
        H = (X.T * r) @ X - np.outer(g, g)
        h = np.linalg.lstsq(H, g, rcond=1e-14)[0]
        if np.max(abs(r @ f - m)) < 2e-11 and g @ h < 1e-17:
            break
        step = 1.0
        loss = logsumexp(a)
        while (
            step > 1e-10
            and logsumexp(a - step * (X @ h)) > loss - 0.05 * step * (g @ h) + 1e-14
        ):
            step *= 0.5
        b -= step * h
    else:
        opt = least_squares(
            lambda x: softmax(X @ x + l) @ X, b, ftol=1e-14, xtol=1e-14, gtol=1e-14
        )
        r = softmax(X @ opt.x + l)
    err = r @ f - m
    if (
        np.max(abs(err) / np.maximum(1, abs(f).max(0))) > 1e-8
        or abs(r.sum() - 1) > 1e-10
    ):
        raise ArithmeticError("moments")
    return r, dict(
        rank=X.shape[1],
        constraints=f.shape[1],
        cond=np.linalg.cond(H),
        resid=max(abs(err)),
        iterations=iteration + 1,
    )


def quality(p, r, e, W):
    dif = r - p
    q = [abs(dif).sum() / 2, abs(W @ dif).sum() / 2]
    for a, b in [(7, 10), (12, 15)]:
        mask = (e >= a) & (e < b)
        mass = p[mask].sum()
        q += (
            [abs(dif[mask]).sum() / (2 * mass), abs(r[mask].max() / p[mask].max() - 1)]
            if mass >= 1e-6
            else [0.0, 0.0]
        )
    return np.array(q)


def metrics(z, r, W):
    p = z.p
    d = r - p
    q = quality(p, r, z.E, W)
    target = response(z, p).sum()
    est = response(z, r).sum()
    return dict(
        raw_tv=q[0],
        tv_pct=100 * q[0],
        window_tv=q[1],
        roton_tv=q[2],
        roton_peak=q[3],
        maxon_tv=q[4],
        maxon_peak=q[5],
        hellinger2=0.5 * np.sum((np.sqrt(p) - np.sqrt(r)) ** 2),
        wasserstein_K=abs(d.cumsum()[:-1]) @ np.diff(z.E),
        H=entr(r).sum(),
        rho_recon=est,
        binning=target - z.rho,
        reconstruction=est - target,
        rho_error=est - z.rho,
        rel=est / z.rho - 1,
        absrel=abs(est / z.rho - 1),
        worst_bin=abs(d).argmax(),
        worst_mass=d[abs(d).argmax()],
    )


def baseline(z, name, prior=False, support="physical"):
    ix, f, m, d = encode(z, name, support, prior)
    r = np.zeros_like(z.p)
    r[ix], aux = shannon(f, m, d)
    return r, aux
