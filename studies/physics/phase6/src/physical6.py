"""Physical caps, continuum heat and pressure controls for the fixed alternatives."""

import numpy as np
import pandas as pd
import math
from b6source import read, extract, P5, save
from windows6 import pairs, response, kernel, W, Push
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from shell5 import (
    physical,
    curvature,
    measure,
    LIMIT,
    data,
    pair_loss,
    MU,
    FACTOR,
    landmarks,
)
from thermal5 import dense


def pressure():
    f = pd.read_csv(P5.parent / "phase4/results/paired.csv")
    d = f[(f.grid == "reported") & (f.selected == 1) & (f.P != 250) & (f.crossing == 1)]
    assert len(d) == 61 and d.inside.sum() == 5
    old = pd.read_csv(P5 / "results/pressure_LOO.csv")
    table = []
    summary = []
    for k, g in d.groupby("method"):
        y = g.root.to_numpy()
        x = g[["P", "peak"]].to_numpy() / 100
        assert len(np.unique(x[:, 0])) == len(x)
        for j in [1, 2]:
            errors = []
            for n, v in enumerate(x):
                keep = np.arange(len(y)) != n
                X = x[keep, :j]
                mu = X.mean(0)
                u = X - mu
                s = u.std(0)
                v0 = y[keep].mean()
                pred = v0 + ((v[:j] - mu) / s) @ np.linalg.pinv(u / s) @ (y[keep] - v0)
                a = (pred - y[n]) * 1000
                row = old[
                    (old.method == k) & (old.P_atm == v[0]) & (old["columns"] == j + 1)
                ]
                assert len(row) == 1 and abs(row.error_mK.iloc[0] - a) < 1e-8
                errors.append(abs(a))
                table.append(
                    dict(
                        method=k,
                        P_atm=v[0],
                        columns=j + 1,
                        residual_mK=a,
                        difference_mK=row.error_mK.iloc[0] - a,
                    )
                )
            summary.append(
                dict(
                    method=k,
                    columns=j + 1,
                    n=len(y),
                    mae_mK=np.mean(errors),
                    raw_median_mK=d.absolute_mK.median(),
                    inside=d.inside.sum(),
                )
            )
    save("folds", table)
    save("pressure", summary)


def controls():
    rows = []
    for name in ["Gaussian", "logistic", "Laplace", "skew", "mirror"]:

        def integral(i):
            return sum(
                quad(lambda x: response(x, name, True) * x**i, a, b, epsabs=1e-13)[0]
                for a, b in [(-80, 0), (0, 80)]
            )

        m = [integral(i) for i in range(4)]
        assert np.allclose(m[:3], [1, 0, 1], atol=1e-12, rtol=0)
        s = 0.05
        off = 0.012
        val = quad(
            lambda z: response(z, name, True), (off - W / 2) / s, (off + W / 2) / s
        )[0]
        assert abs(val - kernel(np.array([off]), s, name)[0]) < 1e-13
        rows.append(
            dict(
                kernel=name,
                mass=m[0],
                mean=m[1],
                second=m[2],
                third=m[3],
                positive_offset_K=off,
                integrated=val,
            )
        )
    assert abs(rows[3]["third"] - 0.324) < 1e-11
    save("response_moments", rows)
    q = np.array([0.0, 1.0, 2.0, 3.0])
    e = np.array([0.0, 2.0, 2.0, 4.0])
    tool = Push(q, e, 16)
    for sign, x in [(1, 2 - W), (-1, 2.0)]:
        y = np.array([x])
        assert (
            abs(
                tool.sharp(y, sign)(0.8)[0]
                - tool.sharp(y, -sign)(0.8)[0]
                - 7 / 3 / np.expm1(2 / 0.8)
            )
            < 2e-14
        )


def capacity(q, e, t):
    # Twelve-node momentum quadrature on a separate partition.
    z, v = leggauss(12)
    r = np.maximum(np.ceil(abs(np.diff(e)) / 0.08).astype(int), 1)
    i = np.repeat(np.arange(len(r)), r)
    u = (np.arange(len(i)) - np.repeat(r.cumsum() - r, r))[:, None]
    a = (u + (z + 1) / 2) / r[i, None]
    E = (e[i, None] + np.diff(e)[i, None] * a).ravel()
    Q = q[i, None] + np.diff(q)[i, None] * a
    V = (Q**2 * v * (np.diff(q)[i] / r[i] / 2)[:, None]).ravel()

    def batch(T):
        x = E[None, :] / (2 * T[:, None])
        return ((x / np.sinh(x)) ** 2) @ V

    return np.concatenate([batch(b) for b in np.array_split(t, math.ceil(len(t) / 48))])


def continuum(q, p, m):
    # Degree 9 on Chebyshev extrema, converted to positive Bernstein controls.
    n = 9
    k = 160
    a, b = 1 / 0.85, 1 / 0.35
    x = 0.5 - 0.5 * np.cos(np.pi * np.arange(n + 1) / n)
    L = (b - a) / k
    u = (a + L * (np.arange(k)[:, None] + x)).ravel()
    M = np.array(
        [[math.comb(n, j) * h**j * (1 - h) ** (n - j) for j in range(n + 1)] for h in x]
    )
    B = np.linalg.inv(M)

    def ctrl(z):
        v = capacity(q, z, 1 / u) / (u * u)
        return v.reshape(-1, n + 1) @ B.T

    h, g = ctrl(p), ctrl(m)
    assert min(g.min(), h.min()) > 0
    # F(beta)=C/beta^2, nonnegative Laplace transform. delta=a/2.
    delta = a / 2
    cap = q[-1] ** 3 / (3 * (a - delta) ** 2)
    rem = cap * (L / delta) ** (n + 1)
    quad = (
        2 * 26 * q[-1] * 12.0 ** (-24) / (1 - 1 / 12) / a**2 * np.linalg.norm(B, np.inf)
    )
    e = rem + quad
    rho = max(((h + e) / (g - e) - 1).max(), ((g + e) / (h - e) - 1).max())
    return dict(
        nodes=len(u),
        interpolation=rem,
        quadrature=quad,
        control_norm=np.linalg.norm(B, np.inf),
        analytic_ppm=rho * 1e6,
        pad_ppm=0.0002,
        upper_ppm=rho * 1e6 + 0.0002,
    )


def profile(q, p, m):
    _, _, x, y, err = data()
    d = extract()
    t = np.array([float(r["T"]) for r in d])
    Y = np.array([float(r["Y"]) for r in d])
    h = np.array([float(r["h"]) for r in d])
    w = np.array([r["pct"] / 100 for r in d])
    out = {}
    rows = []
    for name, v, u, cap in [
        ("E", np.vstack([z[np.searchsorted(q, x)] / MU - y for z in (p, m)]), err, 0.5),
        (
            "C",
            np.vstack([capacity(q, z, t) * FACTOR / Y - 1 + h for z in (p, m)]),
            w,
            0.0025,
        ),
    ]:
        a, b = 0, 20
        for _ in range(66):
            s = (a + b) / 2
            if max(-cap, np.max(v - (u - cap) * s)) <= min(
                cap, np.min(v + (u - cap) * s)
            ):
                b = s
            else:
                a = s
        sh = np.clip(
            0, max(-cap, np.max(v - (u - cap) * b)), min(cap, np.min(v + (u - cap) * b))
        )
        out[name] = b
        out["shift_" + name] = sh
        for j, z in enumerate(v):
            r = (z - sh) / (u - cap)
            rows.extend(
                dict(metric=name, side=["plus", "minus"][j], i=i, scaled=g)
                for i, g in enumerate(r)
            )
        assert b < dict(E=3.5, C=6)[name]
    ref = pair_loss(q, p, m)
    assert max(abs(ref[x] - out[x]) for x in out) < 2e-8
    return out, rows


def run():
    pressure()
    controls()
    q, b, A, d = pairs()
    rec = []
    joint = []
    shapes = []
    samples = []
    flanks = []
    assert np.all(A[np.abs(q - 1.918) > 0.19] == 0)
    for name, a in d.items():
        p, m = b + a @ A.T
        loss, rows = profile(q, p, m)
        joint.extend(dict(pair=name, **r) for r in rows)
        for side, z, v in zip(["plus", "minus"], [p, m], a):
            amp, slope = physical(q, b, z)
            curv = curvature(q, z, b)
            i, j = landmarks(q, z)
            assert (
                np.all(z[[i, j]] == b[[i, j]])
                and q[j] == 1.918
                and max(amp / 0.009, slope / 0.70, curv) < 1
            )
            x = data()[2]
            shapes.append(
                dict(
                    pair=name,
                    side=side,
                    l1=np.abs(v).sum(),
                    amp_mK=1000 * amp,
                    slope=slope,
                    curvature=curv,
                    cap=LIMIT,
                    qminimum=q[j],
                    qmaxon=q[i],
                    **measure(x, z[np.searchsorted(q, x)]),
                )
            )
        u = np.linspace(0.35, 0.85, 501)
        r = (capacity(q, p, u) / capacity(q, m, u) - 1) * 1e6
        samples.extend(dict(pair=name, T=t, ppm=v) for t, v in zip(u, r))
        prev = dense(q, p, m, 288 if name == "mixture" else 144)
        chk = continuum(q, p, m)
        assert (
            max(chk["upper_ppm"], prev["upper_ppm"]) < 1
            and chk["upper_ppm"] > prev["refined_ppm"]
        )
        rec.append(
            dict(
                pair=name,
                **loss,
                old_upper=prev["upper_ppm"],
                refined=prev["refined_ppm"],
                **chk,
            )
        )
        print(rec[-1], flush=True)
        if name == "mixture":
            for i in np.flatnonzero(abs(q - 1.918) < 0.10201):
                flanks.append(
                    dict(
                        q=q[i],
                        plus_K=p[i] - p[j],
                        minus_K=m[i] - m[j],
                        plus_mK=(p[i] - b[i]) * 1000,
                        minus_mK=(m[i] - b[i]) * 1000,
                    )
                )
    save("limits", rec)
    save("caps", shapes)
    save("joint_rows", joint)
    save("heat_profile", samples)
    save("flanks", flanks)


if __name__ == "__main__":
    run()
