"""Spectral forecasts, physical marker rules and phase contrasts."""

import numpy as np
from scipy.optimize import brentq
from .sources import *
from .physics import *
from .decisions import switch, maximum
import time


def ell(z):
    z = np.maximum(z, 0.0)
    j = np.floor(np.sqrt(z))
    return j + (z - j * j) / (2 * j + 1)


def length(z, theta):
    # Horizontal distance <= z in a sampled square well, in lattice units.
    z = np.asarray(z)
    m = np.sqrt(np.maximum(z, 0))

    def side(offset):
        j = np.maximum(0, np.floor(m - offset))
        den = 2 * (j + offset) + 1
        return j + np.divide(
            z - (j + offset) ** 2, den, out=np.zeros_like(m), where=den > 0
        )

    return np.where(
        z < theta**2, 0, side(theta) + side(-theta) + ((theta == 0.5) & (m == 0.5)) * 0
    )


def predict(par, w, phase=0, h=0.025, weight=1):
    w = w / 256
    b, a, r, d = [par[k] for k in ["b", "a", "qr", "gap"]]
    M = 1.59362426004**2 / np.expm1(1.59362426004)
    theta = abs(r / h - round(r / h))
    scale = a * h * h

    def height(grid):
        gap = d + theta**2 * scale if grid else d
        eta = 1 - (gap / w + phase) % 1
        z = (np.arange(-1, 3) + eta) * w
        A = (
            h * np.diff(length((gap - d + z) / scale, theta))
            if grid
            else 2 * np.diff(np.sqrt(np.maximum(z / a, 0)))
        )
        return max(A), gap, eta

    def root(A, g, exact=False, back=False):
        def residual(T):
            yr = g / T
            return (
                np.log(
                    (weight * A * r * r * b**3 + (w * g * g if back else 0))
                    / (w * M * T * T)
                )
                - yr
                - (np.log1p(-np.exp(-yr)) if exact else 0)
            )

        return (
            brentq(residual, 0.15, 1.65)
            if residual(0.15) * residual(1.65) <= 0
            else np.nan
        )

    A, g, eta = height(False)
    L, v, _ = height(True)
    return dict(
        **par,
        phase_edge=eta,
        scale=scale,
        dilute=root(A, g),
        pinned=root(2 * np.sqrt(w / a), d),
        bose=root(A, g, True),
        background=root(A, g, True, True),
        sampled=root(L, v, True),
        theta=theta,
    )


def describe(z):
    E = z.E
    p = z.p
    i = z.lo.argmax()
    j = z.hi.argmax()
    k = p.argmax()
    reg = (E >= 7) & (E < 10)
    return dict(
        N=z.N,
        rho=z.rho,
        fr=z.fr,
        rr=z.rr,
        entropy_SI=z.s,
        Cv_SI=z.cv,
        energy_SI=z.energy,
        mb_tv=z.mb_tv,
        mb_ratio=z.mb_ratio,
        mb_rho=z.mb_rho,
        i=i,
        j=j,
        k=k,
        low_E=E[i],
        high_E=E[j],
        winner_E=E[k],
        maxlow=z.lo[i],
        maxhigh=z.hi[j],
        high_part=z.hi[k] / (z.N * p[k]),
        third=k not in (i, j),
        logratio=np.log(z.hi[j] / z.lo[i]) if z.hi[j] > 0 else np.nan,
        legacy_ratio=np.log(p[reg].max() / max(p[E < 5])),
        **entropy(p),
    )


def markers(a):
    T = a["T"].to_numpy()
    lr = np.log(a.rho.to_numpy())
    x = np.log(T)
    deriv = {}
    for s in (1, 2, 3):
        deriv["L" + str(s)] = np.r_[
            np.full(s, np.nan),
            (lr[2 * s :] - lr[: -2 * s]) / (x[2 * s :] - x[: -2 * s]),
            np.full(s, np.nan),
        ]
    deriv["Lfit"] = np.r_[
        [np.nan] * 2,
        [
            np.polyfit(x[i - 2 : i + 3] - x[i], lr[i - 2 : i + 3], 2)[1]
            for i in range(2, len(x) - 2)
        ],
        [np.nan] * 2,
    ]
    for k, v in deriv.items():
        a[k] = v
    out = {}
    for col, key in [
        ("logratio", "dom"),
        ("legacy_ratio", "legacy"),
        ("fr", "number"),
        ("rr", "normal"),
    ]:
        r = switch(T, a[col] - (0.5 if col in ["fr", "rr"] else 0))
        out[key] = r["root"]
        out[key + "_bracket"] = r["bracket"]
        out[key + "_events"] = r["events"]
    sel = (T >= 0.45) & (T <= 1.05)
    for col in list(deriv) + ["H0_5", "H1", "H1_5", "H2", "H3", "H5", "H10", "Hinf"]:
        r = maximum(T[sel], a[col].to_numpy()[sel])
        out[col] = r["peak"]
        out[col + "_near"] = r["near"]
        out[col + "_valid"] = r["resolved"]
        out[col + "_global"] = T[np.nanargmax(a[col])]
    return out


def physical(args):
    P, w, kind, ph, split_id = args
    start = time.monotonic()
    forecasts = predict(params(*curve(P, 35, split_id)), w, ph / 4)
    rows = []
    for t in TEMPS:
        q, y = curve(P, t, split_id)
        i, j = split(q, y)
        z = state(P, t, w, split_id, phase=ph / 4, kind=kind)
        rows.append(
            dict(
                P=P,
                t=t,
                T=t / 100,
                atm=P / 100,
                width=w,
                width_K=w / 256,
                phase=ph,
                kind=kind,
                qm=q[i],
                qmin=q[j],
                gap_node=y[j],
                **params(q, y),
                **describe(z),
            )
        )
    series = pd.DataFrame(rows)
    rec = dict(
        P=P,
        width=w,
        kind=kind,
        phase=ph,
        **forecasts,
        **markers(series),
        third_count=int(series.third.sum()),
        seconds=time.monotonic() - start,
    )
    for k in ("dilute", "pinned", "sampled", "background", "bose"):
        rec[k + "_error"] = rec[k] - rec["dom"]
    return series, rec


def reference():
    from multiprocessing import Pool

    jobs = [
        (250, w, kind, phase, "development")
        for w in [1, 2, 4, 8, 16]
        for kind in ["linear", "pchip", "quad"]
        for phase in range(4)
    ]
    write("runs/reference/resolution-plan.csv", jobs)
    curve(250, 35)
    with Pool(4) as pool:
        res = pool.map(physical, jobs, chunksize=1)
    write(RES / "resolution.csv", [x[1] for x in res])
    tab = pd.concat([x[0] for x in res])
    tab.to_pickle("runs/reference/phase.pkl")
    write(RES / "reference.csv", tab[(tab.phase == 0) & (tab.kind == "linear")])
    checks = []
    for t in PILOT:
        v = state(250, t, 1)
        total = state(250, t, direct=True, order=64)
        for w in (1, 2, 4, 8, 16):
            for order in (16, 32, 64):
                z = state(250, t, w, order=order)
                checks.append(
                    dict(
                        t=t,
                        width=w,
                        order=order,
                        N_error=z.N / total.N - 1,
                        rho_error=z.rho / total.rho - 1,
                        disjoint_L1=abs(z.p - v.p.reshape(-1, w).sum(1)).sum(),
                        fr_error=z.fr - total.fr,
                        rr_error=z.rr - total.rr,
                    )
                )
    check = pd.DataFrame(checks)
    write(RES / "convergence.csv", check)
    assert abs(check.iloc[:, 3:]).max().max() < 1e-8
    print(
        pd.read_csv(RES / "resolution.csv").query("phase==0")[
            [
                "width",
                "kind",
                "dom",
                "legacy",
                "dilute",
                "sampled",
                "Hinf",
                "H2",
                "H1",
                "number",
                "normal",
                "L2",
            ]
        ]
    )
