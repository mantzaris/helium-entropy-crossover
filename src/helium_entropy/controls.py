"""Spectral surgery, changing observations and projection diagnostics."""

import numpy as np
from .sources import *
from .comparison import loadlib, bound
from .trajectory import read, path_dir
from .physics import *
from .mechanisms import predict, describe
from .learned import Fit, Shape
from .forward import encode, baseline
from .decisions import maximum, switch
from multiprocessing import Pool

CHANGES = [
    "base",
    "low",
    "lowfixed",
    "low-1",
    "low+1",
    "frozen",
    "gap-0.4",
    "gap-0.2",
    "gap0.2",
    "gap0.4",
    "wt0.5",
    "wt2",
    "wt0.25",
    "wt0.75",
]


def intervention(job):
    change, w, phase = job
    lib, track = loadlib(w)
    S = Shape(lib)
    native, old = loadlib()
    shifted = path_dir(250, w, change, 16)
    refit = (
        read(shifted / "final.pkl")["chosen"]
        if (shifted / "final.pkl").exists() and phase == 0
        else None
    )
    rows = []
    for i, t in enumerate(TEMPS):
        try:
            z = state(250, t, w, change=change, phase=phase)
        except ValueError:
            rows.append(
                dict(change=change, t=t, width=w, phase=phase, status="extra extrema")
            )
            continue
        fit = Fit(z, S)
        inherited = track[i]
        fixed = track[35]
        v = fit.evaluate(inherited["b"]) if inherited else None
        r = fit.evaluate(fixed["b"]) if fixed else None

        def score(lib, b):
            return lib.phi(z.p).sum(0) @ b["b"] if b else np.nan

        rows.append(
            dict(
                change=change,
                t=t,
                width=w,
                phase=phase,
                status="ok",
                rank=fit.d.d - 1,
                fr=z.fr,
                rr=z.rr,
                rho=z.rho,
                N=z.N,
                logratio=np.log(z.hi.max() / z.lo.max()) if z.hi.max() > 0 else np.nan,
                inherited=score(lib, inherited),
                fixed=score(lib, fixed),
                fixed_native=score(native, old[35]),
                frozen_forward=v["score"] if v else np.nan,
                frozen_tv=v["q"][0] if v else np.nan,
                fit_fixed=r["score"] if r else np.nan,
                fixed_tv=r["q"][0] if r else np.nan,
                refit=refit[i]["score"] if refit and refit[i] else np.nan,
                refit_tv=refit[i]["q"][0] if refit and refit[i] else np.nan,
                max_p=z.p.max(),
                top=lib.top,
            )
        )
    return rows


def analysis():
    jobs = [(c, 4, 0) for c in CHANGES] + [
        ("base", w, p)
        for w in [2, 4, 16]
        for p in [0, 0.25, 0.5, 0.75]
        if (w, p) != (4, 0)
    ]
    pred = []
    base = params(*curve(250, 35))
    for c, w, p in jobs:
        q, y, _, a = model(250, 35, change=c)
        if a:
            par = params(q, y)
            pred.append(
                dict(change=c, width=w, phase=p, **predict(par, w, p, weight=a))
            )
            if c.startswith("gap"):
                off = ((base["gap"] - par["gap"]) / (w / 256)) % 1
                extra = (c, w, off)
                if not any(j[0] == c and abs(j[2] - off) < 1e-10 for j in jobs):
                    jobs.append(extra)
    write(RES / "control_predictions.csv", pred)
    write("runs/controls_plan.csv", jobs)
    with Pool(3) as pool:
        tab = pd.DataFrame(sum(pool.map(intervention, jobs, chunksize=1), []))
    write(RES / "controls.csv", tab)
    out = []
    for (c, w, p), g in tab.groupby(["change", "width", "phase"]):
        a = g[g.t.between(45, 105)]
        for col in (
            "inherited",
            "fixed",
            "fixed_native",
            "frozen_forward",
            "fit_fixed",
            "refit",
        ):
            r = maximum(a.t.to_numpy() / 100, a[col].to_numpy())
            out.append(
                dict(
                    change=c,
                    width=w,
                    phase=p,
                    method=col,
                    switch=switch(g.t / 100, g.logratio)["root"],
                    **r,
                )
            )
    write(RES / "control_peaks.csv", out)


def projection():
    from scipy.special import xlogy

    rows = []
    err = []
    for w in [1, 2, 4, 8, 16]:
        for t in TEMPS:
            z = state(250, t, w, details=True)
            beam = response(z, z.p)
            var = z.var.sum()
            cov = z.cov.sum()
            occ = np.divide(z.N * z.p, z.D, out=np.zeros_like(z.D), where=z.D > 0)
            entropy = (
                KB
                * z.D
                @ (
                    np.log1p(occ)
                    + xlogy(
                        occ,
                        1 + np.divide(1.0, occ, out=np.zeros_like(occ), where=occ > 0),
                    )
                )
            )
            rows.append(
                dict(
                    t=t,
                    width=w,
                    rho=z.rho,
                    projected=beam.sum(),
                    sector=z.sectorR,
                    var=var,
                    cov=cov,
                    identity=z.rho - beam.sum() - var - cov,
                    entropy=z.s,
                    projected_entropy=entropy,
                )
            )
            if w == 4 and t in [50, 70, 80, 100]:
                for k in ["F7", "log", "F5"]:
                    ix, f, m, _ = encode(z, k)
                    r, _ = baseline(z, k)
                    v = response(z, r) - beam
                    bounds = bound(z, r, f, ix)
                    order = np.sort(abs(v))[::-1]
                    err.append(
                        dict(
                            t=t,
                            method=k,
                            actual=abs(v.sum()),
                            plain=bounds[0],
                            minimax=bounds[1],
                            mass_minus=abs(
                                0.99
                                * R
                                / z.T
                                * z.A
                                @ ((occ) * (1 + 0.99 * occ))
                                / z.rho
                                - 1
                            ),
                            mass_plus=abs(
                                1.01 * R / z.T * z.A @ (occ * (1 + 1.01 * occ)) / z.rho
                                - 1
                            ),
                            **{
                                f"top{a}": order[: int(np.ceil(len(f) * a / 100))].sum()
                                / order.sum()
                                for a in (1, 5, 10)
                            },
                        )
                    )
    df = pd.DataFrame(rows)
    assert (abs(df.identity / df.rho) < 1e-10).all()
    assert (df.projected_entropy >= df.entropy - 1e-12).all()
    assert (
        np.min(
            np.diff(
                df.pivot(index="t", columns="width", values="projected_entropy"), axis=1
            )
        )
        >= -1e-10
    )
    write(RES / "observables.csv", df)
    write(RES / "response_bounds.csv", err)
