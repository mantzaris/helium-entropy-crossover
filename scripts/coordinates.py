"""Materialize modest, derived plotting tables; never export source dispersion nodes."""

import numpy as np, pandas as pd
from helium_entropy.sources import RES, write, curve, audit, TEMPS
from helium_entropy.physics import state, response, params, split
from helium_entropy.forward import baseline, encode
from helium_entropy.learned import Fit, Shape
from helium_entropy.comparison import loadlib
from helium_entropy.external import svp
from helium_entropy.trajectory import read, path_dir
from helium_entropy.decisions import maximum
from helium_entropy.protocol import peaks


def run():
    q, y = curve(250, 70)
    # Low-dimensional fits for display; calculations always use source nodes.
    poly = np.polynomial.Chebyshev
    fit = poly.fit(q, y, 18)
    q2, y2 = svp()
    ix = q2 <= 3
    alt = poly.fit(q2[ix], y2[ix], 18)
    x = np.linspace(0, 3, 301)
    delta = audit()
    write(
        RES / "display_fit.csv",
        dict(
            q=x,
            reference=fit(x),
            SVP=alt(x),
            difference=alt(x) - fit(x),
            max_error=abs(fit(q) - y).max(),
            svp_max_error=abs(alt(q2[ix]) - y2[ix]).max(),
        ),
    )
    write(
        RES / "node_error.csv", dict(q=q, diff=delta[60], worst=abs(delta).max(axis=0))
    )
    lib, chosen = loadlib()
    shape = Shape(lib)
    d = pd.read_csv(RES / "reference_paths.csv").query("change=='base' and width==4")
    worst = d.loc[d.tv_pct.idxmax(), "t"]
    panels = []
    dual = []
    for t, o in zip(TEMPS, chosen):
        z = state(250, t, details=True)
        g = Fit(z, shape)
        # g' = intercept + F lambda on interior coordinates.
        X = np.c_[np.ones(len(g.p)), g.d.f]
        v = g.d.Q @ o["theta"]
        coef = np.linalg.lstsq(X, -v, rcond=None)[0]
        rec = abs(X @ coef + v).max()
        assert rec < 1e-7
        a = o["b"]
        c = lib.phi(o["r"]).sum(0)
        for j in [3, 5]:
            l = 8 - j
            dual.append(
                dict(
                    t=t,
                    term=j,
                    beta=a[j],
                    lam=coef[j + 1],
                    contribution=a[j] * c[j],
                    rotated=(a[3] + a[5]) * (c[3] + c[5]) / 2
                    if j == 3
                    else (a[3] - a[5]) * (c[3] - c[5]) / 2,
                    resid=rec,
                )
            )
        if t not in {50, 60, 70, 80, 100, worst}:
            continue
        r = baseline(z, "F7")[0]
        log = baseline(z, "log")[0]
        adapt = np.zeros_like(z.p)
        adapt[g.ix] = o["r"]
        fixed = np.zeros_like(z.p)
        fixed[g.ix] = g.evaluate(chosen[35]["b"])["r"]
        panels.append(
            pd.DataFrame(
                dict(
                    t=t,
                    width=4,
                    idx=np.arange(len(z.E)),
                    left=z.edges[:-1],
                    right=z.edges[1:],
                    p=z.p,
                    lo=z.lo / z.N,
                    hi=z.hi / z.N,
                    mixed=(z.lo * z.hi) > 0,
                    F7=r,
                    log=log,
                    adaptive=adapt,
                    fixed=fixed,
                    err_F7=(response(z, r) - z.truerho).cumsum() / z.rho,
                    err_log=(response(z, log) - z.truerho).cumsum() / z.rho,
                    err_adaptive=(response(z, adapt) - z.truerho).cumsum() / z.rho,
                    worst=t == worst,
                )
            )
        )
    for w in [2, 16]:
        z = state(250, 70, w)
        panels.append(
            pd.DataFrame(
                dict(
                    t=70,
                    width=w,
                    idx=np.arange(len(z.E)),
                    left=z.edges[:-1],
                    right=z.edges[1:],
                    p=z.p,
                    lo=z.lo / z.N,
                    hi=z.hi / z.N,
                )
            )
        )
    write(RES / "profiles.csv", pd.concat(panels))
    write(RES / "multipliers.csv", dual)
    c = np.load("runs/reference/cross.npz")["rbf_r"][35:96, 35:96]
    write(
        RES / "cross.csv",
        pd.DataFrame(c, columns=range(45, 106)).assign(t=range(45, 106)),
    )
    a = pd.read_csv(RES / "alternatives_paths.csv")
    write(RES / "alternative_peaks.csv", peaks(a))
    print("worst adaptive case", worst, abs(fit(q) - y).max())
    # Disjointness and fractional packing on the union of two supplied and independently found witnesses.
    from scipy.optimize import linprog
    from helium_entropy.inverse import exact, PAIRS

    rows = []
    for support in ["physical", "legacy"]:
        z = state(250, 70)
        ix, F, _, _ = encode(z, support=support)
        p = z.p[ix] / z.p[ix].sum()
        W = [np.searchsorted(np.flatnonzero(ix), pairs) for pairs in PAIRS]
        for j, df in (
            pd.read_csv(RES / "packing.csv")
            .query("support==@support and t==70 and feature=='F7'")
            .groupby("rep")
        ):
            pairs = df[["first", "second"]].values.astype(int)
            # The search writes indices on the common full grid.
            pairs = np.searchsorted(np.flatnonzero(ix), pairs)
            W.append(pairs)
        H = np.zeros((len(p), len(W)))
        b = []
        for j, v in enumerate(W):
            exact(F, p, v)
            H[v.ravel(), j] = 1
            b.append(min(p[v[:, 0]] - p[v[:, 1]]) / 2)
        opt = linprog(-np.array(b), A_ub=H, b_ub=np.ones(len(p)))
        assert opt.success and (H @ opt.x).max() <= 1 + 1e-12
        for j, v in enumerate(W):
            rows.append(
                dict(
                    support=support,
                    witness=j,
                    tv=b[j],
                    weight=opt.x[j],
                    union_floor=-opt.fun,
                )
            )
    write(RES / "joint_packing.csv", rows)
    print(rows)


if __name__ == "__main__":
    run()
