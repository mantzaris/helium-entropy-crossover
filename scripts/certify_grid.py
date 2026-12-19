"""Post-screen certificate search. Omit unused comparisons, retain exact alternatives."""

import numpy as np, pandas as pd
from scipy.optimize import linprog
from helium_entropy.inverse import exact
from helium_entropy.sources import write, RES, TEMPS
from helium_entropy.physics import state
from helium_entropy.forward import encode
from multiprocessing import Pool


def attempt(p, f, ids, step):
    order = ids[np.argsort(p[ids])[::-1]]
    a, b = order[:-step], order[step:]
    positive = p[a] > p[b]
    a, b = a[positive], b[positive]
    A = f[b] - f[a]
    scale = abs(A).max(0)
    A = A[:, scale > 0] / scale[scale > 0]
    A = A / np.maximum(np.max(abs(A), axis=1, keepdims=True), 1.0e-100)
    sol = linprog(
        np.r_[np.zeros(A.shape[1]), 1.0],
        A_ub=np.c_[-A, -np.ones(len(A))],
        b_ub=-np.ones(len(A)),
        bounds=[(None, None)] * A.shape[1] + [(0, None)],
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
            "time_limit": 0.5,
        },
    )
    if sol.success and sol.fun > 0.99:
        i = sol.ineqlin.marginals < 0
        pairs = np.c_[a[i], b[i]]
        try:
            v = exact(f, p, pairs)
            return pairs, v
        except (ValueError, AssertionError, TypeError):
            pass


def runone(t):
    z = state(250, t)
    rows = []
    active = []
    for supp in ["physical", "legacy"]:
        for feat in ["F7", "log", "F5"]:
            ix, f, _, _ = encode(z, feat, supp)
            p = z.p[ix] / z.p[ix].sum()
            bins = np.flatnonzero(ix)
            best = 0
            winner = None
            for top, stride, step in [
                (9.95, 1, 1),
                (9.95, 3, 1),
                (9.95, 7, 1),
                (14.9, 1, 1),
                (20, 1, 1),
                (9.95, 1, 4),
                (9.95, 2, 7),
                (12, 1, 3),
                (27.75, 1, 1),
            ]:
                ids = np.where(z.E[ix] < top)[0][::stride]
                ans = attempt(p, f, ids, step)
                if ans is None:
                    continue
                pairs, v = ans
                gap = min(p[pairs[:, 0]] - p[pairs[:, 1]]) / 2
                if gap > best:
                    best = gap
                    winner = (pairs, v)
            row = dict(
                t=t,
                support=supp,
                feature=feat,
                certified=winner is not None,
                floor=best,
            )
            rows.append(row)
            if winner is not None:
                for (a, b), weight in zip(*winner):
                    active.append(
                        dict(
                            t=t,
                            support=supp,
                            feature=feat,
                            first=bins[a],
                            second=bins[b],
                            weight=float(weight),
                            gap=p[a] - p[b],
                        )
                    )
    return rows, active


def run():
    with Pool(4) as pool:
        results = pool.map(runone, TEMPS)
    d = pd.DataFrame(sum([x[0] for x in results], []))
    write(RES / "order_grid.csv", d)
    write(RES / "order_active.csv", sum([x[1] for x in results], []))
    print(d.groupby(["feature", "support"]).certified.sum())
    print(d[~d.certified].head(15))
    # Prove common-family failure by inclusion, even when a separate shared feasibility program is poorly scaled.
    out = []
    for (feature, support), g in d.groupby(["feature", "support"]):
        for length in (2, 5, 86):
            v = g.sort_values("t").certified.astype(int).rolling(length).sum().dropna()
            out.append(
                dict(
                    feature=feature,
                    support=support,
                    span=length,
                    blocks=len(v),
                    ruled_out=int(sum(v > 0)),
                )
            )
    write(RES / "shared_exact.csv", out)


if __name__ == "__main__":
    run()
