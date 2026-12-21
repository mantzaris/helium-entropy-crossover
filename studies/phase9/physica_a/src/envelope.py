"""Adaptive order intervals. Analytic inequalities evaluated in ordinary float64."""

from bins import *
import sys, pandas as pd
from functools import lru_cache
from scipy.optimize import brentq


def enclose(p):
    p = p / p.sum(axis=1)[:, None]
    logs = np.log(p, where=p > 0, out=np.full_like(p, -1e5))
    b = logs.max(1)
    last = b.argmin()
    A = 2.0
    while np.any(A * np.delete(b, last) <= (A - 1) * b[last] + 1e-9):
        A *= 2

    @lru_cache(None)
    def evals(a):
        w = np.exp((logs - b[:, None]) * a)
        z = w.sum(1)
        values = np.log(z) + a * b if a != 1 else np.zeros(len(p))
        return values, (w * logs).sum(1) / z

    intervals = []
    events = []

    def cut(l, r, I, depth):
        m = (l + r) / 2
        L, dL = evals(l)
        R, dR = evals(r)
        M, dM = evals(m)
        k = I[M[I].argmin()]
        tol = 5e-12 * r
        discard = np.zeros(len(p), bool)
        for v, d, t in [(L, dL, l), (R, dR, r), (M, dM, m)]:
            discard |= ((v + (l - t) * d > L[k] + tol) | ((t == 1) & (l == 1))) & (
                v + (r - t) * d > R[k] + tol
            )
        J = I[~discard[I]]
        assert k in J
        flag = "one"
        if len(J) == 2 and (dL[J[1]] - dR[J[0]]) > 1e-10:
            flag = "decreasing"
        elif len(J) == 2 and (dL[J[0]] - dR[J[1]]) > 1e-10:
            flag = "increasing"
        elif len(J) > 1:
            if depth < 36:
                cut(l, m, J, depth + 1)
                cut(m, r, J, depth + 1)
                return
            flag = "unresolved"
        if len(J) == 2 and l > 1 and (L[J[0]] - L[J[1]]) * (R[J[0]] - R[J[1]]) <= 0:
            a = brentq(lambda a: evals(a)[0][J[0]] - evals(a)[0][J[1]], l, r)
            i, j = J[::-1] if flag == "decreasing" else J
            events.append(dict(alpha=a, before=temp[i], after=temp[j], direction=flag))
        intervals.append(
            dict(
                l=l,
                r=r,
                candidates=len(J),
                lo_T=temp[J[0]],
                hi_T=temp[J[-1]],
                flag=flag,
                depth=depth,
            )
        )

    l = 1.0
    while l < A:
        cut(l, 2 * l, np.arange(len(p)), 0)
        l *= 2
    intervals.append(
        dict(
            l=A,
            r=np.inf,
            candidates=1,
            lo_T=temp[last],
            hi_T=temp[last],
            flag="tail",
            depth=0,
        )
    )
    return intervals, events


def run(out):
    rows = []
    events = []
    for atm in pd.read_csv(out / "native.csv").atm.unique():
        p = np.load(
            "runs/phase4/private/p%d.npy" % round(100 * atm), allow_pickle=False
        )[25:111]
        grid, ev = enclose(p)
        rows.extend(dict(atm=atm, **r) for r in grid)
        events.extend(dict(atm=atm, **r) for r in ev)
        if len(grid) > 5000:
            raise ValueError("subdivision budget")
    d = pd.DataFrame(rows)
    ev = pd.DataFrame(events)
    print(
        d.flag.value_counts(),
        ev.direction.value_counts(),
        d.depth.max(),
        d[d.flag == "tail"].l.max(),
    )
    print(ev[ev.direction == "increasing"].head())
    d.to_csv(out / "intervals.csv", index=False)
    ev.to_csv(out / "switches.csv", index=False)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
