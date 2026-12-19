"""Native structural decoders, physical summaries and graph sensitivity."""

import time
from multiprocessing import Pool
import pandas as pd
import numpy as np
from .sources import *
from .mechanisms import physical
from .physics import state, window, response
from .forward import baseline, metrics, SELECT, encode
from .learned import Fit, Shape, Decoder
from .trajectory import path_dir, read, transform
from .paths import shortest, force, segments
from .decisions import maximum
from scipy.optimize import linprog


def simple(args):
    P, split = args
    rows = []
    for t in TEMPS:
        z = state(P, t, 4, split)
        W = window(z.edges)
        for name, prior in [(k, False) for k in SELECT] + [
            (k, True) for k in ("F1", "F3", "F5", "F7", "log")
        ]:
            timer = time.monotonic()
            info = dict(
                P=P,
                t=t,
                width=4,
                feature=name,
                method="prior" if prior else "Shannon",
                support="physical",
            )
            try:
                r, aux = baseline(z, name, prior)
                info.update(valid=True, **aux, **metrics(z, r, W))
            except ArithmeticError as e:
                info.update(valid=False, reason=str(e))
            rows.append(dict(info, elapsed=time.monotonic() - timer))
        n = z.N
        occ = 1 / np.expm1(z.E / z.T)
        p = z.D * occ
        p /= p.sum()
        rows.append(
            dict(
                P=P,
                t=t,
                width=4,
                feature="Bose",
                method="midpoint",
                support="physical",
                valid=True,
                **metrics(z, p, W),
            )
        )
    return rows


def physics_models(split="development"):
    Ps = DEV if split == "development" else TEST
    jobs = [(P, w, "linear", 0, split) for P in Ps for w in [2, 4, 16]]
    write("runs/" + split + "_physical_plan.csv", jobs)
    curve(250, 35)
    with Pool(3) as pool:
        ref = pool.map(physical, jobs, chunksize=1)
        write(RES / (split + "_states.csv"), pd.concat([r[0] for r in ref]))
        write(RES / (split + "_markers.csv"), [r[1] for r in ref])
        data = pool.map(simple, [(P, split) for P in Ps])
    write(RES / (split + "_models.csv"), sum(data, []))


def loadlib(w=4, name="F7", change="base", win=16):
    d = path_dir(250, w, change, win, name)
    return read(d / "library.pkl"), read(d / "final.pkl")["chosen"]


def conditional(args):
    P, split = args
    lib, path = loadlib()
    s = Shape(lib)
    rows = []
    for i, t in enumerate(TEMPS):
        z = state(P, t, 4, split)
        W = window(z.edges)
        for name in ["F7", "log", "F5"]:
            f = Fit(z, s, name)
            for key, j in [("transferred", i)] + [
                (f"fixed{a + 35}", a) for a in ([15, 35, 65] if name == "F7" else [35])
            ]:
                k = path[j]
                start = time.monotonic()
                o = f.evaluate(k["b"]) if k else None
                row = dict(
                    P=P,
                    t=t,
                    width=4,
                    feature=name,
                    method=key,
                    support="physical",
                    valid=bool(o),
                    rank=f.d.d - 1,
                    elapsed=time.monotonic() - start,
                    anchor=j + 35,
                )
                if o:
                    r = np.zeros_like(z.p)
                    r[f.ix] = o["r"]
                    row.update(
                        **metrics(z, r, W),
                        score=o["score"],
                        target=o["target"],
                        resid=o["resid"],
                        kkt=o["kkt"],
                    )
                rows.append(row)
    return rows


def transfer(split):
    Ps = DEV if split == "development" else TEST
    with Pool(3) as p:
        d = pd.DataFrame(sum(p.map(conditional, [(P, split) for P in Ps]), []))
    assert not d.duplicated(["P", "t", "method", "feature"]).any()
    write(RES / (split + "_conditional.csv"), d)


def graph(w):
    lib, path = loadlib(w)
    d = path_dir(250, w, "base", 16)
    L = transform(lib)
    layers = []
    scores = []
    out = []
    for i in range(10, 71):
        if not (d / f"layer{i}.pkl").exists():
            return []
        a = read(d / f"layer{i}.pkl")
        if not a:
            return []
        layers.append(np.stack([o["b"] for o in a]) @ L)
        scores.append(np.array([o["score"] for o in a]))
    cost, idx = shortest(layers)
    from scipy.spatial.distance import cdist

    def messages(l):
        m = [np.zeros(len(l[0]))]
        for a, b in zip(l, l[1:]):
            m.append((m[-1][:, None] + cdist(a, b, "sqeuclidean") / 0.01).min(0))
        return m

    fw = messages(layers)
    bw = messages(layers[::-1])[::-1]
    for j in range(len(scores)):
        v = force(layers, scores, j)
        for budget in [0.0, 0.01, 0.05]:
            allowed = fw[j] + bw[j] <= cost * (1 + budget) + 1e-16
            out.append(
                dict(
                    width=w,
                    t=j + 45,
                    budget=budget,
                    cost=cost,
                    forced=v,
                    admissible=v <= cost * (1 + budget) + 1e-16,
                    minimum=min(scores[j][allowed]),
                    maximum=max(scores[j][allowed]),
                    selected=scores[j][idx[j]],
                )
            )
    return out


def bank():
    lib, path = loadlib()
    shape = Shape(lib)
    L = transform(lib)
    anchors = np.array([40, 50, 60, 65, 70, 75, 80, 90, 100, 110, 120])
    anchors = np.array([t for t in anchors if path[t - 35]])
    B = np.stack([path[t - 35]["b"] for t in anchors])
    T = []
    S = []
    for t in TEMPS:
        a = Fit(state(250, t), shape)
        outs = [a.evaluate(b) for b in B]
        T.append([o["q"][0] if o else np.inf for o in outs])
        S.append([o["score"] if o else np.nan for o in outs])
    T = np.array(T)
    S = np.array(S)
    cost = np.sum(T, axis=0)

    from scipy.spatial.distance import pdist

    trans = pdist(B @ L, "sqeuclidean") / 0.01
    X = B @ L / np.sqrt(np.median(trans[trans > 0]))
    rows = []
    for lam in [0, 0.01, 0.1, 1, 10, "common"]:
        if lam == "common":
            if not np.isfinite(cost).any():
                continue
            ids = np.repeat(cost.argmin(), len(T))
        else:
            _, ids = shortest(
                [X * np.sqrt(lam)] * len(T), T / np.median(T[np.isfinite(T) & (T > 0)])
            )
        for i, j in enumerate(ids):
            rows.append(
                dict(
                    t=i + 35,
                    penalty=lam,
                    anchor=anchors[j],
                    raw_tv=T[i, j],
                    score=S[i, j],
                )
            )
    write(RES / "bank.csv", rows)


def bound(z, r, f, ix):
    p = z.p[ix]
    a = z.A[ix] / z.D[ix]
    k = a * (1 + z.N * (r[ix] + p) / z.D[ix])
    A = np.c_[f, np.ones(len(p))]
    B = np.vstack([A, -A])
    opt = linprog(
        np.r_[np.zeros(A.shape[1]), 1.0],
        A_ub=np.c_[B, -np.ones(len(B))],
        b_ub=np.r_[k, -k],
        bounds=(None, None),
    )
    if not opt.success:
        raise ArithmeticError(opt.message)
    from .physics import R

    d = r[ix] - p
    v = max(abs(k - A @ opt.x[:-1]))
    return (
        R
        * z.N
        / z.T
        * np.array(
            [
                np.ptp(k) * abs(d).sum() / 2,
                v * abs(d).sum() + abs(opt.x[:-1] @ (A.T @ d)),
            ]
        )
    )
