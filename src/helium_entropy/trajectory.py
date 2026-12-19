"""Deterministic path fitting. Checkpoints are private, portable public tables are separate."""

import os, time, json, hashlib, pickle
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize, LinearConstraint
from scipy.linalg import block_diag
from .library import learn, Library
from .learned import Shape, Fit
from .sources import TEMPS, RES, write, sha
from .physics import state, window
from .paths import shortest, segments, force
from .forward import metrics


def persist(file, obj):
    tmp = file.with_suffix(".part")
    with tmp.open("wb") as stream:
        pickle.dump(obj, stream, protocol=5)
    tmp.replace(file)


def read(file):
    with file.open("rb") as stream:
        return pickle.load(stream)


def path_dir(P, w, change, win, name="F7", phase=0.0):
    return Path("runs/paths") / f"{P}_{w}_{change}_{win}_{name}_{phase}"


def best(items):
    valid = [s for s in items if s is not None]
    return min(valid, key=lambda s: (s["q"][1], s["q"][0])) if valid else None


def quality_gradient(fit, out):
    jac = fit.deriv(out)
    r = out["r"]
    err = r - fit.p
    rows = [0.5 * np.sign(err) @ jac, 0.5 * np.sign(fit.W @ err) @ (fit.W @ jac)]
    for low, high in [(7, 10), (12, 15)]:
        ix = (fit.e >= low) & (fit.e < high)
        p = fit.p[ix]
        if p.sum() < 1e-6:
            rows.extend([np.zeros(jac.shape[1])] * 2)
        else:
            k = np.argmax(r[ix])
            rows.extend(
                [
                    0.5 * np.sign(err[ix]) @ jac[ix] / p.sum(),
                    np.sign(r[ix][k] - p.max()) * jac[ix][k] / p.max(),
                ]
            )
    return np.stack(rows)


def polish(fits, chosen, caps, ids, L):
    s = fits[0].shape
    B = np.stack([chosen[i]["b"] for i in ids])
    v = np.array([s.coords(b) for b in B])
    n = len(v)
    ctx = [
        i
        for i in range(max(0, ids[0] - 1), min(len(fits), ids[-1] + 2))
        if chosen[i] is not None
    ]
    u = np.stack([chosen[i]["b"] for i in ctx])
    offset = ids[0] - ctx[0]
    sel = slice(offset, offset + n)
    base = np.sum(np.diff(u @ L, axis=0) ** 2)
    if base <= 1e-26:
        return 0

    def fun(x):
        u[sel] = s.b0 + x.reshape(v.shape) @ s.A.T
        h = np.diff(u @ L, axis=0)
        g = np.zeros_like(u)
        g[1:] += 2 * h @ L.T
        g[:-1] -= 2 * h @ L.T
        return (h * h).sum() / base, (g[sel] @ s.A).ravel() / base

    cache = [{} for _ in ids]
    keep = [(1.0, v.ravel())]

    def calc(x):
        rows = []
        outs = []
        for j, (i, c) in enumerate(zip(ids, x.reshape(v.shape))):
            k = c.tobytes()
            if k not in cache[j]:
                b = s.make(c)
                o = fits[i].evaluate(b, False, False)
                cache[j][k] = o
            a = cache[j][k]
            outs.append(a)
            rows.append(a["q"] if a else np.full(6, 10.0))
        margins = caps[ids] - np.stack(rows)
        if margins.min() >= -1e-10 and fun(x)[0] < 1:
            keep.append((fun(x)[0], x.copy()))
        return margins, outs

    def jac(x):
        arr = calc(x)[1]
        return block_diag(
            *[
                -quality_gradient(fits[i], o) if o else np.zeros((6, v.shape[1]))
                for i, o in zip(ids, arr)
            ]
        )

    con = s.constraint
    constraints = [
        LinearConstraint(block_diag(*([con.A] * n)), np.tile(con.lb, n), np.inf),
        dict(type="ineq", fun=lambda x: calc(x)[0].ravel(), jac=jac),
    ]
    opt = minimize(
        fun,
        v.ravel(),
        jac=True,
        method="SLSQP",
        constraints=constraints,
        options={"maxiter": 16, "ftol": 1e-9},
    )
    for a in [1, 0.5, 0.1, 0.01, 0.001]:
        calc(v.ravel() + a * (opt.x - v.ravel()))
    for val, x in sorted(keep, key=lambda a: a[0]):
        if val >= 1:
            break
        bb = s.b0 + x.reshape(v.shape) @ s.A.T
        if (s.lib.K @ bb.T).min() < 0.000999 or min(
            s.lib.minimum(b)[0] for b in bb
        ) < 0.000999:
            continue
        outs = [fits[i].evaluate(b) for i, b in zip(ids, bb)]
        if all(
            o is not None and (o["q"] <= caps[i] + 1e-10).all()
            for i, o in zip(ids, outs)
        ):
            for i, o in zip(ids, outs):
                chosen[i] = o
            break
    return opt.status


def transform(lib, cap=1.0):
    u, w, F = lib.metric(cap)
    return np.linalg.qr(F * np.sqrt(w[:, None]))[1].T


def select(layers, L):
    chosen = [None] * len(layers)
    for lo, hi in segments([bool(a) for a in layers]):
        costs = [np.stack([o["b"] for o in a]) @ L for a in layers[lo:hi]]
        _, indices = shortest(costs)
        for i, j in enumerate(indices, lo):
            chosen[i] = layers[i][j]
    return chosen


def generate(
    P=250,
    w=4,
    change="base",
    win=16,
    name="F7",
    phase=0.0,
    split_id="development",
    resume=True,
    limit=60,
):
    dest = path_dir(P, w, change, win, name, phase)
    dest.mkdir(parents=True, exist_ok=True)
    tic = time.monotonic()
    tag = hashlib.sha256(
        (
            "".join(
                sha(Path(__file__).with_name(f))
                for f in [
                    "physics.py",
                    "library.py",
                    "learned.py",
                    "solve.cpp",
                    "trajectory.py",
                    "forward.py",
                    "paths.py",
                ]
            )
            + str(limit)
            + sha("requirements.lock")
        ).encode()
    ).hexdigest()
    if (dest / "id").exists() and (dest / "id").read_text() != tag:
        raise ValueError(f"Incompatible checkpoint {dest}")
    (dest / "id").write_text(tag)
    if resume and (dest / "final.pkl").exists():
        return read(dest / "final.pkl")["rows"]

    def log(msg):
        with (dest / "log").open("a") as h:
            print(os.getpid(), round(time.monotonic() - tic, 2), msg, file=h)

    log("start")
    if P == 250:
        lib = learn(w, change, name, phase=phase)
    else:
        lib = read(path_dir(250, w, "base", 16, name) / "library.pkl")
    persist(dest / "library.pkl", lib)
    shape = Shape(lib)
    fits = [
        Fit(state(P, t, w, split_id, change, phase=phase), shape, name, win / 256)
        for t in TEMPS
    ]
    L = transform(lib)
    n = len(fits)
    log("initialized")
    base = [None] * n
    records = []
    for direction, ids in [
        ("center", range(n)),
        ("up", range(n)),
        ("down", reversed(range(n))),
    ]:
        previous = None
        for i in ids:
            file = dest / f"{direction}{i}.pkl"
            pr = fits[i]
            if resume and file.exists():
                o = read(file)
            else:
                pr.d.theta = None
                o = pr.optimize(None if direction == "center" else previous, limit)
                persist(file, o)
            if o is not None:
                previous = o["b"]
            base[i] = best([base[i], o])
            records.append(
                dict(
                    t=i + 35,
                    direction=direction,
                    valid=o is not None,
                    tv=o["q"][0] if o else np.nan,
                    score=o["score"] if o else np.nan,
                    termination=str(o["log"]) if o else "failed",
                )
            )
            if i % 10 == 0:
                log((direction, i, pr.evals))
    write(dest / "sweeps.csv", records)
    startgraph = time.monotonic()
    caps = np.zeros((n, 6))
    layers = []
    for i, (fit, b) in enumerate(zip(fits, base)):
        file = dest / f"layer{i}.pkl"
        if b is None or max(b["q"][:2]) >= 0.09999:
            layers.append([])
            continue
        caps[i] = 2 * b["q"]
        caps[i, :2] = np.minimum(caps[i, :2], 0.09999)
        if resume and file.exists():
            layers.append(read(file))
            continue
        near = [a["b"] for a in base[max(0, i - 2) : i + 3] if a is not None]
        candidates = near + [
            (1 - x) * a + x * c
            for a, c in zip(near, near[1:])
            for x in [0.1, 0.25, 0.5, 0.75, 0.9]
        ]
        good = []
        for beta in candidates:
            o = fit.evaluate(beta)
            if o and np.all(o["q"] <= caps[i] + 1e-10):
                good.append(o)
        layers.append(good)
        persist(file, good)
        if i % 10 == 0:
            log(("graph", i, len(good)))
    log("graph done")
    pre = select(layers, L)
    observed = select(layers, transform(lib, lib.top))
    chosen = pre.copy()
    timing = [startgraph - tic, time.monotonic() - startgraph]
    for k in range(2):
        begin = time.monotonic()
        status = []
        for a, b in segments([bool(x) for x in chosen]):
            cuts = [a] + list(range(a + (2 if k else 5), b, 5)) + [b]
            for u, v in zip(cuts, cuts[1:]):
                status.append(polish(fits, chosen, caps, list(range(u, v)), L))
        log(("refine", k, status))
        timing.append(time.monotonic() - begin)
        persist(dest / f"pass{k}.pkl", chosen)
    rows = []
    for i, (fit, o) in enumerate(zip(fits, chosen)):
        z = fit.z
        row = dict(
            P=P,
            t=i + 35,
            T=z.T,
            width=w,
            change=change,
            win=win,
            phase=phase,
            feature=name,
            method="adaptive",
            valid=o is not None,
            rank=fit.d.d - 1,
            attempts=fit.evals,
            nodes=len(layers[i]),
            top=lib.top,
            baseline=base[i]["score"] if base[i] else np.nan,
        )
        if o:
            b = o["b"]
            r = np.zeros_like(z.p)
            r[fit.ix] = o["r"]
            a = max(lib.top, 0.1) + 0.1 * (1 - max(lib.top, 0.1))
            x, y = lib.phi([a / 2, a]) @ b
            row.update(
                score=o["score"],
                target=o["target"],
                pre=pre[i]["score"],
                observed=observed[i]["score"],
                J=(o["score"] - y / a) / (x - y / 2),
                mincurv=lib.minimum(b)[0],
                maxprob=max(r.max(), z.p.max()),
                resid=o["resid"],
                kkt=o["kkt"],
                scale=lib.scale @ b,
                **metrics(z, r, window(z.edges, win / 256)),
            )
        rows.append(row)
    persist(
        dest / "final.pkl", dict(rows=rows, chosen=chosen, caps=caps, timing=timing)
    )
    write(dest / "rows.csv", rows)
    log(("done", timing))
    return rows
