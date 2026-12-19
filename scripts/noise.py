"""Conditional multinomial experiment. No dispersion error or retraining."""

import numpy as np, pandas as pd
from pathlib import Path
from multiprocessing import Pool
from scipy.special import entr, softmax
from helium_entropy.physics import state
from helium_entropy.forward import encode, shannon
from helium_entropy.learned import Shape, Decoder
from helium_entropy.comparison import loadlib
from helium_entropy.sources import write, RES
from helium_entropy.decisions import maximum
import time
from functools import lru_cache


@lru_cache(None)
def fitted():
    lib, path = loadlib()
    return Shape(lib), path


def sample(pair):
    t, n = pair
    dst = Path(f"runs/noise/{t}-{n}.csv")
    if dst.exists():
        return pd.read_csv(dst)
    z = state(250, t)
    mask, f, _, _ = encode(z)
    g = encode(z, "log")[1]
    p = z.p[mask]
    p = p / p.sum()
    s, path = fitted()
    baseline = Decoder(f, f.mean(0))
    rows = []
    for rep in range(200):
        rng = np.random.default_rng(np.random.SeedSequence([20261218, 8, t, n, rep]))
        phat = rng.multinomial(n, p) / n

        def add(key, r=None, score=None):
            row = dict(t=t, events=n, rep=rep, method=key, valid=r is not None)
            if r is not None:
                row.update(
                    score=score,
                    truth=abs(r - p).sum() / 2,
                    noisy=abs(r - phat).sum() / 2,
                )
            rows.append(row)

        add("observed", phat, -np.log(phat.max()))
        try:
            r, aux = shannon(g, phat @ g)
            if aux["resid"] > 1e-8:
                raise ArithmeticError
            add("Shannon-log", r, entr(r).sum())
        except (ArithmeticError, np.linalg.LinAlgError, ValueError):
            add("Shannon-log")
        # Q has exactly the same column space as [1 F]. Use the noisy means only.
        baseline.mom = np.ascontiguousarray(phat @ baseline.Q)
        baseline.m = phat @ f
        for method, index in [("fixed70", 35), ("transferred", t - 35)]:
            b = path[index]["b"]
            o = baseline.solve(s, b)
            if o is None:
                add(method)
                continue
            r, w, theta = o
            err = max(abs(r @ f - baseline.m))
            hp = (s.lib.phi([0], 1) - s.lib.phi(r, 1)) @ b
            kkt = max(abs(hp - np.clip(baseline.Q @ theta, 0, s.H[-1] @ b)))
            if err > 1e-8 or abs(r.sum() - 1) > 1e-10 or kkt > 1e-7:
                add(method)
                continue
            add(method, r, s.lib.phi(r).sum(0) @ b)
    write(dst, rows)
    return pd.DataFrame(rows)


def run():
    start = time.monotonic()
    pilot = [50, 70, 80, 100]
    tasks = [
        (t, n)
        for t in pilot + [i for i in range(45, 106) if i not in pilot]
        for n in [10000, 100000, 1000000]
    ]
    with Pool(4) as pool:
        allrows = []
        for k, d in enumerate(pool.imap_unordered(sample, tasks)):
            allrows.append(d)
            if k % 10 == 0:
                print(k, round(time.monotonic() - start, 2), flush=True)
    allrows = pd.concat(allrows).sort_values(["events", "t", "rep", "method"])
    summary = []
    for (n, t, m), d in allrows.groupby(["events", "t", "method"]):
        summary.append(
            dict(
                events=n,
                t=t,
                method=m,
                pilot=t in pilot,
                trials=len(d),
                valid=d.valid.sum(),
                mean=d.truth.mean(),
                median=d.truth.median(),
                noisy=d.noisy.median(),
                p05=d.truth.quantile(0.05),
                p95=d.truth.quantile(0.95),
            )
        )
    write(RES / "noise.csv", summary)
    peaks = []
    for (n, m, k), d in allrows.groupby(["events", "method", "rep"]):
        assert len(d) == 61
        rec = maximum(d.t.values / 100, d.score.values)
        peaks.append(dict(events=n, method=m, rep=k, **rec))
    write(RES / "noise_peaks.csv", peaks)
    print(pd.DataFrame(peaks).groupby(["events", "method"]).resolved.sum())


if __name__ == "__main__":
    run()
