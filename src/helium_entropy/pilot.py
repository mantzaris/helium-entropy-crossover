"""CPU checks, deletion screen and fit timing."""

import time, resource
from .learned import Fit, Shape
from .library import learn, Library
from .sources import *
from .physics import state, response
from .forward import metrics
from functools import lru_cache
from multiprocessing import Pool


@lru_cache(None)
def library(w, k, delete):
    return Shape(learn(w, kind=k, delete=delete))


def task(key):
    w, t, k, delete, drop = key
    info = dict(
        width=w,
        t=t,
        method=k,
        deleted=delete if delete is not None else -1,
        drop_feature=drop,
    )
    start = time.monotonic()
    try:
        shape = library(w, k, delete)
        z = state(250, t, w)
        fit = Fit(z, shape, delete=delete if drop else None)
        tic = time.monotonic()
        o = fit.optimize(limit=60 if delete is None else 24)
        info.update(elapsed=time.monotonic() - tic, calls=fit.evals)
        if o is None:
            return dict(info, status="solver failed")
        r = np.zeros_like(z.p)
        r[fit.ix] = o["r"]
        return dict(
            info,
            status="ok" if o["q"][0] < 0.09999 else "ceiling",
            residual=o["resid"],
            kkt=o["kkt"],
            tv_pct=o["q"][0] * 100,
            region=max(o["q"][2:]),
            rel=response(z, r).sum() / z.rho - 1,
            scale=shape.lib.scale @ o["b"],
            peak_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
            score=o["score"],
            optimizer=str(o["log"]),
            wall=time.monotonic() - start,
        )
    except ArithmeticError as e:
        return dict(info, status=str(e), wall=time.monotonic() - start)


def run(deletions=False):
    jobs = [(w, t, "rbf", None, False) for w in [4, 2, 16] for t in PILOT]
    if deletions:
        jobs = [
            (4, t, k, j, drop)
            for k in ("rbf", "chebyshev")
            for j in [None, *range(7)]
            for drop in ([False, True] if j is not None else [False])
            for t in PILOT
        ]
    name = "deletion" if deletions else "pilot"
    write("runs/" + name + "_plan.csv", jobs)
    for w, k in set((x[0], x[2]) for x in jobs):
        library(w, k, None)
    times = []
    for n in [4] if deletions else [1, 2, 4]:
        start = time.monotonic()
        with Pool(n) as pool:
            rows = pool.map(task, jobs, chunksize=12 if deletions else 1)
        times.append(dict(workers=n, elapsed=time.monotonic() - start, n=len(rows)))
        print(times[-1], flush=True)
        write(RES / (name + ".csv"), rows)
    write(RES / (name + "_runtime.csv"), times)
