"""Isolate span, support, projection and observation in a local refit. Secondary only."""

import numpy as np, pandas as pd, time, traceback
from pathlib import Path
from multiprocessing import Pool
from helium_entropy import trajectory as tr
from helium_entropy.learned import Fit
from helium_entropy.library import Library, learn
from helium_entropy.sources import write, RES, TEMPS
from helium_entropy.decisions import maximum


def one(variant):
    root = Path("runs/bridge") / variant
    root.mkdir(parents=True, exist_ok=True)
    tr.path_dir = lambda *args: root
    full = variant == "release201"
    legacy = variant in ["release201", "release86", "rebuilt86"]
    support = "legacy" if legacy else "physical"
    tr.TEMPS = range(10, 211) if full else TEMPS
    tr.Fit = lambda *a, **kw: Fit(*a, support=support, **kw)
    if variant.startswith("release"):
        lib = Library.legacy("rbf")
        lib.check = lib.sample(4097)
        lib.K = -lib.phi(lib.check, 2)
        tr.learn = lambda *a, **kw: lib
    elif variant == "rebuilt86":
        tr.learn = lambda *a, **kw: learn(4, cut=True)
    start = time.monotonic()
    try:
        d = pd.DataFrame(tr.generate())
        d["t"] = np.rint(100 * d["T"]).astype(int)
        d["variant"] = variant
        assert d.t.tolist() == list(tr.TEMPS)
        write(root / "corrected.csv", d)
        s = d[d.t.between(45, 105)]
        r = maximum(s["T"].values, s.score.values)
        return dict(
            variant=variant,
            support=support,
            n=len(d),
            valid=d.valid.sum(),
            status="complete",
            **r,
            median=s.tv_pct.median(),
            seconds=time.monotonic() - start,
        )
    except Exception as e:
        (root / "error").write_text(traceback.format_exc())
        return dict(
            variant=variant,
            support=support,
            n=len(tr.TEMPS),
            status=type(e).__name__,
            seconds=time.monotonic() - start,
        )


def run():
    jobs = ["release201", "release86", "release_physical", "rebuilt86"]
    results = []
    with Pool(4, maxtasksperchild=1) as pool:
        for v in pool.imap_unordered(one, jobs):
            results.append(v)
            write(RES / "bridge.csv", pd.DataFrame(results).sort_values("variant"))
            print(v, flush=True)
    files = [Path("runs/bridge") / j / "corrected.csv" for j in jobs]
    write(
        RES / "bridge_paths.csv",
        pd.concat([pd.read_csv(f) for f in files if f.exists()]),
    )


if __name__ == "__main__":
    run()
