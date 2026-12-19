"""Post-lock interventions. Each spawned process owns one namespace."""

import time, traceback, os
from pathlib import Path
from multiprocessing import Pool
import pandas as pd, numpy as np
from helium_entropy import trajectory as tr, library, physics
from helium_entropy.sources import write, RES, TEMPS, sha
from helium_entropy.decisions import maximum, switch
from helium_entropy.protocol import peaks
from helium_entropy.learned import Fit

ROOT = Path("runs/sensitivity")


def choose():
    d = pd.read_csv(RES / "decisions.csv").set_index("question")
    assert d.at["width", "decision"] == "mixed or unresolved"
    m = pd.read_csv(RES / "mechanisms.csv").dropna(subset=["B"])
    byB = [int(m.loc[m.B.idxmin(), "P"]), int(m.loc[m.B.idxmax(), "P"])]
    worst = int(m.loc[m.tracking_error.idxmax(), "P"])
    jobs = [
        ("intervene", 250, 4, c)
        for c in ("wt0.5", "wt2", "gap-0.4", "gap0.4", "wt0.25", "wt0.75")
    ]
    jobs += [("iterations120", 250, 4, "base"), ("aligned", 250, 4, "base")]
    for key in ["phase", "pchip"]:
        for P in [250] + byB + [worst]:
            for w in [2, 4, 16] if P == 250 else [2, 16]:
                jobs.append((key, P, w, "base"))
    return list(dict.fromkeys(jobs))


def task(args):
    key, P, w, c = args
    split = "development" if P == 250 else "reserved"
    phase = 0.25 if key == "phase" else 0.0
    # For rotated grids and PCHIP, use a compatible 2.50 atm training library.
    dest = ROOT / key
    old = tr.path_dir
    tr.path_dir = lambda *args: dest / old(*args).name
    if phase:
        tr.path_dir = lambda *args: dest / old(*args[:5], phase).name

    def local_state(*a, **kw):
        return physics.state(*a, kind="pchip" if key == "pchip" else "linear", **kw)

    tr.state = library.state = local_state
    if key == "aligned":
        tr.Fit = lambda *a, **kw: Fit(*a, **kw, overlap=0.0)
    tic = time.monotonic()
    folder = tr.path_dir(P, w, c, 16, "F7", phase)
    row = dict(variant=key, P=P, width=w, change=c, phase=phase)
    try:
        rows = pd.DataFrame(
            tr.generate(
                P,
                w,
                c,
                16,
                "F7",
                phase,
                split,
                limit=120 if key == "iterations120" else 60,
            )
        )
        sub = rows[rows.t.between(45, 105)]
        pk = maximum(sub["T"].values, sub.score.values)
        z = [local_state(P, t, w, split, c, phase=phase) for t in TEMPS]
        marker = switch(
            np.arange(35, 121) / 100, [np.log(a.hi.max() / a.lo.max()) for a in z]
        )["root"]
        rows["variant"] = key
        write(folder / "extended.csv", rows)
        out = dict(
            row,
            status="complete",
            valid=rows.valid.sum(),
            median_tv=rows.tv_pct.median(),
            dom=marker,
            pre=maximum(sub["T"].values, sub.pre.values)["peak"],
            **pk,
        )
    except Exception as err:
        folder.mkdir(exist_ok=True, parents=True)
        (folder / "error").write_text(traceback.format_exc())
        out = dict(row, status=type(err).__name__)
    return dict(out, seconds=time.monotonic() - tic)


def run():
    jobs = choose()
    ROOT.mkdir(exist_ok=True, parents=True)
    rows = []
    with Pool(4, maxtasksperchild=1) as pool:
        # Complete training before the pressure jobs.
        for group in [
            [j for j in jobs if j[1] == 250],
            [j for j in jobs if j[1] != 250],
        ]:
            for r in pool.imap_unordered(task, group):
                print(r, flush=True)
                rows.append(r)
                write(ROOT / "ledger.csv", rows)
    write(
        RES / "sensitivity.csv",
        pd.DataFrame(rows).sort_values(["variant", "P", "width", "change"]),
    )
    write(
        RES / "sensitivity_paths.csv",
        pd.concat([pd.read_csv(f) for f in sorted(ROOT.glob("*/*/extended.csv"))]),
    )


if __name__ == "__main__":
    run()
