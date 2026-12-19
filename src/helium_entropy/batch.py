"""Single-coordinator path ledger and bounded CPU pool."""

import os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from .sources import *
from .trajectory import generate, path_dir
import fcntl

MAIN = [(250, w, "base", 16, "F7", 0.0) for w in (4, 2, 16)]
CTR = [(250, 4, c, 16, "F7", 0.0) for c in ("low", "frozen")]
ALT = [(250, w, "base", 0, "F7", 0.0) for w in (4, 2, 16)] + [
    (250, 4, "base", 8, "F7", 0.0),
    (250, 4, "base", 16, "log", 0.0),
]


def runner(key, split):
    dest = path_dir(*key)
    dest.mkdir(exist_ok=True, parents=True)
    with (dest / "running").open("w") as f:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        print(os.getpid(), file=f, flush=True)
        tic = time.monotonic()
        try:
            rows = generate(*key, split_id=split)
            return dict(
                status="complete",
                valid=sum(x["valid"] for x in rows),
                elapsed=time.monotonic() - tic,
                digest=sha(dest / "final.pkl"),
            )
        except Exception:
            (dest / "error").write_text(traceback.format_exc())
            return dict(status="failed", elapsed=time.monotonic() - tic)


def launch(keys, label, split="development", workers=4):
    jobs = [dict(key=str(k), split=split, status="planned", planned=86) for k in keys]
    dest = "runs/" + label + "_ledger.csv"
    write(dest, jobs)
    curve(250, 35)
    with ProcessPoolExecutor(workers) as pool:
        pending = {pool.submit(runner, k, split): i for i, k in enumerate(keys)}
        for f in as_completed(pending):
            i = pending[f]
            jobs[i].update(f.result())
            write(dest, jobs)
            print(jobs[i], flush=True)
    if not all(x["status"] == "complete" for x in jobs):
        raise ArithmeticError("see per-path error logs")
    write(
        RES / (label + "_paths.csv"),
        pd.concat([pd.read_csv(path_dir(*k) / "rows.csv") for k in keys]),
    )
