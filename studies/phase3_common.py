"""Phase 3 entry points. Run from checkout root. All input trees are read-only."""

from pathlib import Path
import sys, os, time, hashlib, json, subprocess
import numpy as np
import pandas as pd
from multiprocessing import Pool
from common import ROOT, digest, put, csv, dump
from functools import lru_cache


def start(name):
    base = ROOT / "studies" / name
    if __name__ != "__main__":
        subprocess.run(
            ["sha256sum", "--quiet", "-c", "phase3/configs/inputs.sha256"],
            cwd=base,
            check=True,
        )
    sys.path.insert(0, str(base / "src"))
    out = Path(os.environ.get("PHASE3_OUT", base / "phase3")) / "results"
    out.mkdir(exist_ok=True, parents=True)
    return base, out, json.loads((base / "phase3/configs/protocol.json").read_text())


def batch(function, jobs, label, workers=4):
    source = Path(sys.modules[function.__module__].__file__)
    signature = hashlib.sha256(
        b"".join(
            f.read_bytes()
            for f in [Path(__file__), *sorted(source.parent.glob("*.py"))]
            if f.name not in ("plots.py", "paper.py")
        )
    ).hexdigest()[:15]
    cache = (
        ROOT / "runs/phase3" / os.getenv("PHASE3_CACHE", "cache") / label / signature
    )

    def key(x):
        return cache / (hashlib.sha256(repr(x).encode()).hexdigest() + ".json")

    missing = [j for j in jobs if not key(j).exists()]
    tic = time.monotonic()
    with Pool(int(os.getenv("PHASE3_WORKERS", str(workers)))) as pool:
        for i, (j, v) in enumerate(zip(missing, pool.imap(function, missing))):
            dump(key(j), v)
            if (i + 1) % 25 == 0:
                print(
                    label,
                    i + 1,
                    len(missing),
                    round(time.monotonic() - tic, 2),
                    flush=True,
                )
    print(
        label,
        "elapsed",
        time.monotonic() - tic,
        "cached",
        len(jobs) - len(missing),
        flush=True,
    )
    return [json.loads(key(j).read_text()) for j in jobs]
