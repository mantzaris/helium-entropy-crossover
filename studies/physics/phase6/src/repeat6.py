"""Repeat Phase 5 enclosure, interval controls and frozen 18+6 variant tests."""

import os, subprocess, sys
from b6source import P5, OUT, read, save, sha, ROOT
from pathlib import Path
import numpy as np
import pandas as pd
from multiprocessing import get_context
import shutil


def run():
    here = Path(os.environ["P5_WORK"]).resolve()
    assert str(here).startswith(str(ROOT / "runs/phase6") + "/")
    here.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, str(P5 / "src/enclose5.py")], check=True)
    for k in ["shell_hashes.json", "tube.csv"]:
        assert sha(here / k) == sha(P5 / "results" / k)
    shutil.copyfile(P5 / "results/robust.json", here / "robust.json")
    import robust5 as legacy

    old = pd.read_csv(P5 / "results/crossed.csv")
    jobs = list(old[["shape", "width", "kernel"]].itertuples(index=False, name=None))
    assert len(set(jobs)) == 24
    with get_context("spawn").Pool(2) as pool:
        rows = list(pool.imap(legacy.variant, jobs))
    comp = pd.DataFrame(rows)
    for col in old.columns:
        if old[col].dtype == object:
            assert all(comp[col] == old[col])
        else:
            np.testing.assert_allclose(comp[col], old[col], atol=2e-8, rtol=2e-8)
    print(comp.lower_margin.min(), comp.iloc[:18].lower_margin.min())
    save("cross_replay", rows)
    save(
        "tube_check",
        [
            dict(file=k, sha256=sha(here / k), equal=True)
            for k in ["tube.csv", "shell_hashes.json"]
        ],
    )


if __name__ == "__main__":
    run()
