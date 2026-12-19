"""Full native and two additional width checks plus one pressure, from clean code."""

from helium_entropy import batch, protocol as p, inverse as inv
from helium_entropy.sources import write, RES
from helium_entropy.physics import state
from helium_entropy.forward import encode
import pandas as pd, numpy as np
import time
from pathlib import Path


def run():
    z = state(250, 70)
    assert abs(z.N / 5.446746933179011e24 - 1) < 1e-12
    for supp in ["legacy", "physical"]:
        ix, f, m, d = encode(z, "F7", support=supp)
        for pairs in inv.PAIRS:
            weights = inv.exact(
                f, z.p[ix] / z.p[ix].sum(), np.searchsorted(np.flatnonzero(ix), pairs)
            )
            assert min(weights) > 0
    print("Anchor and both rational witnesses on both supports verified", flush=True)
    batch.launch(batch.MAIN, "rerun", workers=3)
    p.verify("results/protocol/locked_protocol.json")
    batch.launch(
        [(1250, w, "base", 16, "F7", 0.0) for w in (4, 2, 16)],
        "independent",
        "reserved",
        workers=3,
    )
    comparisons = []
    for original, file, P in [
        ("reference", "rerun", 250),
        ("reserved", "independent", 1250),
    ]:

        def data(t, P=P):
            return (
                pd.read_csv(RES / (t + "_paths.csv"))
                .query("P==@P and change=='base'")
                .sort_values(["width", "t"])
                .reset_index(drop=True)
            )

        a, b = data(original), data(file)
        assert len(a) == len(b) == 258 and a.valid.equals(b.valid)
        for col in [
            "score",
            "target",
            "pre",
            "J",
            "tv_pct",
            "rho_recon",
            "kkt",
            "resid",
            "mincurv",
        ]:
            error = abs(a[col] - b[col]).max()
            assert error < 1e-8
            comparisons.append(dict(P=P, column=col, states=len(a), max_error=error))
        for col in ["peak", "resolved", "ties", "reason"]:
            assert p.peaks(a)[col].equals(p.peaks(b)[col])
    write("runs/clean_check.csv", comparisons)
    print(pd.DataFrame(comparisons))


if __name__ == "__main__":
    run()
