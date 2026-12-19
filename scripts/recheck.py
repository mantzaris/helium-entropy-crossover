"""Rebuild scored quantities from the locally frozen arrays, then check the verdict."""

import numpy as np, pandas as pd
from helium_entropy import protocol
from helium_entropy.forward import metrics
from helium_entropy.physics import state, window
from helium_entropy.sources import RES, write, TEMPS, TEST, sha
from helium_entropy.trajectory import read, path_dir


def run():
    lock = "results/protocol/locked_protocol.json"
    protocol.verify(lock)
    errs = []
    for P in (250,) + TEST:
        split = "development" if P == 250 else "reserved"
        saved = pd.read_csv(
            RES / ("reference_paths.csv" if P == 250 else "reserved_paths.csv")
        )
        for w in (2, 4, 16):
            loc = path_dir(P, w, "base", 16)
            final = read(loc / "final.pkl")
            lib = read(loc / "library.pkl")
            df = saved[
                (saved.P == P) & (saved.width == w) & (saved.change == "base")
            ].set_index("t")
            e = []
            for t, o in zip(TEMPS, final["chosen"], strict=True):
                z = state(P, t, w, split)
                r = np.zeros_like(z.p)
                r[z.D > 0] = o["r"]
                b = o["b"]
                chk = metrics(z, r, window(z.edges))
                chk.update(
                    score=lib.phi(r).sum(0) @ b,
                    target=lib.phi(z.p).sum(0) @ b,
                    scale=lib.scale @ b,
                )
                e.append(
                    max(
                        abs(chk[k] - df.at[t, k])
                        for k in [
                            "score",
                            "target",
                            "scale",
                            "raw_tv",
                            "window_tv",
                            "absrel",
                            "rho_recon",
                            "tv_pct",
                        ]
                    )
                )
            errs.append(
                dict(
                    P=P,
                    width=w,
                    count=len(e),
                    max_abs=max(e),
                    payload=sha(loc / "final.pkl"),
                )
            )
    assert max(row["max_abs"] for row in errs) < 1e-10
    write("runs/recheck.csv", errs)
    files = ["decisions", "mechanisms", "models", "states", "peaks"]
    a = {k: sha(RES / (k + ".csv")) for k in files}
    protocol.decide(lock)
    for k in files:
        assert a[k] == sha(RES / (k + ".csv")), k
    print("Rebuilt immutable metrics, identical evidence joins and decisions")


if __name__ == "__main__":
    run()
