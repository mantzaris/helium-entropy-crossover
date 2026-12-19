"""Read-only independent check on released state metrics. Needs no restricted inputs."""

import json
from pathlib import Path
import pandas as pd, numpy as np
from helium_entropy.sources import sha, RES


def check():
    root = RES / "protocol"
    lock = sha(root / "locked_protocol.json")
    assert (root / "checksum.sha256").read_text().split()[0] == lock
    receipt = json.loads((root / "spectrum_receipt.json").read_text())
    assert receipt["lock"] == lock and receipt["sha256"] == sha(
        root / "spectrum_forecasts.csv"
    )
    for p, v in json.loads((root / "locked_protocol.json").read_text())[
        "hashes"
    ].items():
        assert sha(p) == v, p
    a = pd.read_csv(RES / "reserved_paths.csv")
    assert (
        len(a) == 1290 and a.valid.all() and not a.duplicated(["P", "width", "t"]).any()
    )
    assert a.kkt.max() < 1e-7 and a.resid.max() < 1e-8 and a.mincurv.min() >= 0.000999
    d = pd.read_csv(RES / "mechanisms.csv").set_index("P")
    s = pd.read_csv(RES / "reserved_states.csv")
    m = pd.read_csv(RES / "models.csv")
    err = []
    for P, r in d.iterrows():
        for w in (2, 4, 16):
            rows = a[(a.P == P) & (a.width == w) & a.t.between(45, 105)]
            winner = rows.loc[rows.score.idxmax(), "t"]
            if winner in [45, 105]:
                assert pd.isna(r["A" + str(w)]) and r["flag" + str(w)] == "boundary"
            else:
                assert winner / 100 == r["A" + str(w)]
            q = s[(s.P == P) & (s.width == w)].sort_values("t")
            y = np.log(q.maxhigh / q.maxlow).values
            (i,) = np.where((y[1:] > 0) & (y[:-1] < 0))[0]
            x = (q.t.iloc[i] - y[i] / (y[i + 1] - y[i])) / 100
            assert abs(x - r["D" + str(w)]) < 1e-12
        if np.isfinite(r.A16):
            err.append(abs((r.A16 - r.A2) - (r.D16 - r.D2)))
        for name, feature, field in [
            ("Shannon", "F7", "ref"),
            ("Shannon", "log", "simple_ref"),
            ("transferred", "F7", "tv"),
        ]:
            b = m[(m.P == P) & (m.feature == feature) & (m.method == name) & m.valid]
            assert len(b) == 86 and abs(b.raw_tv.median() - r[field]) < 1e-12
    z = pd.read_csv(RES / "decisions.csv").set_index("question")
    assert abs(np.median(err + [0]) - z.at["width", "lower"]) < 1e-12
    assert abs(np.median(err + [np.inf]) - z.at["width", "upper"]) < 1e-12
    wins = (d.tv <= 0.9 * d.ref) & (d.response < d.base_response)
    assert wins.sum() == z.at["conditional", "wins"] == 2
    assert z.at["pressure", "decision"] == "unresolved" and len(err) == 4
    print(
        "Verified lock, 1290 accepted fits, five pressure rows, four width contrasts, and conditional medians."
    )


if __name__ == "__main__":
    check()
