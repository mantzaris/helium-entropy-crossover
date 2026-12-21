"""Check every cone and LP sign, earlier solver summaries and adverse cases."""

from controls6 import *
from collections import Counter
import pandas as pd


def run():
    z = pd.read_csv(OUT / "spin_controls.csv")
    t = pd.read_csv(OUT / "spin_intervals.csv")
    a = grid()
    X = np.array([[v / U for v in r["p"]] for r in a])
    g = np.arange(4) - 1.5
    F = np.stack([np.ones(4), g, g * g], axis=1)
    old = pd.read_csv(P3 / "results/spin.csv")
    checks = []
    bad = []
    for scope, q in z.groupby("scope"):
        assert len(q) == 168
        assert (
            (q.lp_outer >= q.certified_inner - 1e-10)
            & (q.lp_inner <= q.certified_outer + 1e-10)
        ).all()
        assert (
            (q.cone_outer >= q.certified_inner - 1e-10)
            & (q.cone_inner <= q.certified_outer + 1e-10)
        ).all()
        assert (
            ((q.lp_inner > 1e-9) & (q.certified_inner > 1e-9))
            | ((q.lp_outer < -1e-9) & (q.certified_outer < -1e-9))
        ).all()
        for row in q.itertuples():
            if row.cone_error <= 1e-8:
                continue
            assert scope == "all"
            costs = np.zeros(87)
            costs[row.case : row.case + 2] = [row.sign, -row.sign]
            for name, mat, tol in [
                ("as saved", F, 1e-10),
                ("orthogonal", np.linalg.qr(F)[0], 1e-11),
            ]:
                r = conic(X, [mat] * len(X), costs, m=0.2, L=6, tol=tol)
                bad.append(
                    dict(
                        case=row.case,
                        sign=row.sign,
                        method=name,
                        status=r["status"],
                        violation=r["violation"],
                        inner=r["lower"],
                        outer=r["upper"],
                        passed=r["violation"] < 1e-8,
                    )
                )
            assert (
                bad[-1]["passed"]
                and r["lower"] <= row.certified_outer + 1e-10
                and r["upper"] >= row.certified_inner - 1e-10
            )
        checks.append(
            dict(
                scope=scope,
                solves=len(q),
                max_lp_gap=(q.lp_outer - q.lp_inner).max(),
                max_cone_gap=(q.cone_outer - q.cone_inner).max(),
                max_cert_gap=(q.certified_outer - q.certified_inner).max(),
                lp_error=q.lp_error.max(),
                cone_error=q.cone_error.max(),
                cone_above_tol=(q.cone_error > 1e-8).sum(),
                raw_qp_above_tol=(t[scope + "_raw_feas"] > 1e-8).sum(),
                almost=sum(v.count("AlmostSolved") for v in t[scope + "_status"]),
            )
        )
    assert len(bad) == 2
    save("solver_checks", checks)
    save("solver_retry", bad)
    print(checks, bad)
    for k in ["lo", "hi"]:
        assert max(abs(old[k] - t["pair_" + k])) < 1e-8
    u = pd.read_csv(P3 / "results/regimes.csv")
    s = pd.read_csv(P3 / "results/summary.csv")
    stats = []
    for row in s.itertuples():
        g = u[(u.group == row.group) & (u["mode"] == row.mode)]
        c = Counter(g.status)
        assert (
            row.systems == len(g)
            and c["incompatible"] == row.incompatible
            and c["unique"] == row.unique
            and c["multiple"] == row.multiple
        )
        assert g.calls.sum() == row.calls and g.bad.sum() == row.failures
        stats.append(
            dict(
                group=row.group,
                mode=row.mode,
                n=len(g),
                unique=c["unique"],
                incompatible=c["incompatible"],
                multiple=c["multiple"],
                solves=int(g.calls.sum()),
                attempts_failed=int(g.bad.sum()),
                open_pairs=int(g.open.sum()),
                possible=int(g.possible.sum()),
            )
        )
    assert u.calls.sum() == 5860 and u.bad.sum() == 25
    save("prior_counts", stats)
    s = pd.read_csv(OUT / "path_checks.csv")
    q = s.query("pct==100")
    assert q[q.excluded].drop_duplicates(["P", "peak"]).shape[0] == 28
    assert q.bracket.sum() == 5 and not q[q.excluded].bracket.any()
    nxt = pd.read_csv(OUT / "next_pairs.csv")
    for mask, z in nxt.groupby("mask"):
        assert (
            z.shape[0] == 101
            and z.forced.sum() == 43
            and (z.order == "peak").sum() == 53
        )
        g = z[z.selected == 1]
        assert (
            len(g) == 61
            and (g.order == "peak").sum() == 45
            and g.both.sum() == 20
            and g.forced.sum() == 41
        )
    print("All earlier classification, summary and overlap checks passed")


if __name__ == "__main__":
    run()
