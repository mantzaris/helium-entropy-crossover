"""Repeat near-tied maxima with a finer independent contact grid. Check flat atoms."""

from windows import *


def run():
    out = []
    cases = data(P, "windows").query("kind!='pchip'").copy()
    cases["gap"] = cases[["low_gap", "high_gap"]].min(axis=1)
    checks = cases.nsmallest(12, "gap")
    for r in checks.itertuples():
        q, e = curve(r.P, 35)
        w = r.k / 256
        phase = None if r.kind == "sliding" else r.phase
        a = solve(q, e, w, phase, ref=5)
        out.append(
            dict(
                P=r.P,
                kind=r.kind,
                k=r.k,
                phase=r.phase,
                coarse_gap=r.gap,
                fine_gap=min(a["low_gap"], a["high_gap"]),
                delta_mK=1000 * (a["root"] - r.root),
                low_delta_mK=1000 * (a["low_center"] - r.low_center),
                high_delta_mK=1000 * (a["high_center"] - r.high_center),
            )
        )
    summary = save(P, "near_ties", out)
    print(summary.select_dtypes("number").abs().max())
    assert summary.delta_mK.abs().max() < 0.01


if __name__ == "__main__":
    run()
