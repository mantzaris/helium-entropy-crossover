from liquid import *
import pandas as pd
import sys


def run(out):
    data = tables()
    rows = []
    for m, shift in [(m, [0] * 3) for m in methods] + [
        ("scaled", [-1, 1, 0]),
        ("scaled", [1, -1, 0]),
    ]:
        q = []
        err = []
        for (x, y), d in zip(data.values(), shift):
            f = make(x, y, m, d / 1000)
            v = f.heat(0.4, 0.8)
            verify = (
                exact(x + d / 1000, y, 0.4, 0.8)
                if m == "scaled"
                else f.heat(0.4, 0.8, n=22)
            )
            q.append(v)
            err.append(abs(v - verify))
        rows.append(
            dict(
                method=m,
                shifts_mK="/".join(map(str, shift)),
                **dict(zip(sources, q)),
                span_pct=100 * np.ptp(q) / q[0],
                err_mJ=max(err),
            )
        )
    d = pd.DataFrame(rows)
    print(d.to_string(index=False))
    assert d.err_mJ.max() < 1e-8
    np.testing.assert_allclose(
        d.span_pct,
        [3.5533, 3.5990, 3.5433, 3.5591, 4.6638, 1.9685, 5.1624],
        rtol=0,
        atol=0.00005,
    )
    np.testing.assert_allclose(
        d[sources].iloc[0], [10.847233, 11.232669, 11.064979], rtol=0, atol=0.00000051
    )
    d.to_csv(out / "replay.csv", index=False)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
