"""Nonlinear pulse tolerances, calibration scenarios and pressure discrepancy screen."""

from design import *
from itertools import combinations


def compute(out):
    data = tables()
    cs = {s: make(*v) for s, v in data.items()}
    a = 0.4
    Q = 10.0
    dev = []
    for raw in [
        (0, 0, 0),
        (-1, -1, -1),
        (1, 1, 1),
        (-1, 1, 0),
        (1, -1, 0),
        (-2, 2, 0),
        (2, -2, 0),
    ]:
        f = [calibrated(c, d=0.001 * i) for c, i in zip(cs.values(), raw)]
        heat = [c.heat(a, 0.8) for c in f]
        pulse = [1000 * c.final(a, Q) for c in f]
        dev.append(
            dict(
                mK="/".join(map(str, raw)),
                span_pct=100 * np.ptp(heat) / heat[0],
                span_mK=np.ptp(pulse),
                **dict(zip(sources, pulse)),
            )
        )
    # A single scalar offset can always be tuned to one integral in range.
    # Adjust W and P toward Greywall at fixed start. Validate other pulses.
    match = []
    target = cs["Greywall"]
    for s, c in cs.items():
        d = brentq(
            lambda d: calibrated(c, d=d).heat(0.4, 0.8) - target.heat(0.4, 0.8),
            0,
            0.008,
        )
        f = calibrated(c, d=d)
        for l, r in cfg["windows"]:
            match.append(
                dict(
                    source=s,
                    d_mK=1000 * d,
                    a=l,
                    b=r,
                    residual_pct=100 * (f.heat(l, r) / target.heat(l, r) - 1),
                    residual_mK=1000 * (f.final(l, target.heat(l, r)) - r),
                )
            )
    rec = recommended()
    b = rec.final(a, Q)
    op = []
    for l, r in [(a, b)] + list(map(tuple, cfg["windows"])):
        q = rec.heat(l, r)
        for label, X in anchors(rec, l, r).items():
            if not X:
                continue
            for eta in [0, 0.001, 0.005, 0.01]:
                slopes = []
                for sign in (-1, 1):
                    v = r + sign * 0.001
                    h = rec.heat(l, v)
                    slopes.append((abs(q - h) - eta * h) / loss(rec, l, v, X))
                op.append(
                    dict(
                        a=l,
                        b=r,
                        Q=q,
                        method=label,
                        site1=X[0],
                        site2=X[1] if len(X) > 1 else None,
                        eta=eta,
                        Lmax=min(slopes),
                        feasible=min(slopes) >= 0,
                    )
                )
    # Compare historical path corrections only as a screen for affected legacy results.
    p = expansion()
    tt = sorted(
        (t, c, 0.02 if s == "Wiebes" else 0.01)
        for s, (x, y) in data.items()
        for t, c in zip(x, y)
    )
    x, y, pct = np.array(tt).T
    prior = pd.read_csv(
        "studies/physics/phase6/results/source_crosswalk.csv"
    ).h.to_numpy()
    i, j, k = np.array(list(combinations(range(len(x)), 3))).T
    lam = (1 / x[j] - 1 / x[k]) / (1 / x[i] - 1 / x[k])

    def gaps(h):
        hi = np.log(y * x * x * (1 - h + pct))
        lo = np.log(y * x * x * (1 - h - pct))
        return lo[j] - lam * hi[i] - (1 - lam) * hi[k]

    check = []
    for mult in (0, 1, 2):
        old = gaps(mult * prior)
        new = gaps(mult * p(x) / y)
        check.append(
            dict(
                mult=mult,
                old=int(sum(old > 0)),
                new=int(sum(new > 0)),
                membership_changes=int(sum((old > 0) != (new > 0))),
                nearest_zero=min(abs(new)),
                largest_gap=max(new),
            )
        )
    for name, rows in [
        ("offsets", dev),
        ("harmonize", match),
        ("lipschitz", op),
        ("impact", check),
    ]:
        pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False)
    print(pd.DataFrame(dev).round(4).to_string(index=False))
    print(pd.DataFrame(check).to_string(index=False))


if __name__ == "__main__":
    compute(Path(sys.argv[1]))
