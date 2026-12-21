"""Leave-one-series-out calibration and synthetic tests. No fitted source faults."""

from paths import *
from itertools import product


def mean_curve(F):
    left = max(c.x[0] for c in F)
    right = min(c.x[-1] for c in F)
    x = np.unique(np.concatenate([c.x for c in F]))
    return Curve(x[(x >= left) & (x <= right)], lambda t: sum(c(t) for c in F) / len(F))


def anchors(f, a, b):
    q = f.heat(a, b)
    med = lambda l, r: f.final(l, f.heat(l, r) / 2)

    def score(m):
        return 2 * m - med(a, m) - med(m, b)

    m = brentq(score, a + 1e-6, b - 1e-6)
    return {
        "none": [],
        "mid": [(a + b) / 2],
        "median": [f.final(a, q / 2)],
        "hot": [b - 0.01],
        "quarters": [a + (b - a) * 0.25, a + (b - a) * 0.75],
        "split": [med(a, m), med(m, b)],
    }


def correct(f, truth, X, eta=0, dt=0):
    if not X:
        return f
    # Reference reading at indicated site z samples truth at z + dt.
    coeff = np.array([truth(z + dt) / f(z) for z in X]) * (1 + np.asarray(eta))
    cuts = (np.asarray(X[1:]) + X[:-1]) / 2
    return Curve(
        np.union1d(f.x, cuts), lambda t: f(t) * coeff[np.searchsorted(cuts, t)]
    )


def loss(f, a, b, X):
    if not X:
        return np.nan
    return quad(
        lambda t: f(t) * min(abs(t - i) for i in X),
        a,
        b,
        points=[*X, *((np.array(X[1:]) + X[:-1]) / 2), *f.x[(f.x > a) & (f.x < b)]],
        epsabs=1e-11,
        limit=150,
    )[0]


def run(out):
    d = tables()
    C = {s: make(*v) for s, v in d.items()}
    rows = []
    blocks = []
    demo = []
    device = []
    q = cfg["pulse_mJ_per_mol"]
    a = cfg["start_K"]
    for s, c in C.items():
        b = c.final(a, q)
        x, y = d[s]
        for l, r in [(0.48, 0.52), (0.645, 0.705), (0.735, 0.775)]:
            keep = (x < l) | (x > r)
            if keep.all():
                continue
            t = make(x[keep], y[keep])
            blocks.append(
                dict(
                    source=s,
                    l=l,
                    r=r,
                    n=sum(~keep),
                    err_mK=(t.final(a, q) - b) * 1000,
                    local_pct=100 * (t.heat(l, r) / c.heat(l, r) - 1),
                    point_pct=max(abs(t(x[~keep]) / y[~keep] - 1)) * 100,
                )
            )
        train = mean_curve([v for k, v in C.items() if k != s])
        h = train.final(a, q)
        for label, X in anchors(train, a, h).items():
            v = correct(train, c, X)
            err = 1000 * (v.final(a, q) - b)
            vals = []
            for level, dt in [(0.001, 0), (0.01, 0), (0, 0.001)]:
                errors = []
                for signs in product([-1, 1], repeat=len(X)):
                    for sign in [-1, 1]:
                        model = correct(train, c, X, np.array(signs) * level, sign * dt)
                        if model.heat(a, model.x[-1]) < q:
                            errors.append(np.nan)
                            continue
                        errors.append(abs(model.final(a, q) - b) * 1000)
                vals.append(max(errors))
            rows.append(
                dict(
                    test=s,
                    method=label,
                    site1=X[0] if X else None,
                    site2=X[1] if len(X) > 1 else None,
                    nominal_end=h,
                    err_mK=err,
                    energy_uJ=1000 * (v.heat(a, b) - q),
                    worst_01pct=vals[0],
                    worst_1pct=vals[1],
                    worst_1mK=vals[2],
                    distance=loss(train, a, h, X),
                )
            )
        for l, r in cfg["windows"]:
            v = c.heat(l, r)
            for label, X in anchors(train, l, r).items():
                g = correct(train, c, X)
                device.append(
                    dict(
                        a=l,
                        b=r,
                        test=s,
                        method=label,
                        resid_uJ=1000 * (g.heat(l, r) - v),
                        relative_pct=100 * (g.heat(l, r) / v - 1),
                        distance=loss(train, l, r, X),
                    )
                )
    # Synthetic curves with known truth. Median placement minimizes Lipschitz worst case
    # for one point. Distance to the chosen sites realizes the sharp error.
    base = recommended()
    h = base.final(a, q)
    for name, X in anchors(base, a, h).items():
        if X:
            answer = loss(base, a, h, X)
            z = np.union1d(base.x, np.r_[X, (np.array(X[1:]) + X[:-1]) / 2])
            truth = Curve(
                z,
                lambda t: base(t) * (1 + 0.1 * np.min(abs(t[..., None] - X), axis=-1)),
            )
            gap = truth.heat(a, h) - q
            assert abs(gap - 0.1 * answer) < 1e-10
            demo.append(
                dict(
                    method=name,
                    model="adversarial",
                    bound_mJ=0.1 * answer,
                    error_mJ=gap,
                    drift_mK=1000 * (h - truth.final(a, q)),
                )
            )
        for model, f in [
            ("common", lambda t: 1.02),
            ("linear", lambda t: 1 + 0.1 * (t - 0.6)),
            ("bow", lambda t: 1 - 0.2 * (t - 0.6) ** 2),
        ]:
            target = Curve(base.x, lambda t: base(t) * f(t))
            est = correct(base, target, X)
            demo.append(
                dict(
                    method=name,
                    model=model,
                    error_mJ=est.heat(a, h) - target.heat(a, h),
                    drift_mK=1000 * (est.final(a, q) - target.final(a, q)),
                )
            )
    # Synthetic pulse experiment, known calibration including the temperature differential.
    truth = base
    z = np.linspace(0.38, 0.81, 81)
    r = z - 0.6
    actual = z + 0.001 + 0.001 * r + 0.01 * r**2
    dz = 1 + 0.001 + 0.02 * r
    raw = truth(actual) * dz
    for method, f in [
        ("as-read", make(z, raw)),
        ("axis-only", make(actual, raw)),
        ("corrected", make(actual, raw / dz)),
        ("noise", make(actual, raw / dz * (1 + 0.001 * np.cos(np.arange(len(z)))))),
    ]:
        demo.append(
            dict(
                method=method,
                model="thermometry",
                error_mJ=f.heat(a, h) - q,
                drift_mK=1000 * (f.final(a, q) - h),
            )
        )
    for name, ar in [
        ("blocks", blocks),
        ("holdout", rows),
        ("synthetic", demo),
        ("anchors", device),
    ]:
        pd.DataFrame(ar).to_csv(out / (name + ".csv"), index=False)
    df = pd.DataFrame(rows)
    print(df.pivot(index="method", columns="test", values="err_mK").round(4))
    print(
        df.groupby("method")[["worst_01pct", "worst_1pct", "worst_1mK"]].max().round(4)
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
