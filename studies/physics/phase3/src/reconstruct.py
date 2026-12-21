"""Outcome-free spectral interpolation, block holdouts and acoustic completion."""

from spectral import *
from comparison2 import complete, measured
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import isotonic_regression
from common import read
from forecast import predict, fit

methods = ["linear", "pchip", "constrained", "quadratic", "quartic", "cubic"]


def function(q, e, method):
    if method == "linear":
        return lambda t: np.interp(t, q, e)
    if method == "pchip":
        return PchipInterpolator(q, e)
    cs = CubicSpline(q, e)
    if method == "cubic":
        return cs
    v = cs(q, 1)
    slope = np.diff(e) / np.diff(q)
    # Sufficient monotonicity condition: both dimensionless endpoint slopes in [0,3].
    for j, d in enumerate(slope):
        v[j : j + 2] = np.clip(v[j : j + 2], min(0.0, 3 * d), max(0.0, 3 * d))
    a = CubicHermiteSpline(q, e, v)
    if method == "constrained":
        return a
    _, j = split(q, e)
    r = q[j]
    sel = abs(q - r) <= 0.126
    deg = 2 if method == "quadratic" else 4
    b = np.polyfit(q[sel] - r, e[sel], deg)
    if np.min(np.polyval(np.polyder(b, 2), np.linspace(-0.055, 0.055, 50))) <= 0:
        b = np.polyfit(q[sel] - r, e[sel], 2)

    def value(x):
        t = np.clip((abs(x - r) - 0.055) / 0.060, 0, 1)
        z = t**3 * (10 - 15 * t + 6 * t**2)
        return z * a(x) + (1 - z) * np.polyval(b, x - r)

    return value


def curvejob(job):
    p, method = job
    q, e = grid(p)
    i, j = split(q, e)
    fn = function(q, e, method)
    r = q[j]
    rows = []
    for case in ["alternating", "block", "flanks", "synthetic"]:
        if case == "alternating":
            test = np.arange(len(q)) % 5 == 2
        if case == "block":
            test = abs(q - r) <= 0.026
        if case == "flanks":
            test = (abs(q - r) > 0.02) & (abs(q - r) < 0.06)
        if case == "synthetic":
            # Quartic-free independent synthetic branch with off-node minimum
            par = fit(q, e)
            t = q - r - 0.008
            u = par["gap"] + par["a"] * t * t * (1 + 0.19 * t + 0.6 * t * t)
            y = np.where(abs(t) < 0.23, u, e)
            fine = np.linspace(r - 0.055, r + 0.055, 151)
            tt = fine - r - 0.008
            truth = par["gap"] + par["a"] * tt**2 * (1 + 0.19 * tt + 0.6 * tt**2)
            err = function(q, y, method)(fine) - truth
        else:
            test &= (q > 0) & (q < q[-1])
            err = function(q[~test], e[~test], method)(q[test]) - e[test]
        rows.append(
            dict(
                P=p,
                method=method,
                case=case,
                n=len(err),
                RMSE=1e3 * np.sqrt(np.mean(err**2)),
                max_abs=1e3 * max(abs(err)),
            )
        )
    forecasts = pd.read_csv(BASE / "configs/forecast.csv")
    vals = []
    fine = np.linspace(r - 0.05, r + 0.05, 1001)
    fz = fn(fine)
    jr = fz.argmin()
    a = 0.0005
    x = fine[jr]
    curv = (fn(x + a) + fn(x - a) - 2 * fn(x)) / (2 * a * a)
    for k in [2, 4, 16]:
        for sigma in [0, 0.02]:
            f = forecasts.query("P==@p and k==@k and sigma==@sigma").iloc[0]
            sub = 64 if method != "linear" else 1
            xx = np.linspace(q[0], q[-1], sub * (len(q) - 1) + 1)
            r0 = crossing(xx, fn(xx), k / 256, sigma)
            y = r0["root"]
            simple = f.dilute if not sigma else f.blur
            vals.append(
                dict(
                    P=p,
                    method=method,
                    k=k,
                    sigma=sigma,
                    root=y,
                    curvature=curv,
                    geometry=1e3 * (f.pred - y),
                    simple=1e3 * (simple - y),
                    fit=1e3 * (f.gap - y) if "gap" in f else 0.0,
                )
            )
    return rows, vals


def sound():
    t = read("sound")
    return (t.estimated - t.vs_ultrasound) * HB * 1e10 / KB


def estimate(x, y, err, method, r, t):
    if method == "pchip":
        return PchipInterpolator(x, y)(t)
    if method == "linear":
        return np.interp(t, x, y)
    # physical-q local polynomial, heteroscedastic weights. Do not convolve across holes in row index.
    degree = 2 if method == "local2" else 4
    sample = abs(x - r) < 0.14
    u = (x[sample] - r) / 0.1
    coeff = np.polyfit(u, y[sample], degree, w=1 / np.maximum(err[sample], 1e-6))
    check = np.linspace(-0.85, 0.85, 80)
    if min(np.polyval(np.polyder(coeff, 2), check)) <= 0:
        coeff = np.polyfit(u, y[sample], 2, w=1 / np.maximum(err[sample], 1e-6))
    assert coeff[-3] > 0
    # Fit the central bowl across missing points, taper to supported flanks.
    b = np.clip((abs(t - r) - 0.070) / 0.055, 0, 1)
    z = b * b * (3 - 2 * b)
    base = PchipInterpolator(x, y)(t)
    return z * base + (1 - z) * np.polyval(coeff, (t - r) / 0.1)


def maskjob(job):
    ii, case, errtype, rep = job
    bar, x, y, de, _ = measured()[ii]
    q, e = grid(0)
    rng = np.random.default_rng(311219 + 100 * ii + rep)
    if case == "clean":
        test = np.zeros(len(x), bool)
    elif case == "fifth":
        test = np.arange(len(x)) % 5 == (ii + 1) % 5
    else:
        a, b = map(float, case.split("_"))
        test = abs(x - a) <= b + 1e-9
    test[0] = test[-1] = False
    ok = ~test
    truth = np.interp(x, q, e)
    noise = {
        "none": 0.0,
        "independent": rng.standard_normal(len(x)) * de,
        "correlated": rng.standard_normal() * de,
    }[errtype]
    vals = (truth + noise)[ok]
    b = sound().iloc[0]
    ref = {2: 0.7217372953, 4: 0.7295636323, 16: 0.7688157163}
    rows = []
    cross = []
    for method in ["linear", "pchip", "local2", "local4"]:
        if test.any():
            for src, tar, r in [
                ("synthetic", truth, 1.92),
                ("observed", y, x[ok][split(x[ok], y[ok])[1]]),
            ]:
                if src == "observed":
                    # Never center a missing bowl on withheld data. Use only the retained arm.
                    r = x[ok][split(x[ok], y[ok])[1]]
                pred = estimate(x[ok], tar[ok], de[ok], method, r, x[test])
                diff = pred - tar[test]
                rows.append(
                    dict(
                        bar=bar,
                        case=case,
                        method=method,
                        source=src,
                        n=int(test.sum()),
                        rmse=1e3 * np.mean(diff**2) ** 0.5,
                        scaled=np.mean((diff / de[test]) ** 2) ** 0.5,
                    )
                )
        if method == "linear":
            continue
        Q, E = complete(x[ok], vals, b, "Hermite")
        high = Q >= x[0]
        E[high] = estimate(x[ok], vals, de[ok], method, 1.92, Q[high])
        assert min(E[1:]) > 0
        for k in [2, 4, 16] if errtype == "none" else [4]:
            z = crossing(Q, E, k / 256)
            cross.append(
                dict(
                    mask=ii,
                    bar=bar,
                    case=case,
                    noise=errtype,
                    rep=rep,
                    method=method,
                    k=k,
                    root=z["root"],
                    error=1000 * (z["root"] - ref[k]),
                )
            )
    return rows, cross


def main():
    jobs = [
        (p, m)
        for p in [10, 125, 250, 375, 500, 750, 1000, 1250, 1500, 1750, 2000]
        for m in methods
    ]
    for f, r in zip(
        ["reconstruction", "representation"], zip(*batch(curvejob, jobs, "transfer", 3))
    ):
        d = pd.DataFrame(sum(r, []))
        csv(OUT / (f + ".csv"), d.drop(columns=["fit"], errors="ignore"))
    masks = ["clean", "fifth"] + [
        f"{r}_{w}" for r in [1.82, 1.92] for w in [0.012, 0.03, 0.06]
    ]
    jobs = [(j, c, "none", 0) for j in range(7) for c in masks]
    jobs.extend(
        (j, "clean", k, r)
        for j in [0, 3, 6]
        for k in ["independent", "correlated"]
        for r in range(16)
    )
    for f, r in zip(
        ["holdouts", "mask_validation"], zip(*batch(maskjob, jobs, "masks", 3))
    ):
        csv(OUT / (f + ".csv"), sum(r, []))


if __name__ == "__main__":
    main()
