from spectral import *
from scipy.optimize import linprog, minimize
from scipy.spatial.distance import cdist
from comparison2 import measured
from functools import lru_cache

epsilons = 10.0 ** (-np.arange(2, 7))
sigmas = (0, 5, 20, 50)
obsQ = np.arange(0, 2.301, 0.002)


@lru_cache(None)
def model():
    q, e = grid(0)
    i, j = split(q, e)
    v = np.where(q > q[i], (e - e[j]) / 0.06, 0)
    # Column scales are physical increments in K. Coefficients are dimensionless.
    B = [
        0.0015 * e * np.exp(-((q / 0.14) ** 4)),
        0.004 * np.where(q > q[i], np.exp(-v / 5), 0),
    ]
    for a in [0.28, 0.65, 1.4, 3.2, 7.0, 16.0]:
        B.append(0.68 * 0.06 * v * np.exp(-v / a))
    for a in [0.40, 1.6, 6.0]:
        B.append(0.03 * v * v / a * np.exp(-v / a))
    B = np.column_stack(B)
    B[0] = 0
    keep = np.diff(e) != 0
    for b in B.T:
        r = max(
            abs(b).max() / 0.009,
            np.max(abs(np.diff(b)[keep] / np.diff(e)[keep])) / 0.70,
            1,
        )
        b /= r
    # enforce equality on flat chords including the far tail
    for k in np.flatnonzero(~keep):
        B[k + 1] = B[k]
    return q, e, B


def observation(a, n=6, T=Tobs):
    q, e, B = model()
    return thermal(q, e + B @ a, n=n, T=T)


def linear():
    q, e, B = model()
    Q, E, V = quadrature(q, e, 10, 0.25)
    L = np.column_stack([np.interp(Q, q, b) for b in B.T])
    rows = []
    for t in Tobs:
        x = E / t
        f = np.exp(-x) / (-np.expm1(-x)) ** 2
        z = 1 / np.tanh(x / 2)
        a = V * x * x * f
        b = V * Q * Q * f
        rows.append(
            np.array([(a * (2 / x - z) / t) @ L / a.sum(), (-b * z / t) @ L / b.sum()])
        )
    return np.array(rows)


def onegradient(job):
    s, i = job
    q, e, B = model()

    def value(f):
        return crossing(q, e + f * B[:, i], s=s / 1000)

    m = value(-0.002)
    p = value(0.002)
    u = value(0.001)
    v = value(-0.001)
    return dict(
        sigma=s,
        mode=i,
        gradient=(u["root"] - v["root"]) / 0.002,
        coarse=(p["root"] - m["root"]) / 0.004,
        center_change=max(abs(u[k] - v[k]) for k in ("high", "low")),
    )


def extras(obs):
    q, e, B = model()
    i, j = split(q, e)
    flank = np.array(
        [
            np.interp(q[j] + x, q, B[:, l])
            for x in [-0.065, -0.03, 0.03, 0.065]
            for l in range(B.shape[1])
        ]
    ).reshape(4, -1)
    A = []
    if obs in "CF":
        A.append(B[1] / e[1] / 0.00005)
    if obs in "DF":
        A.extend(flank / 0.0002)
    if obs in "EF":
        A.append(B[j] / 0.0002)
    return np.array(A).reshape(-1, B.shape[1])


def design(job):
    s, epsilon, obs, g, J = job
    g = np.array(g)
    J = np.array(J)
    L = J[:, 0] if obs not in "BF" else J.reshape(-1, len(g))
    H = 2 * np.vstack([L / epsilon, extras(obs)])
    d = len(g)
    A = np.r_[H, -H]
    fit = linprog(
        np.r_[-g, g] * 1e4,
        np.vstack([np.c_[A, -A], np.ones(2 * d)]),
        np.ones(len(A) + 1),
        bounds=(0, None),
        method="highs",
        options={"threads": 1},
    )
    assert fit.success
    a = fit.x[:d] - fit.x[d:]

    # For the exact log constraint, smoothly deform the linear optimal ray.
    def score(x):
        v = np.log(observation(x) / observation(-x))
        return np.max(abs(v if obs in "BF" else v[:, 0]))

    cap = np.log1p(epsilon) * (1 - 2e-6)

    def scale(a):
        return (
            1
            if score(a) <= cap
            else brentq(lambda u: score(a * u) - cap, 0, 1, xtol=1e-10)
        )

    f = scale(a)
    return dict(
        sigma=s, tol=epsilon, obs=obs, linear=2 * g @ a, scale=f, coeff=(f * a).tolist()
    )


def measure(job):
    name, a = job
    q, e, B = model()
    a = np.array(a)
    y = e + B @ a
    assert abs(a).sum() <= 1.000001 and np.all(
        np.sign(np.diff(y)) == np.sign(np.diff(e))
    )
    x = thermal(q, y, Tobs, n=8)
    z = dict(label=name, cv=x[:, 0].tolist(), rho=x[:, 1].tolist(), coeff=a.tolist())
    for s in sigmas:
        z["t" + str(s)] = crossing(q, y, s=s / 1000)["root"]
    return z


def pairwise(vals):
    q, e, B = model()
    i, j = split(q, e)
    a = np.array([v["coeff"] for v in vals])
    C = np.array([v["cv"] for v in vals])
    R = np.array([v["rho"] for v in vals])

    def lin(vals):
        return cdist(vals, vals, "chebyshev")

    cv = lin(np.log(C))
    rn = lin(np.log(R))
    probes = np.column_stack([np.interp(obsQ, q, b) for b in B.T])

    def filt(o):
        return (lin(a @ extras(o).T) <= 1 + 1e-7) if o in "CDEF" else True

    rows = []
    instruments = []
    best = []
    for s in sigmas:
        t = np.array([v["t" + str(s)] for v in vals])
        G = abs(t[:, None] - t) * 1000
        for eps in epsilons:
            eligible = cv <= np.log1p(eps)
            for obs in "ABCDEF":
                mask = eligible & filt(obs)
                if obs in "BF":
                    mask &= rn <= np.log1p(eps)
                ix = np.unravel_index(np.where(mask, G, -1).argmax(), G.shape)
                rows.append(
                    dict(
                        sigma=s,
                        tol=eps,
                        obs=obs,
                        diameter=G[ix],
                        pairs=int(np.triu(mask, 1).sum()),
                        left=int(ix[0]),
                        right=int(ix[1]),
                        cv=np.expm1(cv[ix]),
                        rho=np.expm1(rn[ix]),
                    )
                )
            # Exact discrete one-query minimax by first surviving pair in decreasing separation order.
            l, r = np.where(np.triu(eligible, 1))
            order = G[l, r].argsort()[::-1]
            l = l[order]
            r = r[order]
            grid = np.arange(0, len(obsQ), 5)
            diff = a[l] - a[r]
            bestd = np.full(len(grid), np.nan)
            for start in range(0, len(diff), 128):
                left = np.flatnonzero(np.isnan(bestd))
                if not len(left):
                    break
                hits = abs(
                    diff[start : start + 128] @ probes[grid[left]].T
                ) <= 0.0002 * (1 + 1e-8)
                keep = np.any(hits, axis=0)
                which = start + np.argmax(hits[:, keep], axis=0)
                bestd[left[keep]] = G[l[which], r[which]]
            bestd = np.nan_to_num(bestd)
            for x, y in zip(obsQ[grid], bestd):
                instruments.append(dict(sigma=s, tol=eps, q=x, diameter=y))
            best.append(
                dict(
                    sigma=s,
                    tol=eps,
                    minimum=min(bestd),
                    first_q=obsQ[grid[bestd.argmin()]],
                    nmin=int((bestd == min(bestd)).sum()),
                )
            )
    csv(OUT / "diameter.csv", rows)
    csv(OUT / "one_probe.csv", instruments)
    csv(OUT / "best_probe.csv", best)
    # One gain error per entire calorimetric curve. The pair nuisance spans +/- 2*10^-4 log units.
    logs = np.log(C)
    calibration = []
    for eps in epsilons:
        lo = np.full_like(cv, np.inf)
        hi = -lo.copy()
        for col in logs.T:
            diff = col[:, None] - col
            lo = np.minimum(lo, diff)
            hi = np.maximum(hi, diff)
        off = np.clip((lo + hi) / 2, -2e-4, 2e-4)
        matched = np.maximum(hi - off, off - lo) <= np.log1p(eps)
        for s in sigmas:
            t = np.array([v["t" + str(s)] for v in vals])
            calibration.append(
                dict(
                    tol=eps,
                    sigma=s,
                    diameter=np.max(abs(t[:, None] - t) * matched) * 1000,
                    pairs=int(np.triu(matched, 1).sum()),
                )
            )
    csv(OUT / "calibration.csv", calibration)
    return rows


def checkpair(job):
    # Independent quadrature and independent center code on the extremal pair.
    from evaluation import Spectrum, findroot

    q, e, B = model()
    i, a, s = job
    y = e + B @ np.array(a)
    z = findroot(Spectrum(q, y), 1 / 64, s / 1000, n=16)
    cv = thermal(q, y, n=18)
    return dict(
        index=i, sigma=s, root=z["root"], cv=cv[:, 0].tolist(), rho=cv[:, 1].tolist()
    )


def main():
    J = linear()
    q, e, B = model()
    csv(
        OUT / "singular.csv",
        [
            dict(operator=k, index=i + 1, value=v)
            for k, A in [
                ("Cv", J[:, 0]),
                ("rho", J[:, 1]),
                ("both", J.reshape(-1, B.shape[1])),
            ]
            for i, v in enumerate(np.linalg.svd(A, compute_uv=False))
        ],
    )
    grad = batch(
        onegradient, [(s, i) for s in sigmas for i in range(B.shape[1])], "grad"
    )
    csv(OUT / "gradient.csv", grad)
    G = np.array([r["gradient"] for r in grad]).reshape(len(sigmas), -1)
    jobs = [
        (s, float(eps), o, g.tolist(), J.tolist())
        for s, g in zip(sigmas, G)
        for eps in epsilons
        for o in "ABCDEF"
    ]
    fits = batch(design, jobs, "directions")
    coeff = {"base": np.zeros(len(G[0])).tolist()}
    seen = set()
    for i, f in enumerate(fits):
        a = np.array(f["coeff"])
        key = tuple(np.round(a, 9))
        if key in seen:
            continue
        seen.add(key)
        for sign in (-1, 1):
            coeff[str(i) + "_" + str(sign)] = (sign * a).tolist()
    for i, a in enumerate(np.eye(B.shape[1])):
        for sign in (-1, 1):
            coeff["axis" + str(i) + "_" + str(sign)] = (sign * a).tolist()
    dump(OUT / "directions.json", fits)
    vals = batch(measure, list(coeff.items()), "dictionary")
    dump(OUT / "dictionary.json", vals)
    rows = pairwise(vals)
    chk = sorted(set((j, r["sigma"]) for r in rows for j in (r["left"], r["right"])))
    checks = batch(
        checkpair, [(i, vals[i]["coeff"], s) for i, s in chk], "verify_extremes"
    )
    for a in checks:
        v = vals[a["index"]]
        a["error_mK"] = 1e3 * (a["root"] - v["t" + str(a["sigma"])])
        for k in ("cv", "rho"):
            a[k + "_check"] = max(abs(np.array(a.pop(k)) / v[k] - 1))
    csv(OUT / "independent_extremes.csv", checks)
    raw = measured()[0]
    info = []
    for i, v in enumerate(vals):
        y = e + B @ np.array(v["coeff"])
        ix, j = split(q, y)
        z = abs(np.interp(raw[1], q, y - e)) / raw[3]
        residual = abs(np.interp(raw[1], q, y) - raw[2]) / raw[3]
        r = abs(q - q[j]) <= 0.04
        info.append(
            dict(
                index=i,
                amp=max(abs(y - e)),
                gap=y[j],
                qr=q[j],
                mass_fit=np.polyfit(q[r] - q[j], y[r], 2)[0],
                sigma_shift=max(z),
                zmax=max(residual),
                fraction_within2=np.mean(residual <= 2),
            )
        )
    csv(OUT / "physical_screen.csv", info)


if __name__ == "__main__":
    main()
