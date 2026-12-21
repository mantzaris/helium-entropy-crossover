"""Continuous refinement under fixed spectral assumptions, blur and controls."""

from bins import *
from helium_entropy.sources import curve
from scipy.optimize import minimize_scalar
import pandas as pd
import sys


def refine(fun, t, a, y):
    loc = np.where((y >= np.r_[-np.inf, y[:-1]]) & (y >= np.r_[y[1:], -np.inf]))[0]
    cand = [(y[i], t[i]) for i in [0, len(t) - 1]]
    for j in loc:
        l, r = t[max(0, j - 1)], t[min(len(t) - 1, j + 1)]
        sol = minimize_scalar(
            lambda T: -score(fun(T), a),
            bounds=(l, r),
            method="bounded",
            options={"xatol": 1e-12},
        )
        cand.extend([(-sol.fun, sol.x), (y[j], t[j])])
    v, b = max(cand)
    return dict(
        peak=b,
        grid=t[y.argmax()],
        value=v,
        grid_gain=v - y.max(),
        maxima=len(loc),
        endpoint=int(b == t[0] or b == t[-1]),
    )


def local(fun, b, a):
    # Central T differences of log p and of entropy, then independent alpha perturbation.
    h = 1e-5
    eps = 2e-4
    p = fun(b)
    mask = p > 1e-110
    lp = np.log(p[mask])
    d = (np.log(fun(b + h)[mask]) - np.log(fun(b - h)[mask])) / (2 * h)
    curvature = (score(fun(b + h), a) - 2 * score(p, a) + score(fun(b - h), a)) / h**2
    w = norm(np.exp(a * (lp - lp.max())))
    cov = (w * (lp - w @ lp) * d).sum()
    mixed = -0.5 * (w * (lp - w @ lp) ** 2 * d).sum() if a == 1 else a * cov / (1 - a)

    def optimum(r):
        return minimize_scalar(
            lambda t: -score(fun(t), r),
            bounds=(b - 0.002, b + 0.002),
            method="bounded",
            options={"xatol": 1e-12},
        ).x

    return dict(
        cov=cov,
        curvature=curvature,
        Hta=mixed,
        pred_slope=-mixed / curvature,
        fd_slope=(optimum(a + eps) - optimum(a - eps)) / (2 * eps),
    )


def frozen(out):
    q, e = curve(250, 35)
    rows = []
    check = []
    for kind in ["linear", "pchip", "quad"]:
        for w in (1, 2, 4, 8, 16):
            geom = radial(q, e, kind, w / 1024)
            bank = [counts(geom, t) for t in temp]
            for ph in range(4):
                prob = lambda T: norm(group(counts(geom, T), 4, ph))
                mass = np.stack([norm(group(b, 4, ph)) for b in bank])
                for a in seven:
                    row = dict(
                        kind=kind,
                        width=w / 256,
                        phase=ph,
                        order=a,
                        **refine(prob, temp, a, score(mass, a)),
                    )
                    rows.append(row)
                    if w == 4 and ph == 0 and np.isfinite(a):
                        check.append(dict(**row, **local(prob, row["peak"], a)))
        print("done", kind, flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out / "frozen.csv", index=False)
    print(
        "increases",
        (np.diff(d.peak.to_numpy().reshape(-1, 7), axis=1) > 1e-6).sum(),
        "largest grid error",
        max(abs(d.grid - d.peak)),
    )
    pd.DataFrame(check).to_csv(out / "slope.csv", index=False)


def blur(out):
    rows = []
    for n in (1024, 2048):
        h = 1 / n
        G = None
        for case in ["frozen", "moving"]:
            bank = {}
            for t in range(35, 121):
                if G is None or case == "moving":
                    G = radial(*curve(250, t), "linear", h, 4)
                b = counts(G, t / 100)
                for s in cfg["sigma_K"]:
                    for w in (1, 4, 16):
                        for ph in (0, 2):
                            p = norm(blurry(b, h, s, n * w // 256, ph))
                            bank.setdefault((s, w, ph), []).append(
                                [score(p, a) for a in seven]
                            )
            for (s, w, ph), ys in bank.items():
                for a, y in zip(seven, np.array(ys).T):
                    rows.append(
                        dict(
                            n=n,
                            case=case,
                            sigma=s,
                            width=w / 256,
                            phase=ph,
                            order=a,
                            **peakinfo(temp, y),
                        )
                    )
    df = pd.DataFrame(rows)
    df.to_csv(out / "blur.csv", index=False)
    print(
        "blur",
        np.max(abs(np.diff(df.peak.to_numpy().reshape(2, -1), axis=0))),
        (np.diff(df.peak.to_numpy().reshape(-1, 7), axis=1) > 0).sum(),
        flush=True,
    )


def controls(out):
    rows = []
    for w in (1 / 256, 1 / 64, 1 / 16):
        for phase in (0, 0.5):
            edges = np.r_[0, np.arange((1 - phase) * w, 31, w)]

            def calc(mode, t, fun):
                ps = np.stack([fun(T) for T in t])
                for a in seven:
                    rows.append(
                        dict(
                            model=mode,
                            width=w,
                            phase=phase,
                            order=a,
                            **refine(fun, t, a, score(ps, a)),
                        )
                    )

            u, g = rule(12)

            def parts(k, E, d):
                h = np.diff(k) / 2
                x = k[:-1, None] + h[:, None] * (u + 1)
                energy = E(x)
                mass = x**d * h[:, None] * g
                bins = np.searchsorted(edges, E((k[1:] + k[:-1]) / 2)) - 1
                return lambda T: np.bincount(
                    bins, (mass / np.expm1(energy / T)).sum(1), minlength=len(edges)
                )

            acoustic = parts(edges / 19, lambda k: 19 * k, 2)
            calc("acoustic", temp, lambda T: norm(acoustic(T)))
            a = edges[(edges > 0.6) & (edges < np.hypot(0.6, 4))]
            q = np.r_[0, 2 * np.arcsin(np.sqrt(a * a - 0.36) / 4), np.pi]
            chain = parts(q, lambda k: np.hypot(0.6, 4 * np.sin(k / 2)), 0)
            calc("chain", np.linspace(0.1, 6, 151), lambda T: norm(chain(T)))
            z = np.sqrt((edges[edges > 8.6] - 8.6) / 37)
            shell = parts(
                1.92 + np.r_[-z[::-1], 0, z], lambda k: 8.6 + 37 * (k - 1.92) ** 2, 2
            )
            calc("shell+sound", temp, lambda T: norm(acoustic(T) + shell(T)))
    d = pd.DataFrame(rows)
    d.to_csv(out / "controls.csv", index=False)
    print(d.groupby("model").endpoint.sum())
    # Alternative exact benchmark: two disjoint single levels with degeneracies 1 and 3.
    # Test a predictable increasing band fraction with overlapping and moving shapes.
    tests = []
    for varying, overlap, noise in [
        (False, 0, 0),
        (True, 0, 0),
        (False, 0.25, 0),
        (False, 0, 0.1),
        (True, 0.25, 0.1),
    ]:

        def make(t, varying=varying, overlap=overlap, noise=noise):
            x = 1 / (1 + np.exp(-6 * (t - 1)))
            d = (t - 1) * 0.25 * varying
            u = np.r_[np.full(4, 0.25), 0, 0]
            v = np.r_[
                overlap, 0, 0, 0, (1 - overlap) * (0.7 + d), (1 - overlap) * (0.3 - d)
            ]
            return (1 - noise) * ((1 - x) * u + x * v) + noise * np.array(
                [0, 1, 0, 0, 0, 0]
            )

        t = np.linspace(0.3, 1.7, 701)
        for a in seven:
            obj = lambda f: np.array([score(f(v), a) for v in t])
            y = obj(make)
            if not (varying or overlap or noise):
                if a == 1:
                    base = {}
                base[a] = y
            ref = base[a]
            err = max(abs(y - ref))
            j = y.argmax()
            pred = 1 + (score(np.array([0.7, 0.3]), a) - np.log(4)) / 6
            assert max(ref) - ref[j] <= 2 * err + 1e-12
            tests.append(
                dict(
                    varying=varying,
                    overlap=overlap,
                    noise=noise,
                    order=a,
                    peak=t[j],
                    fixed=pred,
                    epsilon=err,
                    regret=ref.max() - ref[j],
                )
            )
    pd.DataFrame(tests).to_csv(out / "perturb.csv", index=False)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    frozen(out)
    blur(out)
    controls(out)
