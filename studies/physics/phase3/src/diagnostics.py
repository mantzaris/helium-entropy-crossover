"""Independent resolution checks, mechanism, nonlinear pairs and instrument requirements."""

from diameter import *
from reversal import build, run
from scipy.optimize import minimize_scalar
from evaluation import findroot, Spectrum
from scipy.signal import find_peaks


def audit(job):
    name, k, s = job
    group, kernel, e = build(name)
    z = run((name, k, s))
    out = []
    for side, (q, y, fn, c) in zip(["minus", "plus"], group):
        r = z[side + "_root"]
        w = k / 256
        sig = s / 1000
        if name == "native":
            check = findroot(Spectrum(q, y), w, sig, r, ref=2, n=24)["root"]
            how = "branch CDF + direct"
        else:
            check = crossing(q, y, w, sig, kernel, fn, n=18, ref=2)["root"]
            how = "refined"
        out.append(
            dict(
                case=name,
                k=k,
                sigma=s,
                side=side,
                primary=r,
                secondary=check,
                error_mK=1000 * (r - check),
                method=how,
            )
        )
    return out


def analyze_response(s):
    group, kernel, e = build("native")
    out = []
    if s == 0:
        cls = lambda q, y: Sharp(q, y, 1 / 64)
    else:
        cls = lambda q, y: Blur(q, y, 1 / 64, s * 0.001)
    args = [cls(q, y) for q, y, fn, c in group]
    x = [brentq(f.ratio, 0.35, 1.2) for f in args]
    mid = np.mean(x)
    delta = x[1] - x[0]
    R = [a.ratio(mid) for a in args]
    diff = R[0] - R[1]
    a1, b1 = args[0].peaks
    a2, b2 = args[1].peaks
    # Identical independent net window counts N, four terms in the log double ratio.
    for bg in [0, 1, 10]:
        N = (2 * 3 / max(1e-15, abs(diff))) ** 2 * (1 + 2 * bg)
        out.append(
            dict(
                sigma=s,
                T=mid,
                shift=delta * 1000,
                logcontrast=diff,
                low=np.log(a2[0] / a1[0]),
                high=np.log(b2[0] / b1[0]),
                background=bg,
                gain=N,
                loss=N * np.exp(8.60243 / mid),
                FWHM_u_eV=s * 2.35482 * KB / 1.602176634e-22,
                relative_budget=abs(diff) / 3,
            )
        )
    # Signed linear response map for interpretation at a regular shared reference center.
    return out


def adversary(job):
    # Constrained nonlinear two-direction search. Exact thermo constraints, no linearized score as result.
    sigma, eps = job
    q, e, B = model()
    data = json.loads((OUT / "directions.json").read_text())
    a = next(
        np.array(k["coeff"])
        for k in data
        if k["obs"] == "A" and k["sigma"] == sigma and k["tol"] == eps
    )
    axis = np.eye(len(a))[2]

    def norm(x):
        return max(abs(np.log(observation(x, n=8)[:, 0] / observation(-x, n=8)[:, 0])))

    def evaluate(t, save=False):
        b = (1 - abs(t)) * a + abs(t) * axis * np.sign(t)
        alpha = 1.0
        if norm(b) > np.log1p(eps) * (1 - 1e-6):
            alpha = brentq(
                lambda u: norm(b * u) - np.log1p(eps) * (1 - 1e-6), 0, 1, xtol=1e-10
            )
        b *= alpha
        vals = [crossing(q, e + s * B @ b, s=sigma * 0.001)["root"] for s in (1, -1)]
        width = 1000 * abs(vals[0] - vals[1])
        return (b, width, norm(b)) if save else -width

    base = -evaluate(0)
    f = minimize_scalar(
        evaluate, bounds=(-0.15, 0.15), method="bounded", options={"xatol": 0.00015}
    )
    t = f.x if -f.fun > base else 0.0
    b, w, n = evaluate(t, True)
    grid = np.linspace(0.35, 0.85, 501)
    cv = np.array([observation(s * b, n=12, T=grid)[:, 0] for s in (1, -1)])
    v = np.expm1(abs(np.log(cv[0] / cv[1])))
    widths = []
    for k in (2, 4, 16):
        widths.append(
            1000
            * abs(
                np.diff(
                    [
                        findroot(
                            Spectrum(q, e + s * B @ b), k / 256, sigma / 1000, n=18
                        )["root"]
                        for s in (1, -1)
                    ]
                )[0]
            )
        )
    return dict(
        sigma=sigma,
        tol=eps,
        initial=base,
        parameter=t,
        diameter=w,
        check=widths[1],
        fine=widths[0],
        coarse=widths[2],
        cv=np.expm1(n),
        fine_grid=max(v),
        coeff=list(b),
    )


def details():
    data = pd.read_csv(OUT / "reversal.csv")
    jobs = [("native", k, s) for k in [1, 2, 4, 8, 16] for s in (0, 5, 20, 50)]
    jobs += [
        (key, 4, s)
        for key in ["pchip", "smooth", "Laplace", "skew", "stride5"]
        for s in [0, 5, 20, 50]
    ]
    csv(
        OUT / "resolution_checks.csv",
        sum(batch(audit, jobs, "resolution_checks", 3), []),
    )
    csv(
        OUT / "instrument.csv",
        sum(
            batch(
                analyze_response,
                [0, 2, 5, 10, 15, 20, 25, 28, 30, 40, 50, 75, 100, 345, 591],
                "eventcounts",
                3,
            ),
            [],
        ),
    )
    z = batch(
        adversary, [(s, float(t)) for s in sigmas for t in [1e-4, 1e-6]], "adversary", 3
    )
    dump(OUT / "nonlinear_pairs.json", z)
    csv(
        OUT / "nonlinear.csv", [{k: v for k, v in r.items() if k != "coeff"} for r in z]
    )
    # Thermal near-null and resolution profiles at common T, plus an amplitude derivative.
    rec = []
    shape = []
    pairs, _, e = build("native")
    for s in [0, 5, 20, 28.166, 50, 100]:
        q, y, fn, c = pairs[0]
        z = crossing(q, e, s=s / 1000)
        t = z["root"]
        a = Sharp(q, e, 1 / 64) if s == 0 else Blur(q, e, 1 / 64, s / 1000)
        a.ratio(t)
        center = a.peaks[1][1]
        for g in [-0.65, -0.01, 0.01, 0.65]:
            y, _ = compensated(q, e, g)
            b = Sharp(q, y, 1 / 64) if s == 0 else Blur(q, y, 1 / 64, s / 1000)
            R = b.ratio(t)
            hh = b.peaks[1][1]
            rec.append(
                dict(
                    sigma=s,
                    gamma=g,
                    T=t,
                    rate=z["rate"],
                    R=R,
                    response=-1000 * R / z["rate"],
                    offset=1000 * (hh - center),
                )
            )
        if s:
            for x in np.linspace(-0.01, 0.15, 201):
                u = x + min(e[split(q, e)[0] :])
                h = (
                    response(center - u - 0.000001, 1 / 64, s / 1e3, "Gaussian")
                    - response(center - u + 0.000001, 1 / 64, s / 1e3, "Gaussian")
                ) / 0.000002
                K = response(center - u, 1 / 64, s / 1e3, "Gaussian")
                f = 1 / np.expm1(u / t)
                shape.append(
                    dict(
                        sigma=s,
                        E=x * 1000,
                        K=K,
                        derivative=(h - K * (1 + f) / t) * f / a.peaks[1][0],
                    )
                )
    csv(OUT / "mechanism.csv", rec)
    csv(OUT / "kernel.csv", shape)


if __name__ == "__main__":
    details()
