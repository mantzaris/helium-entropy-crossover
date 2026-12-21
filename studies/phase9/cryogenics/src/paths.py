"""Thermal paths, calibration and operating conditions."""

from liquid import *
import pandas as pd
import sys
from scipy.integrate import quad
from scipy.special import roots_legendre

V = 27.578e-6


def sat(t):
    return 0.1 * t**2.5 * np.exp(12.244 - 59.83 / (8.314510 * t))


def pv(t):
    return V * 1000 * sat(t) * (2.5 + 59.83 / (8.314510 * t)) / t


def fixed():
    # Direct quadrature of the Bose energy increment. No saturation-path derivative.
    path = Path(".external/public/anc/DispersionP0allRange.txt")
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "59ca6ea78dd08880b69bf32cb2906cdefc811d5e0423c6439b01263696baa645"
    )
    k, e = np.genfromtxt(
        path, encoding="latin1", skip_header=2, delimiter="\t", usecols=(0, 1)
    ).T
    j = np.isfinite(k)
    k = k[j]
    e = e[j] * 1.602176634e-22 / 1.380649e-23
    z, w = roots_legendre(8)
    h = np.diff(k) / 2
    q = (k[:-1, None] + h[:, None] * (1 + z)).ravel()
    E = np.interp(q, k, e)
    weight = (h[:, None] * w).ravel() * q * q * V * 1.380649e-23 * 1e33 / (2 * np.pi**2)

    def energy(t):
        return weight @ (E / np.expm1(E / t))

    def cap(t):
        y = E / t
        n = 1 / np.expm1(y)
        return weight @ (y * y * n * (1 + n))

    return energy, cap


def expansion():
    data = "\n".join(page("runs/phase5/sources/db", i) for i in range(7, 11)).split(
        "TABLE 1.2. Recommended"
    )[-1]
    z = {
        float(a[0]): float(a[5]) / 1000
        for a in map(str.split, data.splitlines())
        if len(a) >= 6
        and re.fullmatch(r"0\.[0-9]{2}", a[0])
        and a[1].startswith("1.057")
    }
    x = np.arange(7, 18) / 20
    y = np.array([z[t] for t in x])

    def delta(t):
        alpha = np.interp(t, x, y)
        return t * alpha * (pv(t) + 1e3 * V * 145.14 * 238.3**2 * alpha)

    return Curve(x, delta)


def calibrated(c, d=0, g=0, b=0, scale=0):
    # true T = .6 + d + (1+g) z + b z². Differential included.
    f = lambda t: t + d + g * (t - 0.6) + b * (t - 0.6) ** 2
    assert np.all(1 + g + 2 * b * (c.x - 0.6) > 0)

    def capacity(t):
        u = t - 0.6 - d
        z = 2 * u / (1 + g + np.sqrt((1 + g) ** 2 + 4 * b * u))
        return (1 + scale) * c(0.6 + z) / (1 + g + 2 * b * z)

    return Curve(f(c.x), capacity)


def run(out):
    data = tables()
    curves = {s: make(*v) for s, v in data.items()}
    rec = recommended()
    U, cv = fixed()
    delta = expansion()
    a0 = cfg["start_K"]
    Q = cfg["pulse_mJ_per_mol"]
    rows = []
    budget = []
    loads = []
    treat = []
    for a, b in cfg["windows"]:
        v = curves[sources[0]].heat(a, b)
        path = quad(pv, a, b)[0]
        assert abs(path - 1000 * V * (sat(b) - sat(a))) < 1e-12
        iso = U(b) - U(a)
        assert abs(iso - quad(cv, a, b)[0]) < 1e-10
        dc = delta.heat(a, b)
        loads.append(
            dict(
                a=a,
                b=b,
                grey_mJ=v,
                svp_work_mJ=path,
                V_constant_m3=V,
                DeltaU_frozen_mJ=iso,
                model_plus_path_mJ=iso + dc,
                local_Cs_minus_Cv_mJ=dc,
                DB_mJ=rec.heat(a, b),
                frozen_S=quad(lambda t: cv(t) / t, a, b)[0],
            )
        )
        for s, (x, y) in data.items():
            for m in methods + ["thin0", "thin1", "grid", "common50"]:
                if m in methods:
                    c = make(x, y, m)
                elif m.startswith("thin"):
                    idx = np.unique(
                        np.r_[0, np.arange(int(m[-1]), len(x), 2), len(x) - 1]
                    )
                    c = make(x[idx], y[idx])
                else:
                    t = np.linspace(0.4, 0.8, 21 if m == "grid" else 9)
                    c = make(t, curves[s](t))
                h = c.heat(a, b)
                stop = (
                    c.final(a, v)
                    if c.heat(a, c.x[-1]) >= v - 1e-12 and m not in ("grid", "common50")
                    else None
                )
                rows.append(
                    dict(
                        a=a,
                        b=b,
                        source=s,
                        method=m,
                        Q=h,
                        S=c.heat(a, b, True),
                        H=h + path,
                        final_K=stop,
                        rel_G_pct=100 * (h / v - 1),
                    )
                )
    for s, c in list(curves.items()) + [("DB", rec)]:
        b = c.final(a0, Q)
        t1 = c(b)
        t0 = c(a0)
        # symmetric, sharp within the model, one perturbation at a time
        for l, r in [(a0, b)] + [tuple(t) for t in cfg["windows"]]:
            q = c.heat(l, r)
            equiv = min(c.heat(r, r + 0.001), c.heat(r - 0.001, r))
            factor = 1 - c(l) / c(r)

            # Search only inside shifted support. Verify actual inverse through the original primitive.
            def solve(sign):
                stop = r + sign * 0.001
                fun = lambda d: c.heat(l - d, stop - d) - q
                aa = max(stop - c.x[-1], -0.01)
                bb = min(l - c.x[0], 0.01)
                return brentq(fun, aa, bb) if fun(aa) * fun(bb) <= 0 else np.nan

            budget.append(
                dict(
                    case="primary" if r == b else "windows",
                    source=s,
                    a=l,
                    b=r,
                    Q=q,
                    C0=c(l),
                    Cf=c(r),
                    energy_uJ=1000 * equiv,
                    gain_pct=100 * equiv / q,
                    offset_factor=factor,
                    offset_local_mK=1 / factor,
                    negative_mK=1000 * solve(-1),
                    positive_mK=1000 * solve(1),
                    Q_sensitivity_mK_per_mJ=1000 / c(r),
                )
            )
    for s, (x, y) in data.items():
        c = curves[s]
        b = c.final(a0, Q)
        models = {"base": c}
        for sig in (-1, 1):
            for name, kwargs in [
                ("offset", dict(d=0.001)),
                ("gain", dict(g=0.001)),
                ("bow", dict(b=0.025)),
                ("scale", dict(scale=0.01 if s != "Wiebes" else 0.02)),
                ("linked", dict(d=0.001, g=0.001, b=-0.01)),
            ]:
                models[name + str(sig)] = calibrated(
                    c, **{k: v * sig for k, v in kwargs.items()}
                )
            models["refit" + str(sig)] = make(x, y, shift=sig * 0.001)
            models["axisGain" + str(sig)] = make(x + sig * 0.001 * (x - 0.6), y)
        for name, f in models.items():
            stop = f.final(a0, Q)
            treat.append(
                dict(
                    source=s,
                    scenario=name,
                    final_K=stop,
                    drift_mK=1000 * (stop - b),
                    heat=f.heat(0.4, 0.8),
                    heat_drift=f.heat(0.4, 0.8) - c.heat(0.4, 0.8),
                )
            )
    # Unit check against section 17 and all 66 previously used local fractions.
    q = np.arange(65, 86, 5) / 100
    tab = np.array([0.1101, 0.2923, 0.6893, 1.475, 2.914])
    si = np.log(
        (2 * np.pi * 6.646477e-27) ** 1.5 * 1.380649e-23**2.5 / (6.62607015e-34) ** 3
    )
    old = pd.read_csv("studies/physics/phase6/results/source_crosswalk.csv")
    corrected = np.array(
        sorted((t, v) for x, y in data.values() for t, v in zip(x, delta(x) / y))
    )
    np.testing.assert_allclose(old["T"], corrected[:, 0], atol=1e-13)
    label = old.h.to_numpy()
    metrics = [
        dict(
            log_SI=si,
            printed_SI=12.244 - np.log(10),
            rel_to_table_max=max(abs(sat(q) / tab - 1)),
            p80=sat(0.8),
            naive_p80=10 * sat(0.8),
            old_max_ppm=max(label) * 1e6,
            new_max_ppm=max(corrected[:, 1]) * 1e6,
            max_delta_ppm=max(abs(label - corrected[:, 1])) * 1e6,
        )
    ]
    print(metrics)
    for name, ar in [
        ("units", metrics),
        ("paths", loads),
        ("operating", rows),
        ("budget", budget),
        ("calibration", treat),
    ]:
        pd.DataFrame(ar).to_csv(out / (name + ".csv"), index=False)
    print(pd.DataFrame(loads).round(6).to_string(index=False))
    print(pd.DataFrame(budget).query("case=='primary'").round(6).to_string(index=False))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
