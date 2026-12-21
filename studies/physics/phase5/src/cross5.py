"""Independent thermal checks, ambiguity of calibration and estimator comparisons."""

from robust5 import *
from itertools import product
import spectral


def cross(arg):
    name, p, m = arg
    q = data()[0]
    t = np.linspace(0.35, 0.85, 501)
    primary = np.stack([heat(q, y, t, 10) for y in (p, m)])
    alt = np.stack([spectral.thermal(q, y, T=t, n=16)[:, 0] for y in (p, m)])
    a = primary[0] / primary[1]
    b = alt[0] / alt[1]
    # Independent signed identity and direct exchange control.
    h = abs(primary / alt - 1).max()
    return dict(
        pair=name,
        relative_kernel=h,
        ratio_ppm=max(abs(a - b)) * 1e6,
        signed_max_ppm=max(abs(b - 1)) * 1e6,
        symmetric_ppm=np.expm1(max(abs(np.log(b)))) * 1e6,
        reciprocal=max(abs((a - 1) / a + (1 / a - 1))),
    )


def calibration_grid():
    t, u, w, g = adopted()
    corr = saturation(t)
    # Series offsets are a stress. Each one is common across all events and both
    # spectra from the same source. No extra heat gain or covariance parameter.
    q, e, x, y, s = data()
    models = [
        ("reference", e, e),
        ("original", *examples()["original"][:2]),
        ("refit", refit(), refit()),
        ("robust", *blend()),
    ]
    offsets = np.arange(-6, 7) / 2
    fit = {}
    # Max over a series can be evaluated before forming the Cartesian product.
    for name, p, m in models:
        for delta in offsets:
            a = np.stack(
                [(heat(q, z, t + delta * 0.001, 6) + corr) / u - 1 for z in (p, m)]
            )
            fit[name, delta] = [
                np.max(abs(a[:, g == k]) / w[g == k]) for k in [2, 3, 4]
            ]

    # Test log-convex inequalities efficiently via the lower convex hull of
    # upper bounds. Linear interpolation on the hull is the greatest convex
    # minorant, so checking lower bounds is equivalent to testing all triples.
    def check(T):
        b = 1 / T
        order = np.argsort(b)
        X = b[order]
        H = np.log(((1 + w) * u - corr) / b**2)[order]
        L = np.log(((1 - w) * u - corr) / b**2)[order]
        hull = []
        for j in range(len(X)):
            while len(hull) >= 2:
                l, i = hull[-2:]
                if (H[j] - H[i]) * (X[i] - X[l]) > (H[i] - H[l]) * (X[j] - X[i]):
                    break
                hull.pop()
            hull.append(j)
        return np.max(L - np.interp(X, X[hull], H[hull]))

    rows = []
    for d in product(offsets, repeat=3):
        T = t + 0.001 * np.array(d)[g - 2]
        loss = check(T)
        row = dict(
            Greywall=d[0],
            Wiebes=d[1],
            Phillips=d[2],
            radius=max(map(abs, d)),
            log_defect=loss,
            necessary_pass=loss <= 0,
        )
        for name, p, m in models:
            row[name] = max(fit[name, v][j] for j, v in enumerate(d))
        rows.append(row)
    f = save("series_offsets", rows)
    print(
        f.groupby("radius")[
            ["log_defect", "reference", "original", "refit", "robust"]
        ].min()
    )
    print("passing necessary test", len(f[f.necessary_pass]))


def diagnostics():
    q, e, x, y, s = data()
    t, u, w, g = adopted()
    f = examples()
    f["robust"] = (*blend(), "shell")
    rows = []
    rights = []
    for tag, (p, m, cl) in f.items():
        r, c = map(np.stack, zip(*(residuals(q, z, 12) for z in (p, m))))
        fit = metrics(r, c, 0, 1)
        for j, v in enumerate([p, m]):
            se = metrics(r[j], c[j])
            best = pd.read_csv(
                WORK / ("root_free_fit.csv" if cl != "shell" else "shell_fit.csv")
            )
            if cl != "shell":
                best = best[best.family == cl]
            f0 = best[(best["mode"] == "common") & (best.objective == "both")].iloc[0]
            rec = dict(pair=tag, side=["plus", "minus"][j], family=cl)
            for k, U, S, VV in [("E", r[j], s - 0.5, x), ("C", c[j], w - 0.0025, t)]:
                a = (U - fit["shift_" + k]) / S
                b = abs(a).argmax()
                rec.update(
                    {
                        k + "_location": VV[b],
                        k + "_signed": a[b],
                        k + "_rms": np.mean(a * a) ** 0.5,
                        k + "_increment_to_joint": abs(a[b]) - f0[k],
                        k + "_separate_shift": se["shift_" + k],
                        k + "_common_shift": fit["shift_" + k],
                        k + "_separate_loss": se[k],
                    }
                )
            rows.append(rec)
        rights.append(
            dict(
                pair=tag,
                common_E=fit["E"],
                common_C=fit["C"],
                fixed_E=max(abs(r / s).ravel()),
                fixed_C=max(abs(c / w).ravel()),
                max_delta_ueV=max(abs(r[0] - r[1])),
                change_anchor=1e6 * (heat(q, p, [0.85])[0] / heat(q, m, [0.85])[0] - 1),
            )
        )
    save("active", rows)
    save("required", rights)


def main():
    f = examples()
    f["robust"] = (*blend(), "shell")
    with Pool(int(os.getenv("P5_WORKERS", "3"))) as pool:
        rows = pool.map(cross, [(k, p, m) for k, (p, m, c) in f.items()])
    d = save("kernel_check", rows)
    print("kernel discrepancy", d.relative_kernel.max(), d.ratio_ppm.max(), flush=True)
    calibration_grid()
    diagnostics()


if __name__ == "__main__":
    main()
