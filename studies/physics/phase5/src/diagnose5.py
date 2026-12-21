"""Signed evidence, coherent nuisance stresses, mask and representation diagnostics."""

from shell5 import *
from catalog5 import margin
from scipy.optimize import minimize_scalar
from scipy.interpolate import CubicHermiteSpline


def benchmarks():
    q, e, x, y, s = data()
    z = refit()
    pairs = {k: (p, m, "native") for k, (p, m, _) in ladder().items()}
    pars = json.loads((WORK / "benchmark_parameters.json").read_text())
    for k in ("D1", "D2", "D4", "original", "uniform"):
        if k == "uniform":
            d = basis(q, z) @ pars[k]["coeff"]
            p, m = z + d, z - d
        else:
            p, m = [compensated(q, z, sign * pars[k]["amp"])[0] for sign in (1, -1)]
        pairs["refit_" + k] = (p, m, "smooth")
    return pairs


def regions(q, e):
    _, _, x, y, s = data()
    t, u, w, g = adopted()
    r, c = residuals(q, e, 10)
    out = []
    masks = {
        "all": x > 0,
        "blended": x <= 0.30,
        "rise": (x > 0.30) & (x < 1.0),
        "maxon": (x >= 1) & (x < 1.25),
        "descending": (x >= 1.25) & (x < 1.75),
        "roton": (x >= 1.75) & (x < 2.10),
        "outer": x >= 2.10,
    }
    for lab, idx in masks.items():
        a = r[idx] / s[idx]
        i = np.argmax(abs(a))
        out.append(
            dict(
                kind="E",
                subset=lab,
                n=int(idx.sum()),
                scaled_mean=a.mean(),
                scaled_ss=a @ a,
                scaled_rms=np.mean(a * a) ** 0.5,
                scaled_worst=a[i],
                location=x[idx][i],
                raw_min=r[idx].min(),
                raw_max=r[idx].max(),
                raw_worst=r[idx][i],
                outside2=int((abs(a) > 2 + 1e-10).sum()),
                outside3=int((abs(a) > 3 + 1e-10).sum()),
            )
        )
    for key in (0, 2, 3, 4):
        idx = (g == key) if key else g > 0
        a = c[idx] / w[idx]
        i = np.argmax(abs(a))
        out.append(
            dict(
                kind="C",
                subset=["all", "", "Greywall", "Wiebes", "Phillips"][key],
                n=int(idx.sum()),
                scaled_mean=a.mean(),
                scaled_ss=a @ a,
                scaled_rms=np.mean(a * a) ** 0.5,
                scaled_worst=a[i],
                location=t[idx][i],
                raw_min=c[idx].min(),
                raw_max=c[idx].max(),
                raw_worst=c[idx][i],
                outside2=int((abs(a) > 2 + 1e-10).sum()),
                outside3=int((abs(a) > 3 + 1e-10).sum()),
            )
        )
    return out


def ou(f, x, length):
    if not length:
        return f @ f
    b = np.exp(-np.diff(x) / length)
    return f[0] ** 2 + np.sum((f[1:] - b * f[:-1]) ** 2 / (1 - b * b))


def reference_table():
    q, e, x, y, s = data()
    z = refit()
    t, u, w, g = adopted()
    r, c = residuals(q, e, 12)
    a, b = residuals(q, z, 12)
    # Do not export raw spectra. Full residuals and grouped observed contrasts only.
    df = pd.DataFrame(dict(q=x, native=r / s, smooth=a / s))
    save("energy_residuals", df)
    out = []
    for _, idx in df.groupby(np.floor((x + 1e-9) / 0.010)):
        ii = idx.index.values
        out.append(
            dict(
                q=x[ii].mean(),
                n=len(ii),
                contrast_ueV=y[ii].mean() - 741.8,
                marginal_ueV=s[ii].mean(),
                native_ueV=(r[ii] + y[ii]).mean() - 741.8,
                smooth_ueV=(a[ii] + y[ii]).mean() - 741.8,
                native_z=(r[ii] / s[ii]).mean(),
                smooth_z=(a[ii] / s[ii]).mean(),
            )
        )
    save("energy_groups", out)
    calc = pd.read_csv(
        DATA / "Cv-and-Entropy.txt", sep="\t", skiprows=2, header=None, na_values=["--"]
    )
    table = calc.loc[calc[0].between(0.35, 0.85), 1].to_numpy()
    assert len(table) == 51
    vals = heat(q, e, TS)
    from calorimetry import cv, volume

    assert np.max(abs(cv(volume(0), TS) / grey(TS) - 1)) < 1e-12
    save(
        "thermal_reference",
        dict(
            T=TS,
            fit_pct=100 * (vals / grey(TS) - 1),
            shared_calc_pct=100 * (vals / table - 1),
            refit_fit_pct=100 * (heat(q, z) / grey(TS) - 1),
        ),
    )
    save(
        "thermal_observations",
        dict(
            T=t,
            key=g,
            printed_pct=100 * w,
            native_pct=100 * c,
            refit_pct=100 * b,
            path_ppm=1e6 * saturation(t) / u,
            ignoring_path_pct=100 * (c - saturation(t) / u),
            fit_residual_pct=100 * ((grey(t) + saturation(t)) / u - 1),
        ),
    )
    stats = []
    # Exact decimal rounding makes ties unambiguous on the reference.
    ticks = np.rint(np.interp(x, q, e) / MU * 10).astype(int) - np.rint(y * 10).astype(
        int
    )
    for k in (1, 2, 3):
        cut = k * np.rint(s * 10).astype(int)
        stats.append(
            dict(
                threshold=k,
                equal=int((abs(ticks) == cut).sum()),
                strict=int((abs(ticks) > cut).sum()),
                inclusive=int((abs(ticks) >= cut).sum()),
            )
        )
    save("decimal_counts", stats)
    result = []
    for model, spectrum in [("reference", e), ("refit", z)]:
        result.append(dict(model=model, **measure(x, np.interp(x, q, spectrum))))
    result.append(dict(model="adopted", **measure(x, y * MU)))
    save("mass_controls", result)
    # A shift of the observed momentum axis, independent of the offset scenario.
    # Include all observed rows, with no shift of the unknown true dispersion.
    for_plot = []
    for name, v in [("native", e), ("smooth", z)]:
        for h in [-1, -0.5, 0, 0.5, 1]:
            xx = x + h * 1e-4 * (7 + 7.2 * x)
            a = (np.interp(xx, q, v) / MU - y) / s
            for_plot.append(
                dict(
                    family=name,
                    shift=h,
                    E=max(abs(a)),
                    rms=np.mean(a * a) ** 0.5,
                    q=x[abs(a).argmax()],
                )
            )
    save("momentum_shift", for_plot)
    # Leave density/spectrum uncoupled here, so these are prefactor sensitivities.
    save(
        "volume",
        [
            dict(
                source=source,
                V=v,
                ppm=(v / 27.578 - 1) * 1e6,
                grey70_pct=100 * (vals[35] * v / 27.578 / grey(0.70, v) - 1),
            )
            for source, v in [
                ("fixed", 27.578),
                ("density_zero", 4.002602 / 0.1451397),
                ("density_085", 4.002602 / 0.1451257),
                ("neutron", 0.602214076 / 0.021836),
            ]
        ],
    )


def check_series(pairs, key="benchmark"):
    q, e, x, y, s = data()
    t, u, w, g = adopted()
    metrics_rows = []
    records = []
    systematics = []
    shapes = []
    thermal = []
    rms = []
    points = []
    for tag, (p, m, cls) in pairs.items():
        base = classes()[cls][0]
        dc = np.interp(x, q, p - m) / MU / s
        r, c = map(np.stack, zip(*(residuals(q, v, 10) for v in (p, m))))
        cp, cm = [heat(q, v, TS) for v in (p, m)]
        for T, v in zip(TS, cp / cm - 1):
            thermal.append(
                dict(
                    pair=tag,
                    T=T,
                    signed_ppm=v * 1e6,
                    symmetric_ppm=1e6 * np.expm1(abs(np.log1p(v))),
                )
            )
        for mode in ["fixed", "locked", "common", "separate", "scale"]:
            out = pair_loss(q, p, m, mode)
            metrics_rows.append(
                dict(
                    pair=tag,
                    model=mode,
                    D=np.linalg.norm(dc),
                    Dmax=max(abs(dc)),
                    maxdiff_ppm=max(abs(cp / cm - 1)) * 1e6,
                    symmetric_ppm=max(np.expm1(abs(np.log(cp / cm)))) * 1e6,
                    common_reference_E=metrics(*residuals(q, base))["E"],
                    common_reference_C=metrics(*residuals(q, base))["C"],
                    **out,
                )
            )
        for i, (v, side) in enumerate([(p, "plus"), (m, "minus")]):
            records.extend([dict(pair=tag, side=side, **row) for row in regions(q, v)])
            amp, slope = physical(q, base, v)
            u0, v0 = landmarks(q, v)
            shape = measure(x, np.interp(x, q, v))
            shapes.append(
                dict(
                    pair=tag,
                    side=side,
                    family=cls,
                    amplitude_mK=amp * 1000,
                    slope_change=slope,
                    discrete_curvature_ratio=curvature(q, v, base),
                    maxon=q[u0],
                    minimum=q[v0],
                    gap_ueV=v[v0] / MU,
                    acoustic_first=v[1] / q[1] * KB / HB * 1e-10,
                    mass_core_pass=abs(shape["mcore"] - 0.141) <= 0.002,
                    broad_pass=abs(shape["mbroad"] - 0.141) <= 0.002,
                    **shape,
                )
            )
            points.append(
                dict(
                    pair=tag,
                    side=side,
                    E_peak_signed=r[i, abs(r[i] / s).argmax()],
                    C_peak_signed=c[i, abs(c[i] / w).argmax()],
                    C_unequal_rms_pct=100 * np.mean(c[i] ** 2) ** 0.5,
                    C_2pct=max(abs(c[i])) / 0.02,
                    C_add_model=max(abs(c[i]) / (w + 0.01)),
                    E_converted=max(abs(r[i] / s)),
                    C_unadjusted=max(abs((c[i] - saturation(t) / u) / w)),
                )
            )
        for length in [0] + CFG["OU_Ainv"]:
            loss = [ou(a / s, x, length) for a in r]
            rms.append(
                dict(
                    pair=tag,
                    length=length,
                    rank=len(x),
                    loss_plus=loss[0],
                    loss_minus=loss[1],
                    distance=ou(dc, x, length) ** 0.5,
                    rms_pair=(max(loss) / len(x)) ** 0.5,
                )
            )
        for k in CFG["stress_T_mK"]:
            a = np.stack(
                [(heat(q, v, t + k / 1000, 6) + saturation(t)) / u - 1 for v in (p, m)]
            )
            item = dict(
                pair=tag,
                mK=k,
                all_max=np.max(abs(a) / w),
                raw_pct=100 * np.max(abs(a)),
                plus=max(abs(a[0] / w)),
                minus=max(abs(a[1] / w)),
            )
            for j in [2, 3, 4]:
                z = g == j
                item["key" + str(j)] = np.max(abs(a[:, z]) / w[z])
            systematics.append(item)
    for name, rows in [
        ("calibration", metrics_rows),
        ("regions", records),
        ("temperature", systematics),
        ("shape", shapes),
        ("thermal", thermal),
        ("covariance", rms),
        ("absolute", points),
    ]:
        save(key + "_" + name, rows)


def tail_low(q, z, kind):
    if kind.startswith("tail"):
        hi = float(kind[4:])
        mask = q <= hi + 1e-10
        return q[mask], z[mask]
    y = z.copy()
    if kind.startswith("sound"):
        v = float(kind[5:])
        a = mix(q, 0.08, 0.15)
        y = a * z + (1 - a) * acoustic(q, v)
    if kind == "hermite":
        j = np.searchsorted(q, 0.15)
        v = 238.3 * 1e10 * HB / KB
        b = np.polyfit(q[j : j + 12] - 0.15, z[j : j + 12], 1)[0]
        y[:j] = CubicHermiteSpline([0, 0.15], [0, z[j]], [v, b])(q[:j])
    return q, y


def reg_summary():
    q, e, x, y, s = data()
    t, u, w, g = adopted()
    rows = []
    alt = []
    for name, (v, B) in classes().items():
        if name == "shell":
            continue
        models = [("baseline", v)]
        for goal in ["E", "C", "both"]:
            a = json.loads((WORK / "fit_parameters.json").read_text())[
                name + "_common_" + goal
            ]
            models.append((goal, v + B @ a))
        for target, z in models:
            rows.extend([dict(family=name, target=target, **r) for r in regions(q, z)])
        for kind in [
            "intact",
            "sound238.2",
            "sound238.3",
            "sound238.4",
            "hermite",
            "tail2.206",
            "tail2.6",
            "tail3.0",
        ]:
            h, b = tail_low(q, v, kind)
            tc = heat(h, b, t)
            r = (tc + saturation(t)) / u - 1
            alt.append(
                dict(
                    family=name,
                    case=kind,
                    max_cv_delta_ppm=1e6 * max(abs(tc / heat(q, v, t) - 1)),
                    max_scaled=max(abs(r) / w),
                    fit70_pct=100 * (heat(h, b, [0.70])[0] / grey(0.70) - 1),
                )
            )
    save("baseline_regions", rows)
    save("completion_heat", alt)


if __name__ == "__main__":
    reference_table()
    reg_summary()
    check_series(benchmarks())
