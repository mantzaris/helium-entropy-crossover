"""Noise, pressure summaries, and failures of enlarged theorem statements."""

from comparison2 import *
from stress import fixed


def noise(out):
    seed = 271223
    rng = np.random.default_rng(seed)
    a = Spectrum(*grid(250))
    # Integer channel grid, common events for every translated box, no independent draws by center.
    rows = []
    perf = []
    for sig in (0, 0.02):
        scale = 512
        delta = 1 / scale
        w = 4 / 256
        J = 8
        truth = findroot(a, w, sig)["root"]
        temps = np.arange(-5, 6) * 0.01 + truth
        design = []
        for t in temps:
            a.prepare(t)
            h = np.diff(a.cdf(np.arange(0, 13 * scale + 1) / scale))
            if sig:
                x = np.arange(-120, 121) * delta
                g = np.exp(-x * x / (2 * sig * sig))
                h = fftconvolve(h, g / g.sum(), mode="same")
            h = np.maximum(h, 0) / a.F[-1]
            # All eligible centers in each band, same Poisson realization for overlapping windows.
            design.append((h[: 5 * scale], h[7 * scale : 10 * scale]))
        for N in [10000, 1000000]:
            Z = []
            bias = []
            for lo, hi in design:
                best = []
                for p in (lo, hi):
                    expected = np.convolve(p, np.ones(J), mode="valid")
                    fixed = expected.argmax()
                    # Sparse categorical counts in disjoint recorded cells
                    samples = rng.poisson(p * N, size=(1000, len(p))).astype(np.int32)
                    c = np.pad(
                        np.cumsum(samples, axis=1, dtype=np.int32), ((0, 0), (1, 0))
                    )
                    v = c[:, J:] - c[:, :-J]
                    best.append(v.max(1))
                    bias.append((v.max(1) - v[:, fixed]) / N)
                Z.append(np.log((best[1] + 0.5) / (best[0] + 0.5)))
            Z = np.array(Z)
            bias = np.array(bias)
            for j in range(1000):
                idx = np.flatnonzero((Z[:-1, j] <= 0) & (Z[1:, j] > 0))
                root = np.nan
                if len(idx):
                    k = idx[0]
                    root = temps[k] - 0.01 * Z[k, j] / (Z[k + 1, j] - Z[k, j])
                rows.append(
                    dict(
                        sigma=sig,
                        N=N,
                        draw=j,
                        events=len(idx),
                        root=root,
                        truth=truth,
                        error=root - truth,
                        selection=bias[:, j].mean(),
                    )
                )
    csv(out / "counts.csv", rows)
    # Scenario propagation. Calibration scaling of a fixed dispersion is exact after changing both resolutions.
    for sig in [0, 0.02]:
        w = 4 / 256
        z0 = findroot(a, w, sig)["root"]
        xs = np.linspace(-0.01, 0.01, 41)
        roots = np.array(
            [(1 + x) * findroot(a, w / (1 + x), sig / (1 + x), z0)["root"] for x in xs]
        )
        if sig:
            kernel_grid = np.linspace(-0.2, 0.2, 25)
            kr = [findroot(a, w, sig * (1 + x), z0)["root"] for x in kernel_grid]
        for j in range(1000):
            cal, kw = rng.normal(0, 0.002), rng.normal(0, 0.05)
            good = abs(cal) <= 0.01 and (sig == 0 or abs(kw) <= 0.2)
            perf.append(
                dict(
                    sigma=sig,
                    draw=j,
                    accepted=good,
                    scale=cal,
                    blur_fraction=kw,
                    cal_shift=np.interp(cal, xs, roots) - z0 if good else np.nan,
                    kernel_shift=np.interp(kw, kernel_grid, kr) - z0
                    if good and sig
                    else 0,
                )
            )
    csv(out / "calibration.csv", perf)
    # Actual measured roton column errors: independent-channel and common-offset scenarios, no node bootstrap.
    vv = []
    for bar, x, y, err, mask in measured():
        ix = (x > 1.6) & (x < 2.2)
        q0 = x[ix][np.argmin(y[ix])]
        take = abs(x - q0) <= 0.07601
        X = np.vander(x[take] - q0, 3)
        M = np.linalg.pinv(X / err[take, None])
        for kind in ["independent", "common"]:
            noise = rng.normal(size=(1000, take.sum() if kind == "independent" else 1))
            coef = (y[take] / err[take] + noise) @ M.T
            for j, (h, b, c) in enumerate(coef):
                ok = h > 0 and abs(b / (2 * h)) < 0.076
                vv.append(
                    dict(
                        bar=bar,
                        mode=kind,
                        rep=j,
                        accepted=ok,
                        a=h,
                        gap=c - b * b / (4 * h) if ok else np.nan,
                        qr=q0 - b / (2 * h) if ok else np.nan,
                    )
                )
    csv(out / "measurement_scenarios.csv", vv)
    return ["counts.csv", "calibration.csv", "measurement_scenarios.csv"]


def compare(P):
    q, e = grid(P)
    z = []
    for model in ["linear", "pchip", "joined"]:
        a = Spectrum(q, e, model)
        for k, s in [(2, 0), (4, 0), (16, 0), (4, 0.05)] + (
            [(1, 0), (8, 0), (4, 0.005), (4, 0.02)] if P == 250 else []
        ):
            v = findroot(a, k / 256, s)
            z.append(dict(P=P, kind=model, k=k, sigma=s, **v))
    return z


def secondary(out):
    with Pool(4) as pool:
        rows = list(chain.from_iterable(pool.map(compare, (*DEV, *TEST))))
    csv(out / "interpolants.csv", rows)
    # All slices at the only anomalous scan, using one center algorithm consistently
    rows = []
    for t in range(35, 121):
        a = Spectrum(*grid(2000, t))
        r, l, h = peaks(a, t / 100, 1 / 256)
        rows.append(dict(t=t, R=r, xl=l[1], xh=h[1]))
    csv(out / "anomaly.csv", rows)
    truth = pd.read_csv(out / "roots.csv").query(
        "source=='frozen' and sigma==0 and k in [2,4,16] and P!=0"
    )
    rows = []
    for P, d in truth.groupby("P"):
        d = d.set_index("k")
        v = dict(
            P=P,
            atm=P / 100,
            native=d.root[4],
            fine=d.root[2],
            coarse=d.root[16],
            native_minus_fine=d.root[4] - d.root[2],
            shift=d.root[16] - d.root[2],
            pred_shift=d.pred[16] - d.pred[2],
            slope=d.slope[4],
            competitor=d.third.max(),
        )
        for key in ["pred", "dilute", "bose", "sampled", "background"]:
            v[key] = d[key + "_error"].abs().median()
        v["fixed"] = (d.root - 0.7).abs().median()
        v["shift_error"] = v["pred_shift"] - v["shift"]
        rows.append(v)
    csv(out / "pressure.csv", rows)
    # Pseudomask check with the smoothing operator needed on noisy pressure data.
    q, e = grid(0)
    b = (read("sound").estimated[0] - read("sound").vs_ultrasound[0]) * HB * 1e10 / KB
    jobs = []
    for p, x, y, error, mask in measured():
        z = filtered(x, np.interp(x, q, e), error)
        for m in ("Hermite", "clamped"):
            Q, E = complete(x, z, b, m)
            jobs.append(("smoothing", p, m, 1.0, Q, E))
    with Pool(4) as pool:
        d = pd.DataFrame(list(chain.from_iterable(pool.map(maskjob, jobs))))
    refs = (
        pd.read_csv(out / "roots.csv")
        .query("source=='frozen' and P==0 and sigma==0")
        .set_index("k")
    )
    d["error"] = d.root - d.k.map(refs.root)
    csv(out / "mask_filter.csv", d)
    return ["interpolants.csv", "anomaly.csv", "pressure.csv", "mask_filter.csv"]


def counter(out):
    rows = []
    # Two separated detector lobes transfer a higher true energy to the lower recorded center.
    E = np.array([1.0, 8.0])
    for t in [0.35, 0.5, 0.7, 0.85, 1.0, 1.2]:
        occ = np.array([1.0, 10000.0]) / np.expm1(E / t)
        # centers 1 and 8. Detector offsets ±7 exchange the two lines.
        for name, W in [
            ("ordinary", np.eye(2)),
            ("double", np.array([[0.0, 0.5], [0.5, 0.0]])),
            ("background", np.eye(2)),
        ]:
            v = W @ occ
            if name == "background":
                v[1] += 200.0
            rows.append(dict(T=t, model=name, R=np.log(v[1] / v[0])))
    csv(out / "counter.csv", rows)
    # Closed form two-point fixtures with a known crossing and explicit center jump.
    rows = []
    for name, t0 in [
        ("absent", 1.4),
        ("endpoint", 0.35),
        ("third", 0.70),
        ("ordinary", 0.70),
    ]:
        weight = np.expm1(8 / t0) / np.expm1(1 / t0)
        for t in np.linspace(0.35, 1.20, 86):
            L = 1 / np.expm1(1 / t)
            H = weight / np.expm1(8 / t)
            B = 1e9 / np.expm1(12 / t) if name == "third" else 0.0
            shift = np.expm1(2 / 0.7) / np.expm1(1 / 0.7) / np.expm1(2 / t)
            rows.append(
                dict(
                    case=name,
                    T=t,
                    low=L,
                    high=H,
                    other=B,
                    ratio=np.log(H / L),
                    center=1 if L >= shift else 2,
                )
            )
    csv(out / "atoms.csv", rows)
    # Model versus fit sensitivities. No new temperature appears in the geometry calibration.
    rows = []
    for P, g in pd.read_csv(C0 / "geometry.csv").groupby("P"):
        for row in g.to_dict("records"):
            for k in [2, 4, 16]:
                rows.append({**row, "k": k, **predict(row, k / 256, 0.0)})
    csv(out / "fit_spread.csv", rows)
    # strength of an idealized high-q energy gain channel per million loss events
    q, e = grid(250)
    p = fit(q, e)
    v = []
    for t in np.arange(0.35, 1.201, 0.01):
        for E in [1.0, p["gap"]]:
            v.append(dict(T=t, E=E, gain_per_million=1e6 * np.exp(-E / t)))
    csv(out / "gain.csv", v)
    return ["counter.csv", "atoms.csv", "fit_spread.csv", "gain.csv"]
