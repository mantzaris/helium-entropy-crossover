"""Mask before reconstruction. Only summaries and mask indices leave the local cache."""

from evaluation import *
from helium_entropy.sources import PUBLIC
from scipy.interpolate import CubicSpline
from scipy.signal import savgol_filter
from scipy.optimize import isotonic_regression
from calorimetry import cv, volume


def measured():
    file = PUBLIC / "anc/DispersionAllPressures.txt"
    rows = pd.read_csv(
        file,
        encoding="utf-16",
        sep="\t",
        skiprows=3,
        header=None,
        na_values=["--", "NAN"],
    )
    base = read("external_inventory")
    out = []
    for i, p in enumerate(base.bar):
        q = rows[1].values
        E = rows[2 + 2 * i].values
        err = rows[3 + 2 * i].values
        mask = np.isfinite(E)
        assert (
            np.array_equal(mask, np.isfinite(err))
            and (~mask).sum() == base.missing.iloc[i]
        )
        out.append(
            (
                p,
                q[mask],
                E[mask] * 1.602176634e-22 / KB,
                err[mask] * 1.602176634e-22 / KB,
                mask,
            )
        )
    return out


def complete(q, e, b, method):
    # Only values passed explicitly to this function are available for completion.
    assert q[0] >= 0.149 and np.min(e) > 0
    xx = np.arange(0, q[-1] + 0.0001, 0.002)
    slope = np.polyfit(q[:16] - q[0], e[:16], 1)[0]
    slope = np.clip(slope, b * 0.75, b * 1.25)
    low = xx < q[0]
    if method == "Hermite":
        y = CubicHermiteSpline([0, q[0]], [0, e[0]], [b, slope])(xx[low])
        high = PchipInterpolator(q, e, extrapolate=True)(xx[~low])
    else:
        # Acoustic segment, then C1 cubic from a prescribed positive slope.
        acoustic = 0.06
        y = np.where(
            xx[low] <= acoustic,
            xx[low] * b,
            CubicHermiteSpline([acoustic, q[0]], [b * acoustic, e[0]], [b, slope])(
                xx[low]
            ),
        )
        spline = CubicSpline(q, e, bc_type=((1, slope), "natural"))
        high = spline(xx[~low])
        # use shape-preserving interpolation across unsupported gaps
        for left, right in zip(q[:-1][np.diff(q) > 0.003], q[1:][np.diff(q) > 0.003]):
            side = (xx[~low] > left) & (xx[~low] < right)
            high[side] = np.interp(
                xx[~low][side], [left, right], e[(q == left) | (q == right)]
            )
    z = np.r_[y, high]
    assert z[0] == 0 and min(np.diff(z[low])) > 0 and min(z[1:]) > 0
    return xx, z


def maskjob(j):
    name, p, method, scale, x, y = j
    a = Spectrum(x, y)
    i, l = split(x, y)
    g = fit(x, y)
    v = thermo(*nodes(x, y, 16), 0.70, x[i])
    rows = []
    for k in [2, 4, 16]:
        w = k / 256
        r = findroot(a, w, 0, 0.70 if name != "measured" else None, n=12)
        R, L, H = peaks(a, 0.70, w, n=12)
        rows.append(
            dict(
                case=name,
                bar=p,
                method=method,
                slope_scale=scale,
                k=k,
                root=r["root"],
                Al70=L[0] * C,
                Ah70=H[0] * C,
                N=v["N"],
                Cv=v["Cv"],
                rho=v["rho"],
                b=g["b"],
                qr=g["qr"],
                gap=g["gap"],
                a=g["a"],
                support_end=x[-1],
            )
        )
    return rows


def filtered(q, e, err):
    # Separate stress model for the noisy columns. Smooth across nodes only inside measured spans.
    z = savgol_filter(e, 35, 3)
    i, j = split(q, z)
    for l, r, inc in [(0, i + 1, True), (i, j + 1, False), (j, len(e), True)]:
        z[l:r] = isotonic_regression(
            z[l:r], weights=1 / np.maximum(err[l:r], 1e-9) ** 2, increasing=inc
        ).x
    return z


def masks(out):
    q, e = svp()
    assert len(q) == 1727 and q[0] == 0 and q[-1] == 3.6
    sound = read("sound")
    acoustic = (sound.estimated - sound.vs_ultrasound) * HB * 1e10 / KB
    raw = measured()
    tasks = []
    led = []
    holes = []
    for i, (p, x, y, err, mask) in enumerate(raw):
        holes.extend(dict(bar=p, position=k, present=ok) for k, ok in enumerate(mask))
        for cut in ["primary", "acoustic_hole", "edge_hole"] if i == 0 else ["primary"]:
            ix = np.ones(len(x), bool)
            if cut == "acoustic_hole":
                ix &= (x < 0.15) | (x > 0.30)
            if cut == "edge_hole":
                ix &= abs(x - 1.92) > 0.07
            subset = x[ix]
            known = np.interp(subset, q, e)
            for method in ("Hermite", "clamped"):
                for s in [1.0, 0.98, 1.02] if method == "Hermite" else [1.0]:
                    Q, E = complete(subset, known, acoustic.iloc[0] * s, method)
                    tasks.append((cut, p, method, s, Q, E))
                    led.append(
                        dict(
                            case=cut,
                            bar=p,
                            method=method,
                            scale=s,
                            n=len(subset),
                            grid=len(Q),
                            reconstruction=hashlib.sha256(
                                np.c_[Q, E].tobytes()
                            ).hexdigest(),
                        )
                    )
    csv(out / "masks.csv", holes)
    csv(out / "completion_receipt.csv", led)
    # Save the actual reconstructions privately before computing any recovery scores.
    local = ROOT / "runs/plan2/physics" / digest(out / "completion_receipt.csv")[:16]
    local.mkdir(exist_ok=True, parents=True)
    for j, task in enumerate(tasks):
        b = io.BytesIO()
        np.save(b, np.array(task[-2:]))
        put(local / f"{j}.npy", b.getvalue())
    with Pool(4) as pool:
        res = list(pool.imap(maskjob, tasks))
    mask = pd.DataFrame(list(chain.from_iterable(res)))
    truth = pd.DataFrame(maskjob(("complete", 0, "all", 1.0, q, e)))
    mask = mask.merge(
        truth[["k", "root", "Cv", "Al70", "Ah70", "rho", "b", "a", "gap", "N"]],
        on="k",
        suffixes=("", "_ref"),
    )
    mask["error"] = mask.root - mask.root_ref
    csv(out / "mask_recovery.csv", mask)
    print(
        "Recovery sealed",
        mask.groupby(["case", "method"]).error.agg(lambda x: x.abs().max()),
        flush=True,
    )
    # Transfer only to a model ensemble. No SVP measurement is substituted for a pressure coordinate.
    jobs = []
    roton = []
    for i, (p, x, y, err, mask) in enumerate(raw):
        smooth = filtered(x, y, err)
        j = np.argmin(np.where(x > 1.6, smooth, np.inf))
        take = abs(x - x[j]) <= 0.07601
        coef, cov = np.polyfit(
            x[take] - x[j], y[take], 2, w=1 / err[take], cov="unscaled"
        )
        a, b, c = coef
        grad = np.array([(b / (2 * a)) ** 2, -b / (2 * a), 1.0])
        roton.append(
            dict(
                bar=p,
                atm=p / 1.01325,
                n=len(x),
                missing=(~mask).sum(),
                nfit=take.sum(),
                gap=c - b * b / (4 * a),
                qr=x[j] - b / (2 * a),
                a=a,
                sd_independent=np.sqrt(grad @ cov @ grad),
                common=np.median(err[take]),
                smoothed_rms=np.mean((smooth - y) ** 2) ** 0.5,
            )
        )
        for method, s in [
            ("Hermite", 1.0),
            ("clamped", 1.0),
            ("Hermite", 0.98),
            ("Hermite", 1.02),
        ]:
            Q, E = complete(x, smooth, acoustic.iloc[i] * s, method)
            jobs.append(("measured", p, method, s, Q, E))
    with Pool(4) as pool:
        transfer = list(pool.imap(maskjob, jobs))
    csv(out / "roton_fits.csv", roton)
    csv(out / "pressure_scenarios.csv", list(chain.from_iterable(transfer)))
    return [
        "masks.csv",
        "completion_receipt.csv",
        "mask_recovery.csv",
        "pressure_scenarios.csv",
        "roton_fits.csv",
    ]


def bulk(out):
    rows = []
    for P in (0, *DEV):
        q, E = grid(P)
        nodes0 = nodes(q, E, 32)
        vol = volume(P / 100 * 1.01325)
        for t in range(35, 86):
            Cvv = thermo(*nodes0, t / 100, 1.1)["Cv"] * vol * 1e-6
            target = cv(vol, t / 100)
            rows.append(
                dict(
                    P=P,
                    t=t,
                    V=vol,
                    integral=Cvv,
                    fit=target,
                    residual=Cvv / target - 1,
                    minus=Cvv / cv(vol, t / 100 - 0.003) - 1,
                    plus=Cvv / cv(vol, t / 100 + 0.003) - 1,
                )
            )
    d = pd.DataFrame(rows)
    base = read("calorimetry")
    assert abs(d.residual - base.relative).max() < 1e-10
    csv(out / "bulk.csv", d)
    # Match a scalar heat capacity by compensating a localized curvature change with acoustic slope.
    q, e = grid(250)
    g = fit(q, e)
    r = g["qr"]

    def bump(y, l, h):
        x = np.clip((abs(y) - l) / (h - l), 0, 1)
        return (1 - x) ** 3 * (1 + 3 * x + 6 * x * x)

    cv0 = thermo(*nodes(q, e), 0.70, 1.1)["Cv"]
    vv = []
    for size in [-0.25, -0.10, 0, 0.10, 0.25]:

        def model(z):
            return (
                e
                + size * g["a"] * (q - r) ** 2 * bump(q - r, 0.06, 0.27)
                + z * g["b"] * q * bump(q, 0.16, 0.5)
            )

        def f(z):
            return thermo(*nodes(q, model(z)), 0.7, 1.1)["Cv"] / cv0 - 1

        z = brentq(f, -0.15, 0.15)
        E = model(z)
        sp = Spectrum(q, E)
        assert np.all(np.sign(np.diff(E)) == np.sign(np.diff(e)))
        tstar = findroot(sp, 4 / 256, 0)["root"]
        for t in [0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9]:
            ratio = (
                thermo(*nodes(q, E), t, 1.1)["Cv"] / thermo(*nodes(q, e), t, 1.1)["Cv"]
            )
            vv.append(
                dict(curvature=size, acoustic=z, T=t, relative=ratio - 1, root=tstar)
            )
    csv(out / "matched.csv", vv)
    return ["bulk.csv", "matched.csv"]
