"""Controlled asymptotic tests and summary diagnostics. No refitting of forecasts."""

from additional import *


def corrections(out):
    # Direct shell integral versus its first two nonzero powers.
    T, r, a, b, d = 0.7, 1.9, 37.0, 20.0, 8.5
    n = 1 / np.expm1(d / T)
    rows = []
    for c, h, bose, bg in [
        (0, 0, False, False),
        (0, 0, True, False),
        (40, 0, True, False),
        (0, 75, True, False),
        (40, 75, True, True),
    ]:
        A = -c / (2 * a)
        B = 5 * c * c / (8 * a * a) - h / (2 * a)
        K = ((1 + 6 * r * A + 3 * r * r * B) / (a * r * r) - bose * (1 + n) / T) / 3
        E = lambda x: a * x * x + c * x**3 + h * x**4
        for w in np.logspace(-5, -1.5, 15):
            l = brentq(lambda x: E(x) - w, -0.2, 0, xtol=2e-15)
            u = brentq(lambda x: E(x) - w, 0, 0.2, xtol=2e-15)
            val = quad(
                lambda x: (r + x) ** 2 * (1 / np.expm1((d + E(x)) / T) if bose else n),
                l,
                u,
                epsabs=1e-21,
                epsrel=1e-12,
            )[0]
            if bg:
                val += quad(
                    lambda x: x * x / b**3 / np.expm1(x / T), d, d + w, epsabs=1e-21
                )[0]
            L = 2 * r * r * n * np.sqrt(w / a)
            f = L * (1 + w * K) + bg * w * d * d / b**3 * n
            rows.append(
                dict(
                    branch="shell",
                    c=c,
                    h=h,
                    bose=bose,
                    background=bg,
                    w=w,
                    exact=val,
                    leading=L,
                    corrected=f,
                    err=L / val - 1,
                    res=f / val - 1,
                )
            )
    for cubic in [0.0, 20.0, -20.0]:
        E = lambda x: b * x + cubic * x**3
        for w in np.logspace(-4, -1, 13):

            def val(y):
                q1, q2 = [
                    brentq(lambda q: E(q) - s, 0, 0.4, xtol=2e-15)
                    for s in [y - w / 2, y + w / 2]
                ]
                return quad(lambda q: q * q / np.expm1(E(q) / T), q1, q2, epsabs=1e-20)[
                    0
                ]

            z = minimize_scalar(
                lambda y: -val(y),
                bounds=(0.5, 2),
                method="bounded",
                options={"xatol": 1e-9},
            )
            L = w * M * T * T / b**3
            # derivative at y=Y is zero, f''/f = -2/Y^2 + exp(Y)/expm1(Y)^2
            f = L * (
                1
                - 5 * cubic * (T * Y) ** 2 / b**3
                + w * w / (24 * T * T) * (-2 / Y**2 + np.exp(Y) / np.expm1(Y) ** 2)
            )
            rows.append(
                dict(
                    branch="sound",
                    c=cubic,
                    h=0,
                    bose=True,
                    background=False,
                    w=w,
                    exact=-z.fun,
                    leading=L,
                    corrected=f,
                    err=L / (-z.fun) - 1,
                    res=f / (-z.fun) - 1,
                )
            )
    csv(out / "corrections.csv", rows)
    return ["corrections.csv"]


def checks(out):
    D = lambda n: pd.read_csv(out / (n + ".csv"))
    a = D("roots").query("source=='frozen' and P>0")
    v = D("interpolants").merge(
        a[["P", "sigma", "k", "pred", "dilute"]], on=["P", "k", "sigma"]
    )
    rows = []
    for (kind, s), g in v.query("k in [2,4,16]").groupby(["kind", "sigma"]):
        d = (
            g.assign(err=abs(g.pred - g.root), base=abs(g.dilute - g.root))
            .groupby("P")[["err", "base"]]
            .median()
        )
        rows.append(
            dict(
                interpolant=kind,
                sigma=s,
                count=len(d),
                model=d.err.median(),
                dilute=d.base.median(),
                wins=sum(d.err < d.base),
                worst=d.err.max(),
            )
        )
    csv(out / "transfer.csv", rows)
    rows = []
    for (s, N), g in D("counts").groupby(["sigma", "N"]):
        for n in [200, 1000]:
            u = g[g.draw < n]
            rows.append(
                dict(
                    sigma=s,
                    N=N,
                    n=n,
                    miss=u.error.isna().sum(),
                    multiple=(u.events > 1).sum(),
                    selection=u.selection.mean(),
                    mae=u.error.abs().median(),
                    lo=u.error.quantile(0.025),
                    median=u.error.median(),
                    hi=u.error.quantile(0.975),
                )
            )
    csv(out / "stability.csv", rows)
    rows = []
    q, e = grid(0)
    for bar, x, y, er, mask in measured():
        z = np.unique(np.r_[x[-1], q[q > x[-1]]])
        _, E, W = nodes(z, np.interp(z, q, e), 32)
        for T in [0.70, 0.85, 1.2]:
            real = np.sum(W / np.expm1(E / T))
            Emin = np.interp(z, q, e).min()
            bound = (z[-1] ** 3 - z[0] ** 3) * C / 3 / np.expm1(Emin / T)
            _, A, M = nodes(q, e, 32)
            total = np.sum(M / np.expm1(A / T))
            assert real <= bound
            rows.append(
                dict(
                    mask_bar=bar,
                    T=T,
                    cut=x[-1],
                    qmax=z[-1],
                    floor=Emin,
                    actual=real / total,
                    ceiling=bound / total,
                )
            )
    csv(out / "tail.csv", rows)
    return ["transfer.csv", "stability.csv", "tail.csv"]


def enclose(out):
    # Sharp box: every center in [a,b] sees at most the measure in (a-w/2,b+w/2].
    z = pd.read_csv(out / "roots.csv").query(
        "source=='frozen' and P in [0,250,1250,2000] and k in [2,4,16] and sigma==0"
    )
    rows = []
    for row in z.itertuples():
        a = Spectrum(*grid(row.P)).prepare(row.root, 24)
        w = row.k / 256
        for label, band, win in zip("LH", BANDS, (row.Al, row.Ah)):
            start, end = band
            grid0 = np.linspace(start + w / 2, end - w / 2, 257)
            lo = grid0[:-1]
            hi = grid0[1:]
            value = win / C
            count = 0
            for j in range(36):
                assert len(lo) < 170000, "unresolved center or missed maximum"
                count += len(lo)
                bound = a.cdf(hi + w / 2) - a.cdf(lo - w / 2)
                ratio = bound.max() / value - 1
                if ratio < 1e-4:
                    break
                keep = bound >= value * (1 - 1e-9)
                lo = lo[keep]
                hi = hi[keep]
                mid = (lo + hi) / 2
                lo, hi = np.r_[lo, mid], np.r_[mid, hi]
            assert -1e-7 < ratio < 1e-4
            rows.append(
                dict(
                    P=row.P,
                    k=row.k,
                    band=label,
                    root=row.root,
                    radius=ratio,
                    levels=j + 1,
                    evaluated=count,
                    remaining=len(lo),
                )
            )
    csv(out / "enclosures.csv", rows)
    rows = []
    for p in [0, 250]:
        q, e = grid(p)
        Q, E, W = nodes(q, e, 32, maxstep=0.020)
        for t in [0.35, 0.7, 1.2]:
            N = W / np.expm1(E / t)
            for s in [0.005, 0.02, 0.05, 0.25]:
                below = N @ ndtr(-E / s) / N.sum()
                above = N @ ndtr((E - 28) / s) / N.sum()
                rows.append(
                    dict(
                        P=p,
                        T=t,
                        sigma=s,
                        below=below,
                        above=above,
                        clipped=1 - below - above,
                        normalization=1 / (1 - below - above),
                    )
                )
    csv(out / "clipping.csv", rows)
    return ["enclosures.csv", "clipping.csv"]


def instrument(out):
    """Gaussian elastic-width stress only. This is not a detector calibration."""
    rows = []
    for p in [0, 250]:
        a = Spectrum(*grid(p))
        for mev in [0.070, 0.120, 0.230, 0.920]:
            sig = mev * 1.602176634e-22 / KB / np.sqrt(8 * np.log(2))
            v = findroot(a, 4 / 256, sig)
            t = v["root"] if np.isfinite(v["root"]) else 0.70
            R, l, h = peaks(a, t, 4 / 256, sig)
            rows.append(
                dict(
                    P=p,
                    elastic_meV=mev,
                    sigma=sig,
                    **v,
                    composition_at=t,
                    high_sector=a.direct(h[1], 4 / 256, sig, t, sector=1) / h[0],
                    low_sector=a.direct(l[1], 4 / 256, sig, t, sector=0) / l[0],
                )
            )
    csv(out / "instrument.csv", rows)
    return ["instrument.csv"]
