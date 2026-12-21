"""Selector contrasts, off-grid checks, edge scaling and interventions."""

from evaluation import *


def fixed(a, w, phase, sector, bands=BANDS, s=0):
    def val(t):
        a.prepare(t, 10)
        v = []
        for j, (lc, rc) in enumerate(bands):
            y = (
                np.arange(np.ceil(lc / w + phase), np.floor(rc / w + phase))
                if lc or rc < 25
                else np.arange(-1, np.ceil(rc / w + phase))
            )
            x = (y + 0.5 - phase) * w
            k = j if sector else -1
            if s == 0:
                F = a.cdf(np.r_[x - w / 2, x[-1] + w / 2], k)
                v.append(max(np.diff(F)))
            else:
                y = a.sample(x, w, s, k, 2)
                v.append(
                    max(a.direct(x[i], w, s, t, 16, k) for i in np.argsort(-y)[:4])
                )
        return np.log(v[1] / v[0])

    return brentq(val, 0.35, 1.20, xtol=1e-10)


def origins(out):
    a = Spectrum(*grid(250))
    rows = []
    ret = []
    for k, s in [
        (1, 0),
        (2, 0),
        (4, 0),
        (8, 0),
        (16, 0),
        (4, 0.005),
        (4, 0.02),
        (4, 0.05),
    ]:
        w = k / 256
        total = findroot(a, w, s)["root"]
        own = findroot(a, w, s, mode=1)["root"]
        for phase in np.arange(128 if k == 4 and s == 0 else 4) / (
            128 if k == 4 and s == 0 else 4
        ):
            t = fixed(a, w, phase, False, s=s)
            o = fixed(a, w, phase, True, s=s)
            unrestricted = (
                fixed(a, w, phase, True, ((0, 28), (0, 28)), s)
                if phase < 0.001 or (s == 0 and phase * 4 % 1 == 0)
                else np.nan
            )
            rows.append(
                dict(
                    k=k,
                    sigma=s,
                    phase=phase,
                    unrestricted=unrestricted,
                    fixed_total=t,
                    fixed_own=o,
                    sliding_total=total,
                    sliding_own=own,
                    selector=t - o,
                    origin=own - o,
                    interaction=(total - own) - (t - o),
                )
            )
        if k == 4 and s == 0:
            for j in (4, 32, 128, 512):

                def f(t):
                    a.prepare(t)
                    v = [
                        max(
                            a.sample(
                                np.arange(l + w / 2, r - w / 2 + w / (2 * j), w / j),
                                w,
                                0,
                            )
                        )
                        for l, r in BANDS
                    ]
                    return np.log(v[1] / v[0])

                root = brentq(f, 0.65, 0.8)
                ret.append(
                    dict(divisor=j, envelope=root, continuous=total, error=root - total)
                )
    csv(out / "origins.csv", rows)
    csv(out / "envelope.csv", ret)
    return ["origins.csv", "envelope.csv"]


def quality(P):
    q, e = grid(P)
    a = Spectrum(q, e)
    v = []
    b = []
    spl = []
    g = fit(q, e)
    cut = q[split(q, e)[0]]
    for k, s in [(2, 0), (4, 0), (16, 0), (4, 0.005), (4, 0.05)]:
        w = k / 256
        R = findroot(a, w, s)
        for n, ref in [(16, 1), (32, 1), (64, 2)]:
            d = findroot(a, w, s, R["root"], n=n, ref=ref)
            for lab in ("l", "h"):
                x = d["x" + lab]
                A = d["A" + lab] / C
                val = a.direct(x, w, s, d["root"], n)
                cm = a.convolution(x, w, s, 16, 10)
                cm2 = a.convolution(x, w, s, 32, 14)
                ad = a.direct(x, w, s, d["root"], n, adaptive=True) if n == 16 else val
                v.append(
                    dict(
                        P=P,
                        k=k,
                        sigma=s,
                        n=n,
                        refinement=ref,
                        band=lab,
                        root=d["root"],
                        drift=d["root"] - R["root"],
                        mass=A,
                        relative=val / A - 1,
                        energy=cm / val - 1,
                        doubled=cm2 / val - 1,
                        adaptive=ad / val - 1,
                        center=x,
                    )
                )
        if P == 250:
            for model in ["linear", "pchip", "joined"]:
                sp = Spectrum(q, e, model)
                z = findroot(sp, w, s, R["root"])
                spl.append(
                    dict(P=P, k=k, sigma=s, kind=model, turns=len(sp.branches) - 1, **z)
                )
        if k == 4 and s in (0, 0.05):
            for side in range(5):
                for shift in [-0.5, -0.25, 0.25, 0.5] if side != 4 else [0]:
                    bands = np.array(BANDS)
                    if side < 4:
                        bands.flat[side] += shift
                    else:
                        bands[1] = g["gap"] - 1, g["gap"] + 1
                    d = findroot(a, w, s, R["root"], bands=bands)
                    b.append(
                        dict(
                            P=P,
                            k=k,
                            sigma=s,
                            edge=side,
                            shift=shift,
                            root=d["root"],
                            effect=d["root"] - R["root"],
                            contains=bands[1, 0] <= g["gap"] <= bands[1, 1],
                        )
                    )
    return v, b, spl


def consistency(out):
    with Pool(4) as pool:
        jobs = pool.map(quality, [250, 0, 1250, 2000])
    files = []
    for i, n in enumerate(["convergence", "bands", "interpolation"]):
        name = n + ".csv"
        csv(out / name, [r for j in jobs for r in j[i]])
        files.append(name)
    vv = []
    for P in [250, 0, 1250, 2000]:
        q, e = grid(P)
        i, j = split(q, e)
        co = np.polyfit(q[i - 2 : i + 3], e[i - 2 : i + 3], 2)
        fitted = -co[1] / (2 * co[0])
        for change, cut in [
            ("base", q[i]),
            ("fit", fitted),
            ("minus", q[i] - 0.05),
            ("plus", q[i] + 0.05),
            ("exclude", q[i]),
        ]:
            z = nodes(q, e, 32, 0.18, cut)
            Q, E, m = z
            if change == "exclude":
                m = m * (abs(Q - cut) > 0.05)
            for t in [0.5, 0.7, 0.9, 1.1]:
                u = thermo(Q, E, m, t, cut)
                d = 1.0e-5
                num = (
                    thermo(Q, E, m, t + d, cut)["U"] - thermo(Q, E, m, t - d, cut)["U"]
                ) / (2 * d)
                vv.append(dict(P=P, cut=change, T=t, identity=num / u["Cv"] - 1, **u))
    csv(out / "thermo.csv", vv)
    return files + ["thermo.csv"]


def stressjob(key):
    f, amount = key
    q, e = grid(250)
    p = fit(q, e)
    r = p["qr"]
    j = split(q, e)[1]
    w = 4 / 256
    s = 0.02 if f == "sigma" else 0.0
    wt = 1.0
    change = e.copy()

    def blend(y, l, h):
        x = np.clip((abs(y) - l) / (h - l), 0, 1)
        return 1 - x**3 * (10 - 15 * x + 6 * x * x)

    if f == "gap":
        change += amount * p["gap"] * blend(q - r, 0.1, 0.61)
    if f == "a":
        change += amount * p["a"] * (q - r) ** 2 * blend(q - r, 0.1, 0.32)
    if f == "b":
        change += amount * p["b"] * q * blend(q, 0.125, 0.42)
    if f == "weight":
        wt += amount
    pp = p.copy()
    if f in p:
        pp[f] *= 1 + amount
    sp = Spectrum(q, change, weight=wt)
    real_s = s * (1 + amount)
    u = predict(pp, w, real_s, wt)["pred"] - predict(p, w, s)["pred"]
    z = findroot(sp, w, real_s)
    base = findroot(Spectrum(q, e), w, s)
    return dict(
        parameter=f,
        perturb=amount,
        predicted=u,
        actual=z["root"] - base["root"],
        root=z["root"],
        turns=len(sp.branches) - 1,
        extra=np.sum(np.sign(np.diff(e)) != np.sign(np.diff(change))),
    )


def interventions(out):
    with Pool(4) as pool:
        rows = pool.map(
            stressjob,
            [
                (f, x)
                for f in ["b", "gap", "a", "weight", "sigma"]
                for x in [-0.05, -0.02, -0.01, 0.01, 0.02, 0.05]
            ],
        )
    csv(out / "interventions.csv", rows)
    a = Spectrum(*grid(250))
    v = []
    for P in [250, 0]:
        q, e = grid(P)
        i, j = split(q, e)
        for control in ["both", "dilute", "phonon", "roton", "cutoff"]:
            mask = (
                q <= 3
                if control == "cutoff" and P == 0
                else q <= q[-1] - 0.25
                if control == "cutoff"
                else q >= 0
            )
            a = Spectrum(q[mask], e[mask], boltz=control == "dilute")
            for k in (2, 4, 16):
                w = k / 256
                if control in ("phonon", "roton"):
                    # A zero-mass low band is undefined, including a roton-only case.
                    def F(t):
                        if control == "roton" and np.min(e[q >= q[i]]) > 5:
                            return np.nan
                        a.prepare(t)
                        x = [a.peak(b, w, 0, int(control == "roton"))[0] for b in BANDS]
                        return np.log(x[1] / x[0]) if min(x) > 0 else np.nan

                    l = F(0.35)
                    r = F(1.2)
                    root = brentq(F, 0.35, 1.2) if l < 0 < r else np.nan
                else:
                    z = findroot(a, w, 0)
                    l = z["Rl"]
                    r = z["Rr"]
                    root = z["root"]
                v.append(dict(P=P, case=control, k=k, root=root, left=l, right=r))
    csv(out / "controls.csv", v)
    return ["interventions.csv", "controls.csv"]


def scaling(out):
    rows = []
    for h in [0.1, 0.05, 0.025, 0.0125, 0.00625]:
        for theta in [0, 0.125, 0.25, 0.375, 0.5]:
            for beta in [0, 0.25, 1]:
                x = np.arange(-50, 51) + theta
                y = x * x
                for u in np.logspace(-3, 3, 61):
                    edge = min(y)

                    def mass(L):
                        v = np.minimum(y[:-1], y[1:])
                        d = abs(np.diff(y))
                        if beta == 0:
                            return (
                                np.clip((L + u - v) / np.maximum(d, 1e-90), 0, 1).sum()
                                - np.clip((L - v) / np.maximum(d, 1e-90), 0, 1).sum()
                            )
                        from scipy.special import ndtr

                        def prim(z):
                            return z * ndtr(z) + np.exp(-z * z / 2) / np.sqrt(2 * np.pi)

                        def cum(z):
                            return np.where(
                                d == 0,
                                ndtr((z - v) / beta),
                                beta
                                * (prim((z - v) / beta) - prim((z - v - d) / beta))
                                / np.maximum(d, 1e-100),
                            )

                        return sum(cum(L + u) - cum(L))

                    if not beta:
                        m = mass(edge)
                    else:
                        m = -minimize_scalar(
                            lambda z: -mass(z),
                            bounds=(edge - u, edge + 3 * beta),
                            method="bounded",
                        ).fun
                    rows.append(
                        dict(
                            h=h,
                            theta=theta,
                            beta=beta,
                            u=u,
                            w=37 * h * h * u,
                            mass=m * h,
                            scaled=m,
                            ratio=m / (2 * np.sqrt(u)),
                        )
                    )
    tab = pd.DataFrame(rows)
    tab["exponent"] = tab.groupby(["h", "theta", "beta"]).scaled.transform(
        lambda y: np.gradient(np.log(y), np.log(tab.u.loc[y.index]))
    )
    csv(out / "scaling.csv", tab)
    rows = []
    for case in ["shell", "origin", "spin-chain"]:
        for nu in [2] if case == "spin-chain" else [1, 2, 4]:
            for w in np.logspace(-7, -2, 21):
                x = w ** (1 / nu)
                mass = (
                    2 * (1.9**2 * x + x**3 / 3)
                    if case == "shell"
                    else x**3 / 3
                    if case == "origin"
                    else 2 * np.arccos(1 - w)
                )
                rows.append(
                    dict(
                        case=case,
                        nu=nu,
                        w=w,
                        mass=mass,
                        expected=(3 if case == "origin" else 1) / nu,
                    )
                )
    csv(out / "exponents.csv", rows)
    return ["scaling.csv", "exponents.csv"]
