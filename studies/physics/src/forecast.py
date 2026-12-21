"""Forecast from geometry alone, before evaluation. No observed window masses."""

from baseline import *
from functools import lru_cache
from multiprocessing import Pool

Y = brentq(lambda x: 2 * (1 - np.exp(-x)) - x, 1, 2)
M = Y**2 / np.expm1(Y)


def fit(q, e, ac=0.10, span=0.076):
    i, j = split(q, e)
    sel = (q > 0) & (q <= ac + 1e-9)
    b = q[sel] @ e[sel] / (q[sel] @ q[sel])
    r = np.abs(q - q[j]) <= span + 1e-8
    assert r.sum() >= 3
    a, c, d = np.polyfit(q[r] - q[j], e[r], 2)
    qr = q[j] - c / (2 * a)
    gap = d - c * c / (4 * a)
    assert a > 0
    return dict(
        b=b,
        a=a,
        qr=qr,
        gap=gap,
        h=np.median(np.diff(q)),
        ac=ac,
        span=span,
        rmse_low=np.mean((b * q[sel] - e[sel]) ** 2) ** 0.5,
        rmse_high=np.mean((gap + a * (q[r] - qr) ** 2 - e[r]) ** 2) ** 0.5,
    )


@lru_cache(None)
def A(s):
    return amp(s)[0]


def cases(P):
    for k in [1, 2, 4, 8, 16]:
        for sig in sorted(
            set(
                [0.0, 0.005, 0.02, 0.05]
                + ([x * k / 256 for x in (0.25, 0.5, 1, 2, 4)] if P in (0, 250) else [])
            )
        ):
            yield k, sig


def predict(par, w, sigma, weight=1):
    b, a, r, d, h = [par[n] for n in ("b", "a", "qr", "gap", "h")]
    acoustic = M * w / b**3

    def solve(B, dilute=False):
        f = lambda t: (
            np.log(weight * B / (acoustic * t * t))
            - d / t
            - (0 if dilute else np.log1p(-np.exp(-d / t)))
        )
        return brentq(f, 0.15, 1.80) if f(0.15) * f(1.8) < 0 else np.nan

    sharp = 2 * r * r * np.sqrt(w / a)
    smooth = sharp * A(round(sigma / w, 10)) / 2
    t = solve(smooth)
    if not np.isfinite(t):
        t = 0.70
    span = np.sqrt((3 * w + 15 * sigma + 0.15) / a)
    q = h * np.arange(np.floor((r - span) / h) - 2, np.ceil((r + span) / h) + 2)
    e = d + a * (q - r) ** 2
    # Piecewise-exact acoustic leading order. Integrate shell using fitted local chords.
    if not sigma:
        u = np.unique(np.r_[e, e - w])
        u = u[(u >= e.min() - w) & (u <= e.min() + 2 * w)]
        u = np.unique(np.r_[u, e.min()])
        g, v = np.polynomial.legendre.leggauss(10)
        l = np.minimum(e[1:], e[:-1])
        j = np.abs(np.diff(e))
        sl = np.maximum(j, 1e-16)
        lo = np.clip((u[:, None] - l) / sl, 0, 1)
        hi = np.clip((u[:, None] + w - l) / sl, 0, 1)
        jac = (hi - lo) * h / 2
        E = l[None, :, None] + j[None, :, None] * (
            lo[:, :, None] + (hi - lo)[:, :, None] * (g + 1) / 2
        )
        B = (
            np.max(((v * np.expm1(d / t) / np.expm1(E / t)).sum(2) * jac).sum(1))
            * r
            * r
        )
    else:
        Q, E, V = nodes(q, e, 10, maxstep=2 * sigma)
        m = V / (C * Q**2) * r * r * np.expm1(d / t) / np.expm1(E / t)
        f = lambda z: -(m @ kernel(E - d - z, w, sigma))
        xs = np.linspace(-sigma, 2.5 * sigma + w, 29)
        k = np.argmin([f(x) for x in xs])
        B = -minimize_scalar(
            f,
            bounds=xs[[max(k - 1, 0), min(k + 1, len(xs) - 1)]],
            method="bounded",
            options={"xatol": 1e-10},
        ).fun
    bg = w * d * d / b**3
    return dict(
        dilute=solve(sharp, True),
        bose=solve(sharp),
        blur=solve(smooth),
        sampled=solve(B),
        background=solve(smooth + bg),
        pred=solve(B + bg),
        slope_ideal=t * t / (2 * (d / (1 - np.exp(-d / t)) - 2 * t)),
        A=A(round(sigma / w, 10)),
    )


def job(P):
    q, e = grid(P)
    geo = [
        dict(P=P, **fit(q, e, ac, s))
        for ac in [0.075, 0.1, 0.125]
        for s in [0.051, 0.076, 0.101]
    ]
    rows = [dict(P=P, k=k, sigma=s, **predict(geo[4], k / 256, s)) for k, s in cases(P)]
    return geo, rows


def forecast(base, create=False):
    c = base / "configs"
    path = c / "forecast_receipt.json"
    if create and not path.exists():
        for f in ("geometry.csv", "forecast.csv"):
            if (c / f).exists():
                raise RuntimeError(
                    "Unsealed forecast exists. Investigate before recovery."
                )
        with Pool(4) as pool:
            jobs = pool.map(job, (*DEV, *TEST, 0))
        for i, n in enumerate(["geometry", "forecast"]):
            csv(c / (n + ".csv"), [r for j in jobs for r in j[i]])
    d = filesum(
        c,
        [
            c / f
            for f in ["geometry.csv", "forecast.csv", "freeze.json", "protocol.json"]
        ],
    )
    d["geometry_code"] = digest(Path(__file__))
    d["fixture_code"] = digest(base / "src/baseline.py")
    if create:
        seal(path, d)
    assert len(d) == 6 and json.loads(path.read_text()) == d
    print("Forecast verified", digest(path), len(pd.read_csv(c / "forecast.csv")))
