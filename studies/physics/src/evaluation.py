"""Pressure evaluation. Integer P codes denote hundredths of atm, except 0 = SVP."""

from engine import *
from scipy.signal import fftconvolve
from scipy.optimize import brentq
from functools import lru_cache
from itertools import chain
from multiprocessing import Pool
from helium_entropy.sources import DEV, TEST

BANDS = ((0.0, 5.0), (7.0, 10.0))
C0 = Path(__file__).resolve().parents[1] / "configs"


def peaks(a, T, w, s=0, n=16, mode=0, phase=None, ref=1, bands=BANDS):
    a.prepare(T, n)
    lo, hi = [
        a.peak(b, w, s, j if mode else -1, phase, ref) for j, b in enumerate(bands)
    ]
    R = np.log(hi[0] / lo[0]) if min(hi[0], lo[0]) > 0 else np.nan
    return R, lo, hi


def findroot(a, w, s, guess=None, n=16, mode=0, phase=None, ref=1, bands=BANDS):
    def f(t):
        return peaks(a, t, w, s, n, mode, phase, ref, bands)[0]

    l, r = (
        (0.35, 1.2)
        if guess is None or not np.isfinite(guess)
        else (max(0.35, guess - 0.017), min(1.2, guess + 0.017))
    )
    fl, fr = f(l), f(r)
    if not fl <= 0 <= fr and (l, r) != (0.35, 1.2):
        l, r = 0.35, 1.2
        fl, fr = f(l), f(r)
    if not fl <= 0 <= fr:
        return dict(root=np.nan, left=l, right=r, Rl=fl, Rr=fr, reason="unbracketed")
    t = brentq(f, l, r, xtol=1e-10)
    R, lo, hi = peaks(a, t, w, s, n, mode, phase, ref, bands)
    return dict(
        root=t,
        left=l,
        right=r,
        Rl=fl,
        Rr=fr,
        reason="boundary" if t in (0.35, 1.2) else "bracketed",
        res=R,
        xl=lo[1],
        xh=hi[1],
        Al=lo[0] * C,
        Ah=hi[0] * C,
        tiesL=lo[2],
        tiesH=hi[2],
    )


def details(a, r, w, s, n=16):
    t = r["root"]
    if not np.isfinite(t):
        return {}
    a.prepare(t, n)
    h = r["xh"]
    l = r["xl"]

    def rate(x):
        return (
            np.log(a.direct(x, w, s, t + 1e-5, n))
            - np.log(a.direct(x, w, s, t - 1e-5, n))
        ) / 2e-5

    def curv(x):
        delta = max(1.0e-5, s / 50)
        return (
            np.log(a.direct(x - delta, w, s, t, n))
            + np.log(a.direct(x + delta, w, s, t, n))
            - 2 * np.log(a.direct(x, w, s, t, n))
        ) / delta**2

    other = max(
        a.peak(b, w, s) for b in [(5 - w, 7 + w), (10 - w, max(11, max(a.e) + w))]
    )
    return dict(
        slope=rate(h) - rate(l),
        lo_fraction=a.direct(l, w, s, t, n, 0) * C / r["Al"],
        hi_fraction=a.direct(h, w, s, t, n, 1) * C / r["Ah"],
        third=other[0] * C / r["Al"],
        other_center=other[1],
        curveL=curv(l) if s else np.nan,
        curveH=curv(h) if s else np.nan,
    )


def scan(a, t, settings, scale=1024):
    a.prepare(t, 8)
    dx = 1 / scale
    grid0 = np.arange(0, int(np.ceil(a.e.max() * scale)) + 1) / scale
    ys = np.diff(a.cdf(grid0, 0)) + np.diff(a.cdf(grid0, 1))
    results = []
    for sigma in sorted({s for k, s in settings}):
        if sigma:
            idx = np.arange(-int(10 * sigma * scale) - 1, int(10 * sigma * scale) + 2)
            v = np.exp(-0.5 * (idx / (sigma * scale)) ** 2)
            # Evaluate the recorded-energy grid. No clipping or renormalization of detector losses.
            y = fftconvolve(ys, v / v.sum(), mode="same")
        else:
            y = ys

        # Independent sums within each band avoid subtracting the large low-energy total at low T.
        def pre(part):
            return np.r_[0, part.cumsum()]

        low = pre(y[: 5 * scale])
        high = pre(y[7 * scale : 10 * scale])
        for k, s in settings:
            if s != sigma:
                continue
            m = int(k * scale / 256)
            u = low[m:] - low[:-m]
            v = high[m:] - high[:-m]
            i = u.argmax()
            j = v.argmax()
            results.append(
                (
                    k,
                    s,
                    t,
                    np.log(max(v[j], 1e-80) / u[i]),
                    (i + m / 2) / scale,
                    7 + (j + m / 2) / scale,
                )
            )
    return results


def vary(P, t):
    return Spectrum(*grid(P, round(100 * t)))


def evaluate(arg):
    P, dynamic = arg
    a = Spectrum(*grid(P))
    settings = list(cases(P))
    paths = []
    for j in range(35, 121):
        t = j / 100
        if dynamic:
            a = vary(P, t)
        paths.extend(scan(a, t, settings))
    table = pd.DataFrame(paths, columns=["k", "sigma", "T", "R", "xl", "xh"])
    records = []
    for (k, s), d in table.groupby(["k", "sigma"]):
        k = int(k)
        w = k / 256
        tr = d["T"].to_numpy()
        y = d.R.to_numpy()
        idx = np.where((y[:-1] <= 0) & (y[1:] >= 0))[0]
        guess = tr[idx[0]] + 0.005 if len(idx) else None
        if dynamic:
            events = []
            for i in np.unique(
                np.concatenate(
                    [np.arange(max(0, j - 2), min(len(tr), j + 4)) for j in idx]
                    or [np.arange(len(tr))]
                )
            ):
                aa = vary(P, tr[i])
                rr, L, H = peaks(aa, tr[i], w, s)
                y[i] = rr
                table.loc[d.index[i], ["R", "xl", "xh"]] = [rr, L[1], H[1]]
                events.append((i, rr, L, H))
            ix = np.flatnonzero((y[:-1] < 0) & (y[1:] >= 0))
            ev = [tr[i] - 0.01 * y[i] / (y[i + 1] - y[i]) for i in ix]
            if len(ev):
                i = ix[0]
                j, L, H = next((i, l, h) for i, rr, l, h in events if i == ix[0])
                rec = dict(
                    root=ev[0],
                    left=tr[i],
                    right=tr[i + 1],
                    Rl=y[i],
                    Rr=y[i + 1],
                    reason="discrete log interpolation",
                    xl=L[1],
                    xh=H[1],
                    slope=(y[i + 1] - y[i]) * 100,
                    events=str(list(map(float, ev))),
                )
            else:
                rec = dict(root=np.nan, reason="absent")
        else:
            rec = findroot(a, w, s, guess)
            rec.update(details(a, rec, w, s))
        records.append(
            dict(
                P=P,
                source="dynamic" if dynamic else "frozen",
                k=k,
                sigma=s,
                min_scan_step=np.diff(y).min(),
                ups=len(idx),
                downs=sum((y[1:] < 0) & (y[:-1] >= 0)),
                **rec,
            )
        )
    return records, table.assign(P=P, source="dynamic" if dynamic else "frozen")


def pressure(out):
    cfg = json.loads((C0 / "protocol.json").read_text())
    jobs = [
        (p, d)
        for p in (250, 0, 10, 500, 1000, 1500, 2000, *TEST)
        if p or "--no-external" not in sys.argv
        for d in ([False, True] if p else [False])
    ]
    cache = (
        ROOT
        / "runs/plan2/physics"
        / hashlib.sha256(str(out.resolve()).encode()).hexdigest()[:12]
        / (
            "grid-"
            + hashlib.sha256(
                "".join(
                    digest(z)
                    for z in [
                        Path(__file__),
                        C0 / "forecast_receipt.json",
                        Path(__file__).parent / "engine.py",
                        Path(__file__).parent / "baseline.py",
                    ]
                ).encode()
            ).hexdigest()[:12]
        )
    )
    cache.mkdir(exist_ok=True, parents=True)

    def key(j):
        return cache / f"{j[0]}_{int(j[1])}"

    def ok(j):
        f = key(j).with_suffix(".json")
        return f.exists() and all(
            digest(cache / p) == v for p, v in json.loads(f.read_text()).items()
        )

    todo = [j for j in jobs if not ok(j)]
    with Pool(4) as pool:
        import time

        start = time.time()
        for j, (rows, tab) in zip(todo, pool.imap(evaluate, todo)):
            k = key(j)
            csv(k.with_suffix(".csv"), rows)
            csv(k.with_suffix(".path"), tab)
            dump(
                k.with_suffix(".json"),
                filesum(cache, [k.with_suffix(".csv"), k.with_suffix(".path")]),
            )
            print(j, len(rows), round(time.time() - start, 1), "sec", flush=True)
    assert all(ok(j) for j in jobs)
    d = pd.concat([pd.read_csv(key(j).with_suffix(".csv")) for j in jobs])
    f = pd.read_csv(C0 / "forecast.csv")
    d = d.merge(f, on=["P", "k", "sigma"], validate="many_to_one")
    for name in ["pred", "bose", "sampled", "background", "dilute", "blur"]:
        d[name + "_error"] = d[name] - d.root
    csv(out / "roots.csv", d)
    csv(
        out / "trajectories.csv",
        pd.concat([pd.read_csv(key(j).with_suffix(".path")) for j in jobs]),
    )
    return ["roots.csv", "trajectories.csv"]
