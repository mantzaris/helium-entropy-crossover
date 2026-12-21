"""Exploratory follow-up after the locked comparison. Never used for training."""

from uncertainty import *


def profile(out):
    q, e = grid(250)
    a = Spectrum(q, e)
    f = fit(q, e)
    x = np.linspace(0, min(3.0, q.max()), 301)
    y = np.polynomial.Chebyshev.fit(q, e, 18)(x)
    rows = []
    for name, u, v in [("shape", x, y), ("acoustic", x[:21], x[:21] * f["b"])]:
        rows.extend(dict(series=name, x=i, y=j) for i, j in zip(u, v))
    d = read("reference").query("P==250 and width==4")
    for name in ["fr", "rr"]:
        rows.extend(dict(series=name, x=i, y=j) for i, j in zip(d["T"], d[name]))
    for t in [0.65, 0.75]:
        a.prepare(t)
        x = np.arange(16 * 64 + 1) / 64
        y = np.diff(a.cdf(x)) * 64 / a.F[-1]
        rows.extend(dict(series=str(t), x=i, y=j) for i, j in zip(x[:-1] + 1 / 128, y))
        z, l, h = peaks(a, t, 4 / 256)
        rows.extend(
            dict(series="selected " + str(t), x=cen, y=val * 64 / a.F[-1])
            for val, cen, _ in (l, h)
        )
    csv(out / "profiles.csv", rows)
    return ["profiles.csv"]


def deformation(out):
    # A whole-curve construction on external SVP. Fix the hottest point only.
    q, e = grid(0)
    i, j = split(q, e)

    def heat(E, T):
        Q, X, W = nodes(q, E, 16)
        a = X / T
        return np.sum(W * KB * a * a * np.exp(-a) / (-np.expm1(-a)) ** 2)

    base = heat(e, 0.85)
    g = np.where(q > q[i], (e - e[j]) / 0.060, 0)
    rows = []
    for amp in [-0.65, -0.4, 0.0, 0.4, 0.65]:

        def model(c):
            return e + amp * 0.060 * g * np.exp(-g) * (1 - c * g)

        c = (
            brentq(lambda z: heat(model(z), 0.85) - base, 0, 2, xtol=1e-12)
            if amp
            else 0
        )
        y = model(c)
        assert np.all(np.sign(np.diff(e)) == np.sign(np.diff(y)))
        a = Spectrum(q, y)
        z = [findroot(a, k / 256, 0, 0.73)["root"] for k in [2, 4, 16]]
        for t in pending_temperatures():
            V = volume(0)
            v = heat(y, t) * V * 1e-6
            rows.append(
                dict(
                    amplitude=amp,
                    c=c,
                    T=t,
                    shift_max=np.max(abs(y - e)),
                    Cv=v,
                    relative=v / (heat(e, t) * V * 1e-6) - 1,
                    empirical=v / cv(V, t) - 1,
                    lower=v / cv(V, t + 0.003) - 1,
                    upper=v / cv(V, t - 0.003) - 1,
                    fine=z[0],
                    native=z[1],
                    coarse=z[2],
                )
            )
    csv(out / "deformation.csv", rows)
    return ["deformation.csv"]


def pending_temperatures():
    return np.arange(35, 86) / 100


def sine(out):
    # des Cloizeaux-Pearson boundary in its own energy units. Uniform q.
    rows = []
    for w in np.logspace(-6, -0.5, 49):
        x = brentq(lambda t: np.sin(t) - (1 - w), 0, np.pi / 2, xtol=1e-15)
        m = np.pi - 2 * x
        exact = 2 * np.arccos(1 - w)
        assert abs(m - exact) < 1e-11
        rows.append(
            dict(
                w=w,
                mass=m,
                exact=exact,
                leading=2 * np.sqrt(2 * w),
                corrected=2 * np.sqrt(2 * w) * (1 + w / 12),
            )
        )
    csv(out / "sine.csv", rows)
    return ["sine.csv"]


class SmoothSpectrum(Spectrum):
    """Use the same partition, solving all active inverse problems in one vector."""

    def __init__(self, q, e, kind):
        super().__init__(q, e, kind)
        self.low = np.minimum(self.e[1:], self.e[:-1])
        self.high = np.maximum(self.e[1:], self.e[:-1])
        self.perm = np.argsort(self.high)
        self.asc = self.e[1:] > self.e[:-1]

    def inside(self, x):
        ix = np.argsort(x)
        X = x[ix]
        a = np.searchsorted(X, self.low, side="right")
        b = np.searchsorted(X, self.high, side="left")
        num = np.maximum(b - a, 0)
        ci = np.repeat(np.arange(len(num)), num)
        xi = ix[np.arange(len(ci)) + np.repeat(a - num.cumsum() + num, num)]
        u = self.q[ci].copy()
        v = self.q[ci + 1].copy()
        t = x[xi]
        for _ in range(42):
            p = (u + v) / 2
            left = (self.fn(p) < t) == self.asc[ci]
            u = np.where(left, p, u)
            v = np.where(left, v, p)
        return ci, xi, (u + v) / 2

    def cdf(self, x, sector=-1):
        assert sector == -1
        x = np.asarray(x).reshape(-1)
        bins = np.searchsorted(self.high[self.perm], x, side="right")
        base = np.r_[0.0, np.cumsum(np.diff(self.F)[self.perm])][bins]
        k, j, y = self.inside(x)
        part = self.primitive(y)
        np.add.at(
            base, j, np.where(self.asc[k], part - self.F[k], self.F[k + 1] - part)
        )
        return base

    def direct(self, x, w, s, t, n=24, sector=-1, adaptive=False):
        assert sector == -1 and not adaptive
        edges = x + np.array([-0.5, 0.5]) * w
        if s:
            edges = (edges[:, None] + s * np.arange(-12, 13, 2)).ravel()
        cuts = self.inside(edges)[2]
        z = np.unique(np.r_[self.q, cuts])
        z = z[np.r_[True, np.diff(z) > 2e-14]]
        mid = (z[:-1] + z[1:]) / 2
        pick = abs(self.fn(mid) - x) <= w / 2 + 12 * s + 1e-14
        if not s:
            edge_values = self.fn(mid)
            pick = (edge_values > x - w / 2) & (edge_values <= x + w / 2)
        g, m = rule(n)
        Q = z[:-1][pick, None] + np.diff(z)[pick, None] * (g + 1) / 2
        E = self.fn(Q)
        return np.sum(
            Q**2
            * self.occ(E, t)
            * (np.diff(z)[pick, None] * m / 2)
            * (kernel(E - x, w, s) if s else 1.0)
        )


def smoothjob(item):
    P, kind, k, s, guess = item
    q, e = grid(P)
    # A posteriori cutoff for the two bands only. Keep ten extra interpolation cells.
    keep = min(len(q), max(np.flatnonzero(e <= 10 + 12 * s)) + 12)
    assert (e[keep:] > 10 + 12 * s).all()
    a = SmoothSpectrum(q[:keep], e[:keep], kind)
    r = findroot(a, k / 256, s, guess)
    return dict(P=P, kind=kind, k=k, sigma=s, qmax=q[keep - 1], linear=guess, **r)


def smooth(out):
    z = pd.read_csv(out / "roots.csv").query("source=='frozen' and P in [250,0]")
    jobs = [
        (int(row.P), kind, int(row.k), row.sigma, row.root)
        for kind in ["pchip", "joined"]
        for row in z.itertuples()
    ]
    dest = (
        ROOT
        / "runs/plan2/physics"
        / hashlib.sha256(
            (
                str(out.resolve())
                + digest(Path(__file__))
                + digest(out / "roots.csv")
                + digest(Path(__file__).with_name("engine.py"))
            ).encode()
        ).hexdigest()[:16]
    )
    todo = [x for i, x in enumerate(jobs) if not (dest / (str(i) + ".json")).exists()]
    with Pool(4) as pool:
        for j, row in zip(todo, pool.imap(smoothjob, todo)):
            dump(dest / (str(jobs.index(j)) + ".json"), row)
    csv(
        out / "smooth.csv",
        [json.loads((dest / (str(i) + ".json")).read_text()) for i in range(len(jobs))],
    )
    return ["smooth.csv"]
