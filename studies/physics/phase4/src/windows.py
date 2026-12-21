"""Moving-window roots from chord intersections and direct cell quadrature."""

from phase4_core import *
from histogram import gl
from scipy.optimize import minimize_scalar, brentq
from scipy.interpolate import PchipInterpolator
from multiprocessing import Pool

sys.path.insert(0, str(S / "physics/src"))
from evaluation import Spectrum, findroot

BANDS = ((0.0, 5.0), (7.0, 10.0))


def cells(q, e, left, w, n=12, side=1):
    # All windows use (x,x+w] at side +1. Side -1 supplies the left-hand limit.
    a = np.minimum(e[:-1], e[1:])
    b = np.maximum(e[:-1], e[1:])
    x = np.atleast_1d(left)[:, None]
    i, j = np.nonzero(
        ((a < x + w) & (b > x) & (a != b))
        | (
            (a == b)
            & (((a > x) & (a <= x + w)) if side == 1 else ((a >= x) & (a < x + w)))
        )
    )
    low = x[i, 0]
    delta = np.diff(e)[j]
    m = delta == 0
    t = np.clip((low - e[j]) / np.where(m, 1, delta), 0, 1)
    u = np.clip((low + w - e[j]) / np.where(m, 1, delta), 0, 1)
    t[m] = 0
    u[m] = 1
    z, g = gl(n)
    frac = t[:, None] + (u - t)[:, None] * z
    h = np.diff(q)[j]
    wave = q[j, None] + h[:, None] * frac
    E = e[j, None] + delta[:, None] * frac
    weights = wave**2 * g * (np.abs(u - t) * h)[:, None]

    def value(T):
        return np.bincount(
            i, weights=(weights / np.expm1(E / T)).sum(1), minlength=len(x)
        )

    return value


class Band:
    def __init__(self, q, e, band, w, phase, ref=1):
        self.q, self.e, self.w = q, e, w
        self.fixed = phase is not None
        l, r = band
        if self.fixed:
            x = (np.arange(np.ceil(l / w - phase), np.floor(r / w - phase)) + phase) * w
        else:
            dx = min(0.0125, w * 0.7) / ref
            contacts = np.r_[l, r - w, e, e - w, np.arange(l, r - w, dx)]
            x = np.unique(contacts[(contacts >= l) & (contacts <= r - w)])
        self.grid = x
        self.eval = cells(q, e, x, w)
        self.atom = None
        if not self.fixed and np.any(np.diff(e) == 0):
            flat = e[:-1][np.diff(e) == 0]
            lim = np.unique(np.r_[flat, flat - w])
            lim = lim[(lim > l) & (lim <= r - w)]
            if len(lim):
                self.atom = (lim, cells(q, e, lim, w, side=-1))

    def best(self, T):
        v = self.eval(T)
        x = self.grid
        ids = np.where((v >= np.r_[-1, v[:-1]]) & (v >= np.r_[v[1:], -1]))[0]
        imax = v.argmax()
        opts = [(v[imax], x[imax], "node")]
        if self.atom is not None:
            u, a = self.atom
            r = a(T)
            j = r.argmax()
            opts.append((r[j], u[j], "left"))
        if not self.fixed:
            q, e, w = self.q, self.e, self.w
            for j in ids[v[ids] >= 0.995 * v[imax]]:
                lo = x[max(0, j - 1)]
                hi = x[min(len(x) - 1, j + 1)]
                if hi - lo > 1e-12:
                    # Optimize separately on either side of a contact.
                    for left, right in [(lo, x[j]), (x[j], hi)]:
                        if right - left <= 1e-11:
                            continue

                        def f(z):
                            return -cells(q, e, [z], w)(T)[0]

                        # Test derivative signs on this interval before bounded optimization.
                        gap = min(2e-10, (right - left) / 8)
                        zz = np.array([left + gap, (left + right) * 0.5, right - gap])

                        def density(E):
                            y = E[:, None]
                            b = np.diff(e)
                            ix, k = np.nonzero(
                                (y > np.minimum(e[:-1], e[1:]))
                                & (y < np.maximum(e[:-1], e[1:]))
                            )
                            r = np.diff(q)[k] / b[k]
                            Q0 = q[k] + r * (E[ix] - e[k])
                            return np.bincount(
                                ix, weights=Q0**2 * abs(r), minlength=3
                            ) / np.expm1(E / T)

                        slope = density(zz + w) - density(zz)
                        if np.any((slope[:-1] >= 0) & (slope[1:] <= 0)):
                            s = minimize_scalar(
                                f,
                                bounds=(left, right),
                                method="bounded",
                                options={"xatol": 1e-12},
                            )
                            opts.append((-s.fun, s.x, "interior"))
        height, start, which = max(opts)
        others = [v[i] for i in ids if abs(x[i] - start) > self.w / 2]
        return height, start + self.w / 2, which, 1 - max(others, default=0.0) / height


def solve(q, e, w, phase=None, ref=1):
    low, high = [Band(q, e, b, w, phase, ref) for b in BANDS]

    def f(T):
        return np.log(high.best(T)[0] / low.best(T)[0])

    l, r = f(0.35), f(1.2)
    if not l <= 0 <= r:
        return dict(root=np.nan, left=l, right=r)
    t = brentq(f, 0.35, 1.2, xtol=5e-13)
    a, b = low.best(t), high.best(t)
    return dict(
        root=t,
        left=l,
        right=r,
        low_center=a[1],
        high_center=b[1],
        residual=f(t),
        low_kind=a[2],
        high_kind=b[2],
        low_gap=a[3],
        high_gap=b[3],
    )


def one(p):
    q, e = curve(p, 35)
    rows = []
    for k, phase in [(2, None), (4, None), (16, None)] + [(4, j / 4) for j in range(4)]:
        w = k / 256
        r = solve(q, e, w, phase)
        # Earlier independently coded cumulative integrals and denser grid.
        z = findroot(
            Spectrum(q, e),
            w,
            0,
            n=24,
            phase=None if phase is None else (-phase) % 1,
            ref=3,
        )
        rows.append(
            dict(
                P=p,
                kind="sliding" if phase is None else "aligned",
                k=k,
                phase=phase,
                **r,
                alt=z["root"],
                diff_mK=(r["root"] - z["root"]) * 1000,
                alt_lo=z["xl"],
                alt_hi=z["xh"],
                flat=int((np.diff(e) == 0).sum()),
            )
        )
    for k in [2, 4, 16]:
        w = k / 256
        c = findroot(Spectrum(q, e, "pchip"), w, 0, n=20, ref=2)
        # Direct integration at twice center resolution with higher-order quadrature.
        c2 = findroot(Spectrum(q, e, "pchip"), w, 0, n=32, ref=4, guess=c["root"])
        rows.append(
            dict(
                P=p,
                kind="pchip",
                k=k,
                phase=None,
                root=c["root"],
                low_center=c["xl"],
                high_center=c["xh"],
                residual=c["res"],
                alt=c2["root"],
                diff_mK=(c["root"] - c2["root"]) * 1000,
                alt_lo=c2["xl"],
                alt_hi=c2["xh"],
            )
        )
    return rows


def run(bench=False):
    t0 = time.monotonic()
    if bench:
        z = pd.DataFrame(one(250))
        print(
            z[["kind", "k", "phase", "root", "alt", "diff_mK"]].to_string(index=False)
        )
        print(
            "one pressure s, projected serial seconds",
            time.monotonic() - t0,
            (time.monotonic() - t0) * 22,
        )
        return
    with Pool(int(os.getenv("P4_WORKERS", 4))) as pool:
        res = pool.map(one, PRESS)
    table = save(P, "windows", [v for g in res for v in g])
    assert table.root.notna().all()
    baseline = read(S / "physics/results/pressure.csv").set_index("P")
    comp = []
    diag = []
    inversions = []
    span = []
    for p, z in table.groupby("P"):
        aligned = z.query("kind=='aligned'")
        slide = z.query("kind=='sliding'").set_index("k")
        if p in baseline.index:
            for k, label in [(2, "fine"), (4, "native"), (16, "coarse")]:
                comp.append(
                    dict(
                        P=p,
                        k=k,
                        new=slide.loc[k, "root"],
                        old=baseline.loc[p, label],
                        error_mK=1000 * (slide.loc[k, "root"] - baseline.loc[p, label]),
                    )
                )
        span.append(
            dict(
                P=p,
                width_span=1000 * np.ptp(slide.root),
                phase_span=1000 * np.ptp(aligned.root),
                max_offset_vs_sliding=1000
                * max(abs(aligned.root - slide.loc[4, "root"])),
                pchip_delta_mK=1000
                * (
                    z.query("kind=='pchip' and k==4").root.item() - slide.loc[4, "root"]
                ),
            )
        )
    a = save(P, "window_span", span)
    checks = save(P, "phase2_roots", comp)

    def examine(kind, k, phase, d):
        for n, v in [(22, d), (21, d[d.P != 250])]:
            t = v.root.to_numpy()
            p = v.P.to_numpy()
            diff = 1000 * np.diff(t)
            d2 = 1000 * (t[None, :] - t[:, None])
            ii, jj = np.where(np.triu(d2 > 1e-6, 1))
            pairs = [(i, j) for i, j in zip(ii, jj)]
            for i, j in pairs:
                inversions.append(
                    dict(
                        kind=kind,
                        k=k,
                        phase=phase,
                        n=n,
                        first=p[i],
                        second=p[j],
                        adjacent=int(j == i + 1),
                        rise_mK=d2[i, j],
                    )
                )
            diag.append(
                dict(
                    kind=kind,
                    k=k,
                    phase=phase,
                    n=n,
                    increases=(diff > 1e-6).sum(),
                    decreases=(diff < -1e-6).sum(),
                    pair_inversions=len(pairs),
                    max_rise=max(diff),
                    min_abs_step=min(abs(diff)),
                    span_mK=np.ptp(t) * 1000,
                    net_mK=1000 * (t[-1] - t[0]),
                )
            )

    for (kind, k, ph), d in table.groupby(["kind", "k", "phase"], dropna=False):
        examine(kind, k, ph, d)
    for name in ["dense", "reported"]:
        examine(
            "moving_" + name,
            4,
            0,
            data(P, "target_brackets").query("grid==@name and source=='raw'"),
        )
    a1 = save(P, "pressure_order", diag)
    save(P, "inversions", inversions)
    print(a1.query("n==22").to_string(index=False))
    print(
        "max deltas mK",
        a.drop(columns="P").abs().max().to_dict(),
        checks.error_mK.abs().max(),
        table.groupby("kind").diff_mK.apply(lambda v: v.abs().max()).to_dict(),
    )


if __name__ == "__main__":
    run("--bench" in sys.argv)
