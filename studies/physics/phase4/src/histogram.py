"""Independent energy-edge intersection and quadrature on radial cells."""

from phase4_core import *
from scipy.special import entr
from scipy.integrate import quad
from scipy.optimize import brentq
from math import expm1


@lru_cache(None)
def gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (1 + x) / 2, w / 2


def partition(q, e, w=W):
    # Enumerate every integer edge strictly inside each chord in one vector operation.
    low = np.minimum(e[:-1], e[1:])
    high = np.maximum(e[:-1], e[1:])
    first = np.floor(low / w).astype(int) + 1
    n = np.maximum(0, np.ceil(high / w).astype(int) - first)
    i = np.repeat(np.arange(len(n)), n)
    k = first[i] + np.arange(i.size) - np.repeat(np.cumsum(n) - n, n)
    qx = q[i] + np.diff(q)[i] * ((k * w - e[i]) / np.diff(e)[i])
    u = np.unique(np.r_[q, qx])
    y = np.interp(u, q, e)
    return (
        u[:-1],
        np.diff(u),
        y[:-1],
        np.diff(y),
        np.floor((y[:-1] + y[1:]) / (2 * w)).astype(int),
    )


def integrate(parts, T, n=12):
    a, h, b, v, j = parts
    x, w = gl(n)
    q = a[:, None] + np.outer(h, x)
    E = b[:, None] + np.outer(v, x)
    weights = (q * q / np.expm1(E / T)) @ w * h * (1e30 / (2 * np.pi**2))
    return np.bincount(j, weights, minlength=N), np.bincount(
        j, weights * (a < 0.95 - 1e-13), minlength=N
    )


def direct(q, y, T):
    # Direct adaptive integral before any bin partition, independent error control.
    def f(x):
        E = np.interp(x, q, y)
        return x * x / expm1(E / T) if x else 0.0

    value = quad(f, 0, 3, epsabs=1e-25, epsrel=3e-13, points=q[1:-1], limit=400)[0]
    return value * 1e30 / (2 * np.pi**2)


def run(bench=False):
    raw = []
    stats = []
    controls = []
    xref = []
    checks = []
    supplied = statecols(read(H / "histogram_heights.csv")).set_index(["P", "t"])
    q, curves_all = curves()
    refs = ref()["counts"]
    t0 = time.perf_counter()
    chosen = PRESS if not bench else [1500]
    SCR.mkdir(parents=True, exist_ok=True)
    for p in chosen:
        target = []
        sector = []
        part0 = None
        y0 = None
        for t in range(10, 211) if not bench else range(10, 111, 5):
            q, e = curve(p, t)
            T = t / 100
            if y0 is None or not np.array_equal(y0, e):
                part0 = partition(q, e)
                y0 = e
            v, lo = integrate(part0, T)
            total = v.sum()
            a = v / total
            b = cut(a)
            l, r, h = height(a)
            l1, r1, h1 = height(b)
            target.append(a)
            sector.append(lo / total)
            raw.append(
                dict(
                    P=p,
                    t=t,
                    N_m3=total,
                    low=l,
                    high=r,
                    ratio=h,
                    cut_ratio=h1,
                    cut_removed=tv(a, b),
                    Shannon=entr(a).sum(),
                    Renyi2=-np.log(a @ a),
                    minEntropy=-np.log(a.max()),
                    low_fraction=lo.sum() / total,
                    occupied=np.count_nonzero(a),
                    retained=np.count_nonzero(b),
                )
            )
            if (p, t) in supplied.index:
                s = supplied.loc[p, t]
                z, _ = integrate(part0, T, 24)
                base = dict(
                    P=p,
                    t=t,
                    N_rel=total / s.excitations_per_m3 - 1,
                    N24_rel=total / z.sum() - 1,
                    tv24=tv(a, z / z.sum()),
                    cut_flip=int(((a >= 1e-13) != (z / z.sum() >= 1e-13)).sum()),
                    low_error=l - s.low_peak_per_K,
                    high_error=r - s.roton_peak_per_K,
                    ratio_error=h - s.height_ratio,
                    ratio_rel=(h - s.height_ratio) / max(1, abs(s.height_ratio)),
                    cut_ratio_error=h1 - s.height_ratio,
                    cut_low_error=l1 - s.low_peak_per_K,
                    cut_high_error=r1 - s.roton_peak_per_K,
                )
                if p == 250:
                    u = np.pad(refs[t - 10], (0, N - refs.shape[1]))
                    base.update(
                        archive_TV=tv(u / u.sum(), a), archive_N_rel=total / u.sum() - 1
                    )
                checks.append(base)
            if p in (10, 250, 1400, 1500, 2000) and t in (10, 40, 45, 70, 75, 120, 210):
                z, _ = integrate(part0, T, 48)
                xref.append(
                    dict(
                        P=p,
                        t=t,
                        tv48=tv(a, z / z.sum()),
                        N48_rel=total / z.sum() - 1,
                        adaptive_N_rel=total / direct(q, e, T) - 1,
                        ratio48_delta=h - height(z / z.sum())[2],
                    )
                )
        if not bench:
            np.save(SCR / f"p{p}.npy", target)
            if p == 250:
                np.save(SCR / "sector.npy", sector)
    print(
        "states, seconds, projected s",
        len(raw),
        time.perf_counter() - t0,
        (time.perf_counter() - t0) / len(raw) * 4422,
        flush=True,
    )
    ch = pd.DataFrame(checks)
    print(ch.drop(columns=["P", "t"]).abs().max())
    if bench:
        return
    tab = save(P, "target_grid", raw)
    save(P, "histogram_checks", checks)
    save(P, "direct_checks", xref)
    for p, df in tab.groupby("P"):
        for name, step in [("dense", 1), ("reported", 1 if p == 250 else 5)]:
            z = df if name == "dense" or p == 250 else df.query("t<=120 and t%5==0")
            for label in (
                ["raw", "cut", "supplied"] if name == "reported" else ["raw", "cut"]
            ):
                y = (
                    supplied.loc[p].loc[z.t, "height_ratio"].to_numpy()
                    if label == "supplied"
                    else z["ratio" if label == "raw" else "cut_ratio"].to_numpy()
                )
                b = brackets(z.t.to_numpy(), y, step)
                for j, s in enumerate(b or [{}]):
                    stats.append(
                        dict(
                            P=p,
                            grid=name,
                            source=label,
                            count=len(b),
                            crossing=j + 1 if b else 0,
                            **s,
                        )
                    )
            if name == "reported":
                for m in ["Shannon", "Renyi2", "minEntropy"]:
                    ids = maxima(z.t.to_numpy(), z[m].to_numpy(), step)
                    controls.append(
                        dict(
                            P=p,
                            method=m,
                            nlocal=len(ids),
                            selected=z.iloc[ids][m].idxmax() if len(ids) else np.nan,
                            global_t=int(z.loc[z[m].idxmax(), "t"]),
                            peaks=" ".join(str(t) for t in z.iloc[ids].t),
                        )
                    )
                    if len(ids):
                        controls[-1]["selected"] = int(
                            z.loc[controls[-1]["selected"], "t"]
                        )
    save(P, "target_brackets", stats)
    save(M, "fixed_controls", controls)


if __name__ == "__main__":
    run("--bench" in sys.argv)
