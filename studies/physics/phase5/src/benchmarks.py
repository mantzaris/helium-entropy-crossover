"""Pre-replay independent results. No auxiliary archive required."""

from independent import *
import time


def pressure():
    a = pd.read_csv(P4 / "paired.csv")
    d = a[(a.grid == "reported") & (a.selected == 1) & (a.P != 250) & (a.crossing == 1)]
    assert len(d) == 61 and d.inside.sum() == 5
    rows = []
    for method, f in d.groupby("method"):
        y = f.root.to_numpy()
        m = np.stack(
            [np.ones(len(f)), f.P.to_numpy() / 100, f.peak.to_numpy() / 100], axis=1
        )
        for n in [2, 3]:
            A = m[:, :n]
            # PRESS from the hat diagonal, then explicit deletion for comparison.
            Q, R = np.linalg.qr(A)
            diff = (Q @ (Q.T @ y) - y) / (1 - (Q**2).sum(1))
            for i in range(len(f)):
                sel = np.arange(len(f)) != i
                z = A[i] @ np.linalg.lstsq(A[sel], y[sel], rcond=None)[0] - y[i]
                assert abs(z - diff[i]) < 1e-12
                rows.append(
                    dict(method=method, P_atm=m[i, 1], columns=n, error_mK=1e3 * z)
                )
    return save("pressure_LOO", rows)


def main():
    q, e, x, y, s = data()
    a = pressure()
    print(a.groupby(["method", "columns"]).error_mK.apply(lambda v: abs(v).mean()))
    t, u, h, g = adopted()
    results = []
    spec = []
    fits = []
    pars = {}
    pairs = ladder()
    for tag, (p, m, params) in dict(base=(e, e, {}), **pairs).items():
        pars[tag] = params
        v = heat(q, p, TS, 14) / heat(q, m, TS, 14) - 1
        D = (np.interp(x, q, p - m) / MU) / s
        item = dict(
            pair=tag,
            D=np.linalg.norm(D),
            distance_inf=max(abs(D)),
            signed_ppm=v[abs(v).argmax()] * 1e6,
            abs_ppm=max(abs(v)) * 1e6,
            symmetric_ppm=np.expm1(max(abs(np.log1p(v)))) * 1e6,
        )
        r = []
        for sign, z in zip(["plus", "minus"], [p, m]):
            if tag == "base" and sign == "minus":
                r.append(r[0])
                continue
            E, C = residuals(q, z, 14)
            cv = heat(q, z, TS, 14)
            dx = np.interp(x, q, z - e) / MU / s
            amp, slope = physical(q, e, z)
            fits.append(
                dict(
                    pair=tag,
                    side=sign,
                    step_K=amp,
                    relative_slope=slope,
                    change_inf=max(abs(dx)),
                    change_L2=np.linalg.norm(dx),
                    Emax=max(abs(E / s)),
                    qmax=x[abs(E / s).argmax()],
                    Erms=np.mean((E / s) ** 2) ** 0.5,
                    E2=np.linalg.norm(E / s),
                    Cmax=max(abs(C / h)),
                    Cworst=t[abs(C / h).argmax()],
                    Crms=np.mean((C / h) ** 2) ** 0.5,
                    fit70=cv[35] / grey(0.70) - 1,
                    anchor_ppm=1e6 * (cv[-1] / heat(q, e, [0.85], 14)[0] - 1),
                )
            )
            roots = []
            for sigma in SIG:
                start = time.monotonic()
                a = root(q, z, sigma)
                print(
                    tag,
                    sign,
                    sigma,
                    round(a["root"], 11),
                    round(time.monotonic() - start, 3),
                    flush=True,
                )
                assert a["fleft"] < 0 < a["fright"]
                spec.append(dict(pair=tag, side=sign, sigma=sigma, **a))
                roots.append(a["root"])
            r.append(roots)
        for k, d in zip(SIG, (np.array(r[0]) - r[1]) * 1e3):
            item["d" + str(k)] = d
        results.append(item)
    save("independent_roots", spec)
    save("independent_fit", fits)
    dump("benchmark_parameters", pars)
    print(save("independent_pairs", results).to_string(index=False))


if __name__ == "__main__":
    main()
