"""Audit archive on its own support. Independent integration is evaluated first."""

from .sources import *
from .physics import state, split, window
from .library import Library
from .forward import quality, baseline
from scipy.stats import spearmanr


def run():
    delta = audit()
    rows = []

    def compare(key, obs, expected, tol):
        err = abs(obs - expected)
        rows.append(
            dict(
                check=key,
                observed=obs,
                expected=expected,
                absolute_error=err,
                tolerance=tol,
                passed=err <= tol,
            )
        )

    compare("max node error K", abs(delta).max(), 0, 1e-12)
    a = pd.read_csv(AUDIT / "comparison.csv")
    b = pd.read_csv("runs/reference/second/recomputed.csv")
    assert a.isna().equals(b.isna())
    compare(
        "audit cells different incl blanks",
        int((~np.isclose(a, b, rtol=1e-9, atol=1e-10, equal_nan=True)).sum()),
        0,
        0,
    )
    ref = pd.read_csv(
        ".external/replay/occupation_reference_2p5atm/thermodynamic_comparison.csv"
    )
    for key, exp in zip(["S", "Cp", "H_change"], [2.30, 4.81, 2.44]):
        compare(key + " max %", abs(ref[key + "_error_pct"]).max(), exp, 0.006)
    d = np.load(archive("rbf") / "source/inputs/w00625_zero.npz")
    counts = d["counts"]
    mass = counts / counts.sum(1)[:, None]
    p = np.where(mass >= 1e-13, mass, 0)
    p /= p.sum(1)[:, None]
    W = window(d["edges"])
    e = (d["edges"][1:] + d["edges"][:-1]) / 2
    assert np.allclose(d["Ts"], np.arange(10, 211) / 100)
    from scipy.sparse import csr_matrix

    old = csr_matrix(
        (d["window_data"], d["window_indices"], d["window_indptr"]),
        shape=tuple(d["window_shape"]),
    )
    compare("W column operator", abs(W - old).max(), 0, 1e-12)
    allz = [state(250, t) for t in range(10, 211)]
    z = allz[60]
    compare("N per m3", z.N, 5.446747e24, 5e19)
    compare("number share", z.fr, 0.0406502, 4e-7)
    compare("response share", z.rr, 0.9255785, 5e-6)
    compare("edges", abs(d["edges"] - z.edges).max(), 0, 1e-13)
    compare(
        "max mode fraction error",
        np.max(abs(np.array([z.D / z.D.sum() for z in allz]) - d["dos"])),
        0,
        1e-10,
    )
    compare(
        "max relative count error",
        np.max(abs(counts.sum(1) / np.array([z.N for z in allz]) - 1)),
        0,
        1e-10,
    )
    pm = np.stack([z.p for z in allz])
    compare("max mass error", np.max(abs(pm - mass)), 0, 1e-10)
    compare("mask disagreements", np.sum((pm >= 1e-13) != (mass >= 1e-13)), 0, 0)
    compare("maxon ±0.15 per million", z.maxon[1] * 1e6, 6, 0.1)
    low = np.stack([z.lo / z.lo.sum() for z in allz])
    methods = ["bspline", "chebyshev", "rbf"]
    saved = [np.load(archive(k) / "paths" / f"w00625_zero_{k}.npz") for k in methods]
    common = np.logical_and.reduce([s["available"] for s in saved])
    compare("common count", common.sum(), 192, 0)
    terms = pd.read_csv(UP / "occupation_combined_term_report/temperature_terms.csv")
    beta = {}
    curves = []
    matrices = {}
    coeff = []
    for k, s, n, pk in zip(methods, saved, [198, 200, 193], [0.70, 0.68, 0.71]):
        lib = Library.legacy(k)
        ok = s["available"]
        B = s["beta"]
        beta[k] = B
        compare(k + " available", ok.sum(), n, 0)
        compare(
            k + " maximum",
            d["Ts"][np.nanargmax(np.where(common, s["entropy"], np.nan))],
            pk,
            1e-10,
        )
        rec = s["forward"]
        q0 = s["quality"]
        tdata = terms[terms.method == k]
        P = np.array([lib.phi(y).sum(0) for y in p])
        H = np.array([lib.phi(y).sum(0) for y in low])
        Y = np.array(
            [lib.phi(y).sum(0) if on else np.full(7, np.nan) for y, on in zip(rec, ok)]
        )
        target = B @ P.T
        replayed = B @ Y.T
        rem = B @ H.T
        matrices[k + "_p"] = target
        matrices[k + "_r"] = replayed
        matrices[k + "_low"] = rem
        compare(
            k + " score error",
            np.nanmax(abs(replayed.diagonal() - s["entropy"])),
            0,
            1e-9,
        )
        compare(k + " slope error", np.nanmax(abs(B @ lib.scale - 1)), 0, 1e-7)
        K = -lib.phi(lib.sample(4097), 2)
        mins = np.min(K @ B.T, axis=0)
        for j, t in enumerate(range(10, 211)):
            row = dict(
                method=k,
                t=t,
                T=t / 100,
                available=ok[j],
                common=common[j],
                score=s["entropy"][j],
                target=target[j, j],
                low=rem[j, j],
                fixed50=target[40, j],
                fixed70=target[60, j],
                fixed100=target[90, j],
                baseline=s["baseline_entropy"][j],
            )
            if ok[j]:
                q = quality(p[j], rec[j], e, W) * 100
                row.update(
                    tv_pct=q[0],
                    saved_tv=q0[j, 0],
                    window_pct=q[1],
                    quality_diff=max(abs(q - q0[j])),
                    min_curvature=mins[j],
                    scale=lib.scale @ B[j],
                    cap_excess=max(q - s["caps"][j]),
                )
                v = tdata[np.isclose(tdata.T_K, t / 100)]
                assert len(v) == 7 and np.allclose(v.beta, B[j], atol=1e-12)
                for l in [3, 5]:
                    other = 5 if l == 3 else 3
                    coeff.append(
                        dict(
                            method=k,
                            t=t,
                            term=l,
                            beta=B[j, l],
                            contribution=B[j, l] * Y[j, l],
                            rotated=(B[j, l] + B[j, other])
                            * (Y[j, l] + Y[j, other])
                            / 2
                            if l == 3
                            else (B[j, l] - B[j, other]) * (Y[j, l] - Y[j, other]) / 2,
                        )
                    )
            curves.append(row)
        compare(
            k + " six quality errors pct",
            max(
                x["quality_diff"] for x in curves if x["method"] == k and x["available"]
            ),
            0,
            1e-6,
        )
        print(
            k,
            np.nanmin(mins),
            np.nanmax(rem.diagonal()) / np.nanmax(target.diagonal()),
            d["Ts"][np.nanargmax(rem.diagonal())],
        )
    share = saved[1]["available"] & saved[2]["available"]
    for j, expected in [(3, 0.69), (5, 0.66)]:
        compare(
            f"Spearman term {j}",
            spearmanr(beta["rbf"][share, j], beta["chebyshev"][share, j]).statistic,
            expected,
            0.01,
        )
    for name, col in zip(["F7", "log", "F5"], [11, 12, 13]):
        tv = []
        for z in allz:
            r, _ = baseline(z, name, support="legacy" if name != "F5" else "physical")
            tv.append(50 * abs(r - z.p).sum())
        compare(
            name + " common mean TV %",
            np.mean(np.array(tv)[common]),
            a.iloc[:201, col].to_numpy()[common].mean(),
            0.0001,
        )
    np.savez_compressed("runs/reference/cross.npz", **matrices)
    write(RES / "legacy.csv", curves)
    write(RES / "terms.csv", coeff)
    write(RES / "replication.csv", rows)
    print(pd.DataFrame(rows).to_string(index=False))
