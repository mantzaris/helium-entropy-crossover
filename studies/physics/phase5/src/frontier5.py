"""Amplitude scan, achieved joint frontiers and a differential probe."""

from probe5 import probes, worst
from robust5 import *
import spectral


@lru_cache(None)
def amplitude(tag, a):
    q = data()[0]
    e = classes()[tag][0]
    return tuple(compensated(q, e, v * a)[0] for v in (1, -1))


def budget(tag, a):
    p, m = amplitude(tag, a)
    c = heat(data()[0], p, TS, 6) / heat(data()[0], m, TS, 6)
    return 1e6 * np.expm1(max(abs(np.log(c))))


@lru_cache(None)
def sharp(tag, a):
    q = data()[0]
    p, m = amplitude(tag, a)
    return 1e3 * (crossing(q, p)["root"] - crossing(q, m)["root"])


def one(arg):
    tag, a, origin = arg
    q, e, x, y, s = data()
    p, m = amplitude(tag, a)
    r = pair_loss(q, p, m)
    f = pair_loss(q, p, m, "fixed")
    row = dict(
        family=tag,
        amp=a,
        origin=origin,
        D=np.linalg.norm(np.interp(x, q, p - m) / s / MU),
        E=r["E"],
        C=r["C"],
        fixed_E=f["E"],
        fixed_C=f["C"],
        ppm=budget(tag, a),
    )
    for k in SIG:
        z = [root(q, v, k, n=9)["root"] for v in (p, m)]
        row["d" + str(k)] = (z[0] - z[1]) * 1e3
    row["R"] = margin(row["d0"], row["d50"])
    return row


def thresholds(tag):
    items = []
    for goal in [1, 5, 10, 20]:
        if sharp(tag, 0.65) >= goal:
            a = brentq(lambda a: sharp(tag, a) - goal, 0, 0.65, xtol=1e-10)
            items.append((tag, a, "sharp_" + str(goal)))
    for lim in [1, 10, 100]:
        a = 0.65
        if budget(tag, 0.65) > lim:
            a = brentq(lambda a: budget(tag, a) - lim * 0.99998, 0, 0.65, xtol=1e-11)
        items.append((tag, a, "mesh_" + str(lim)))
    return items


def achievements():
    # Pool *achieved* chordal examples under the common two-calibration scenario.
    # Include the enumerated dictionary and successful continuous optimizations.
    src = []
    for label in ["native", "smooth"]:
        p = pd.read_csv(WORK / ("pairs_" + label + ".csv"))
        p["category"] = "catalogue"
        p["key"] = p.index.astype(str)
        src.append(p)
    p = pd.read_csv(WORK / "amplitudes.csv")
    p["category"] = "compensated"
    p["key"] = p.index.astype(str)
    src.append(p)
    p = pd.read_csv(WORK / "continuous_verified.csv")
    p = p[p.valid].copy()
    p["category"] = "continuous"
    p["key"] = p.id.astype(str)
    src.append(p)
    for label in ["benchmark", "selected"]:
        p = (
            pd.read_csv(WORK / (label + "_calibration.csv"))
            .query("model=='common'")
            .copy()
        )
        p = p.merge(pd.read_csv(WORK / "shifts.csv"), on="pair")
        p["category"] = label
        p["key"] = p.pair
        p["family"] = p.pair.map({k: cl for k, (_, _, cl) in examples().items()})
        p["ppm"] = p.symmetric_ppm
        src.append(p)
    f = pd.concat(src, ignore_index=True)[
        ["family", "category", "key", "E", "C", "ppm", "d0", "d5", "d20", "d50", "R"]
    ]
    records = []
    for family in ["native", "smooth", "shell", "all"]:
        candidates = f if family == "all" else f[f.family == family]
        for cap in [1, 10, 100, np.inf]:
            for target in ["1", "5", "10", "20", "R"]:
                hit = (
                    candidates.R > 0.01
                    if target == "R"
                    else abs(candidates.d0) >= float(target) + 1e-6
                )
                valid = candidates[(candidates.ppm <= cap) & hit].sort_values(
                    ["E", "C"]
                )
                flags = dict(pool=family, limit=cap, target=target, trials=len(valid))
                if valid.empty:
                    records.append(flags)
                    continue
                v = valid.C.cummin().shift(fill_value=np.inf)
                for rec in valid[valid.C < v].to_dict("records"):
                    records.append(dict(**flags, **rec))
    save("achieved_frontier", records)


def contrast_design():
    q = data()[0]
    A = catalogue()[0]
    keep = np.unique(A, axis=0, return_index=True)[1]
    grid = np.arange(0.002, 0.122, 0.002)
    out = []
    for label in ["native", "smooth"]:
        e, B = classes()[label]
        p = pd.read_csv(WORK / ("pairs_" + label + ".csv"))
        p = p[p.left.isin(keep) & p.right.isin(keep)]
        for tol in (1, 10, 100):
            f = p[p.ppm <= tol]
            diff = A[f.left] - A[f.right]
            for width in CFG["blur_q_Ainv"]:
                center = 1.918
                k = np.r_[center, center - grid, center + grid]
                P = probes(q, B, k, width) * 1e3
                contrast = (P[1 : 1 + len(grid)] + P[1 + len(grid) :]) / 2 - P[0]
                D = diff @ contrast.T
                for cut in CFG["probes_mK"]:
                    for obj, val in [
                        ("sharp", abs(f.d0.values)),
                        ("50", abs(f.d50.values)),
                        ("R", np.maximum(f.R.values, 0)),
                    ]:
                        w = worst(D, val, cut)
                        i = int(np.argmin(w))
                        out.append(
                            dict(
                                family=label,
                                ppm=tol,
                                rms_q=width,
                                quantity=obj,
                                threshold=cut,
                                offset=grid[i],
                                ties=int(np.sum(w == w[i])),
                                before=max(val),
                                after=w[i],
                            )
                        )
    save("contrast_design", out)


def main():
    jobs = [
        (t, float(a), "grid")
        for t in ["native", "smooth"]
        for a in np.linspace(0, 0.65, 66)
    ]
    with Pool(int(os.getenv("P5_WORKERS", "3"))) as pool:
        for cases in pool.map(thresholds, ["native", "smooth"]):
            jobs += cases
        rows = []
        for k, v in enumerate(pool.imap(one, jobs)):
            rows.append(v)
            if (k + 1) % 30 == 0:
                print(k + 1, len(jobs), flush=True)
    a = save("amplitudes", rows)
    print(
        a[a.origin != "grid"][["family", "origin", "amp", "d0", "d50", "ppm"]]
        .round(6)
        .to_string(index=False)
    )
    achievements()
    contrast_design()


if __name__ == "__main__":
    main()
