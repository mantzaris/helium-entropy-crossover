"""Split by PRESSURE only. Reconstruct before inspecting held-out errors."""

from pathlib import Path
from fractions import Fraction as F
import numpy as np, pandas as pd, mpmath as mp, hashlib, sys
from scipy.special import logsumexp, xlogy
from math import inf

base = Path("studies/phase9/physica_a/results")


def ramp_test():
    w = [8, 8, 1, 1, 1, 1]
    c = [8, 6, 6, 0, 0, 0]
    assert sum(w) == sum(c) == 20 and max(w) == max(c)
    # Slopes of Delta E[(z+log p)+] after successive surprisal knots.
    slopes = [
        F(sum(i for i in w if i >= k) - sum(i for i in c if i >= k), 20)
        for k in (8, 6, 1)
    ]
    assert slopes == [F(2, 5), -F(1, 5), 0]
    assert F(10, 3) * F(4, 3) ** 2 == F(160, 27) < 20 and 8**2 < 6**3
    assert F(sum(i**3 - j**3 for i, j in zip(w, c)), 8000) == F("0.0105")


def audit(x, leaves, sw):
    assert x.dtype == np.float64 and x.shape == (86, 1930)
    assert np.isfinite(x).all() and (x >= 0).all()
    assert np.max(abs(x.sum(1) - 1)) < 2e-14
    # byte-exact dyadic normalization via a common power of two
    masses = []
    for row in x:
        vals = [float(a).as_integer_ratio() for a in row if a > 0]
        scale = max(d for n, d in vals)
        ints = [n * (scale // d) for n, d in vals]
        masses.append(F(max(ints), sum(ints)))
    k = masses.index(min(masses))
    L = int(leaves.alpha_l.iloc[-1])
    assert leaves.alpha_l.iloc[0] == 1 and leaves.alpha_r.iloc[-1] == inf
    assert (leaves.alpha_l < leaves.alpha_r).all()
    assert (leaves.alpha_l.values[1:] == leaves.alpha_r.values[:-1]).all()
    assert (leaves.left_cK.values[1:] == leaves.right_cK.values[:-1]).all()
    assert (leaves.left_cK >= leaves.right_cK).all() and k + 35 == leaves.right_cK.iloc[
        -1
    ]
    # Strict endpoint comparison by exact integer arithmetic after cancellation.
    m = masses[k]
    for j, q in enumerate(masses):
        if j != k:
            assert q > m
            # log(q/m) >= 2(q-m)/(q+m) and -log m < ceil log2(1/m)
            if 2 * L * (q - m) / (q + m) <= (m.denominator // m.numerator).bit_length():
                assert (q / m) ** L * m > 1
    b = leaves[leaves.left_cK != leaves.right_cK]
    assert len(b) == len(sw)
    for q, z in zip(b.itertuples(), sw.itertuples()):
        assert (
            q.alpha_l < z.alpha < q.alpha_r
            and q.left_cK == round(z.before * 100)
            and q.right_cK == round(z.after * 100)
        )
    return L, min(float(q / m - 1) for j, q in enumerate(masses) if j != k)


def scores(p, a):
    if a == inf:
        return -np.log(p.max(1))
    if a == 1:
        return -xlogy(p, p).sum(1)
    with np.errstate(divide="ignore"):
        return logsumexp(np.log(p) * a, axis=1) / (1 - a)


def switches(x, atm, series):
    mp.mp.dps = 55

    def probs(t):
        p = list(map(lambda z: mp.mpf(float(z)), x[round(t * 100) - 35]))
        S = mp.fsum(p)
        return [mp.log(i / S) for i in p if i]

    results = []
    for z in series.itertuples():
        left, right = map(probs, [z.before, z.after])

        def gap(a):
            return mp.fsum(mp.exp(a * b) for b in left) - mp.fsum(
                mp.exp(a * b) for b in right
            )

        a = mp.mpf(z.alpha)
        d = mp.mpf("1e-8")
        lo, hi = gap(a - d), gap(a + d)
        assert lo < 0 < hi
        results.append(
            dict(
                atm=atm,
                before=z.before,
                after=z.after,
                order=z.alpha,
                delta=str(d),
                below=str(lo),
                above=str(hi),
            )
        )
    return results


def inputs(out):
    ramp_test()
    cert = pd.read_csv(base / "certificate.csv")
    sw = pd.read_csv(base / "switches.csv")
    old = pd.read_csv(base / "forecast.csv")
    assert len(cert) == 1690 and len(sw) == 323
    rows = []
    manifest = []
    examples = []
    orders = np.r_[
        np.arange(8, 33) / 8, np.arange(9, 17) / 2, 10, 12, 16, 24, 32, 50, 100, inf
    ]
    for i, atm in enumerate(sorted(cert.atm.unique())):
        src = Path("runs/phase4/private") / f"p{round(atm * 100)}.npy"
        x = np.load(src, allow_pickle=False)[25:111]
        s = sw[sw.atm == atm]
        b = cert[cert.atm == atm]
        L, margin = audit(x, b, s)
        manifest.append(
            dict(
                atm=atm,
                path=str(src),
                sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
                slice_sha256=hashlib.sha256(x.tobytes()).hexdigest(),
                switches=len(s),
                cells=len(b),
                tail=L,
                relative_gap=margin,
            )
        )
        if i in [0, 3, 9, 15, 21]:
            examples += switches(x, atm, s.iloc[[0, -1]])
        p = x / x.sum(1)[:, None]
        k = 448
        u = p[45, :k]
        v = p[45, k:]
        w = p[:, k:].sum(1)[:, None]
        mix = np.hstack(((1 - w) * (u / u.sum()), w * (v / v.sum())))
        for a in orders:
            y = scores(p, a)
            t = scores(mix, a)
            ot = y.argmax() + 35
            mt = t.argmax() + 35
            assert np.sum(y == y.max()) == np.sum(t == t.max()) == 1
            if a == 1:
                assert ot == b.left_cK.iloc[0]
            if a == inf:
                assert ot == b.right_cK.iloc[-1]
            rows.append(
                dict(
                    atm=atm,
                    order=a,
                    truth=ot / 100,
                    forecast=mt / 100,
                    held=int(atm % 2 == 1),
                    epsilon=max(abs(y - t)),
                )
            )
    result = pd.DataFrame(rows)
    assert len(result) == 902
    for col in result:
        np.testing.assert_allclose(result[col], old[col], rtol=0, atol=1e-12)
    for n, x in [("inputs", manifest), ("switch_checks", examples), ("forecast", rows)]:
        pd.DataFrame(x).to_csv(out / (n + ".csv"), index=False)
    return result


def fit(frame, out):
    summary = []
    cases = []
    for split in ["odd", "block"]:
        for a, g in frame.groupby("order"):
            held = g.held == 1 if split == "odd" else g.atm.between(7, 13)
            t = g[~held].sort_values("atm")
            v = g[held]
            x = t.atm.values
            y = t.truth.values
            assert len(t) == (12 if split == "odd" else 15)
            xc = x - x.mean()
            slope = xc @ (y - y.mean()) / (xc @ xc)
            for r in v.itertuples():
                j = np.searchsorted(x, r.atm)
                assert 0 < j < len(x) and x[j - 1] < r.atm < x[j]
                l, h = round(x[j - 1] * 100), round(x[j] * 100)
                f = F(round(100 * r.atm) - l, h - l)
                exact = (1 - f) * round(100 * y[j - 1]) + f * round(100 * y[j])
                approx = np.interp(r.atm, x, y)
                assert abs(float(exact) / 100 - approx) < 1e-14
                pred = dict(
                    flat=0.80,
                    median=np.median(y),
                    bands=r.forecast,
                    ols=y.mean() + slope * (r.atm - x.mean()),
                    interp=float(exact) / 100,
                    binary=np.round(approx, 2),
                    grid=round(exact) / 100,
                )
                for m, p in pred.items():
                    cases.append(
                        dict(
                            split=split,
                            order=a,
                            atm=r.atm,
                            method=m,
                            truth=r.truth,
                            pred=p,
                            abs_mK=abs(1000 * (p - r.truth)),
                            left=l / 100,
                            right=h / 100,
                            interp_cK=str(exact),
                        )
                    )
    data = pd.DataFrame(cases)
    data.to_csv(out / "predictions.csv", index=False)
    for key in ["atm", "order"]:
        grp = (
            data.groupby(["split", key, "method"])
            .abs_mK.agg(["mean", "median", "max"])
            .reset_index()
        )
        grp.to_csv(out / f"by_{key}.csv", index=False)
    for split, g in data.groupby("split"):
        p = g.pivot_table(index="atm", columns="method", values="abs_mK")
        for m, d in g.groupby("method"):
            e = d.abs_mK
            assert len(e) == (410 if split == "odd" else 287)
            summary.append(
                dict(
                    split=split,
                    method=m,
                    N=len(d),
                    mean=e.mean(),
                    median=e.median(),
                    worst=e.max(),
                    beats_bands=sum(p[m] < p.bands - 1e-9),
                    ties_bands=sum(abs(p[m] - p.bands) < 1e-9),
                    best_including_ties=sum(p[m] < p.min(axis=1) + 1e-9),
                )
            )
    tab = pd.DataFrame(summary)
    tab.to_csv(out / "summary.csv", index=False)
    print(tab.to_string(index=False))


if __name__ == "__main__":
    out = Path(sys.argv[1]) / "results"
    out.mkdir(parents=True, exist_ok=False)
    fit(inputs(out), out)


def graphic(out):
    sys.path.insert(0, str(Path("studies/phase9/shared").resolve()))
    from plotting import plt, axes, line, label, colors, save
    from matplotlib.collections import PolyCollection

    fig = plt.figure(figsize=(6.35, 5.05), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.2, 1])
    a, b, c = [fig.add_subplot(slot) for slot in (gs[0, 0], gs[0, 1], gs[1, :])]
    boxes = []
    level = []
    for p, g in pd.read_csv(base / "switches.csv").groupby("atm"):
        x = np.r_[0, 1 - 1 / g.alpha, 1]
        for l, h, v in zip(x, x[1:], np.r_[g.before.iloc[0], g.after]):
            boxes.append(
                [(l, p - 0.215), (h, p - 0.215), (h, p + 0.215), (l, p + 0.215)]
            )
            level.append(v)
    art = PolyCollection(
        boxes, array=np.array(level), cmap="viridis", edgecolors="none"
    )
    a.grid(False)
    a.set_facecolor("#edeff0")
    a.add_collection(art)
    a.set(ylim=(-0.23, 20.35), yticks=[0.1, 2.5, 5, 8, 11, 14, 17, 20])
    label(a, "(a)  Winning temperature (K)", r"Order $\alpha$", "Pressure label (atm)")
    fig.colorbar(art, ax=a, location="bottom", aspect=28, shrink=0.95, pad=0.04)
    names = ["bands", "interp", "ols", "median", "flat"]
    keys = ["Two bands", "Interpolation", "Regression", "Median", "0.80 K"]
    for ax, col in [(b, "order"), (c, "atm")]:
        frame = pd.read_csv(out / f"by_{col}.csv").query("split=='odd'")
        for i, n in enumerate(names):
            d = frame[frame.method == n]
            labelx = 1 - 1 / d.order if col == "order" else d.atm
            line(
                ax,
                [1, 0, 2, 3, 4][i],
                labelx,
                d["mean"],
                keys[i],
                6 if col == "order" else 1,
            )
        ax.set_ylim(bottom=0)
    for ax in [a, b]:
        ax.set(
            xlim=(0, 1),
            xticks=[0, 1 / 3, 0.5, 0.8, 1],
            xticklabels=["1", "1.5", "2", "5", r"$\infty$"],
        )
    label(b, "(b)  Mean over ten pressures", r"Order $\alpha$", "Absolute error (mK)")
    label(
        c,
        "(c)  Mean over 41 orders",
        "Held pressure label (atm)",
        "Absolute error (mK)",
    )
    c.set_xticks(range(1, 20, 2))
    c.legend(
        loc="upper center",
        ncol=5,
        columnspacing=1,
        fontsize=7.5,
        bbox_to_anchor=(0.5, -0.28),
    )
    save(fig, out.parent / "figures", "pressure")


if __name__ == "__main__":
    graphic(out)
