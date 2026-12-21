from bins import *
import pandas as pd
import sys
from helium_entropy.sources import curve
import sympy as sp


def native(out):
    rows = []
    slices = []
    saved = pd.read_csv("studies/physics/phase4/results/target_grid.csv")
    for P, g in saved.groupby("P"):
        p = np.load(f"runs/phase4/private/p{P}.npy", allow_pickle=False)[25:111]
        assert p.shape == (86, 1930) and p.min() >= 0
        np.testing.assert_allclose(p.sum(1), 1, atol=2e-14, rtol=0)
        f = np.stack([score(p, a) for a in orders], axis=1)
        diff = (
            f[:, np.isin(orders, [1, 2, np.inf])]
            - g.set_index("t")
            .loc[35:120, ["Shannon", "Renyi2", "minEntropy"]]
            .to_numpy()
        )
        assert np.abs(diff).max() < 2e-12
        for a, y in zip(orders, f.T):
            rows.append(dict(atm=P / 100, order=a, **peakinfo(temp, y)))
            if P == 250 and a in seven:
                slices.extend(
                    dict(T=t, order=a, loss=y.max() - v) for t, v in zip(temp, y)
                )
    df = pd.DataFrame(rows)
    assert len(rows) == 902 and df.ties.max() == 1 and df.boundary.max() == 0
    assert (df.groupby("atm").peak.diff() > 0).sum() == 0
    np.testing.assert_allclose(
        df[(df.atm == 2.5) & df.order.isin(seven)].peak,
        [0.94, 0.87, 0.80, 0.78, 0.77, 0.73, 0.70],
    )
    print(
        "Native",
        df.gap.min(),
        df.near.sum(),
        (df.maxima > 1).sum(),
        df.rival_gap.min(),
        flush=True,
    )
    df.to_csv(out / "native.csv", index=False)
    pd.DataFrame(slices).to_csv(out / "loss.csv", index=False)


def resolution(out):
    saved = pd.read_csv("results/resolution.csv")
    t = np.arange(45, 106)
    rows = []
    for kind in ["linear", "quad", "pchip"]:
        scores = {}
        for j in t:
            q, e = curve(250, j)
            b = counts(radial(q, e, kind, 1 / 1024, 5), j / 100)
            for w in (1, 2, 4, 8, 16):
                for ph in range(4):
                    p = norm(group(b, 4 * w, ph))
                    scores.setdefault((w, ph), []).append([score(p, a) for a in seven])
        for (w, ph), ys in scores.items():
            match = saved[
                (saved.kind == kind) & (saved.width == w) & (saved.phase == ph)
            ].iloc[0]
            for a, k, v in zip(
                seven, ["H1", "H1_5", "H2", "H3", "H5", "H10", "Hinf"], np.array(ys).T
            ):
                rows.append(
                    dict(
                        kind=kind,
                        width=w / 256,
                        phase=ph,
                        order=a,
                        archive=match[k],
                        **peakinfo(t / 100, v),
                    )
                )
        print(kind, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "resolution.csv", index=False)
    assert len(df) == 420 and (df.archive == df.peak).all() and df.ties.max() == 1
    delta = df.peak.values.reshape(-1, 7)
    assert (np.diff(delta, axis=1) <= 0).all()
    np.testing.assert_allclose(
        np.quantile(delta[:, 0] - delta[:, -1], [0, 0.5, 1]), [0.13, 0.21, 0.27]
    )


def opposite(out):
    x = sp.Symbol("x")
    w = [(x + 1) * (x * x + 1), x * x + 1, 15]
    W = sum(w)
    S = sum(v**2 for v in w)
    D = sp.cancel(sp.diff(S / W**2, x) * W**3)
    assert sp.count_roots(D, 1, sp.oo) == 1 and D.subs(x, 2) < 0
    root = next(r for r in sp.nroots(D, n=36) if r.is_real and r > 1)
    text = f"D = {D}\nD(1+y) = {sp.expand(D.subs(x, x + 1))}\nx = {root}\nT2 = {1 / sp.log(root)}\nTinf = {sp.N(1 / sp.log(2), 30)}"
    print(text, flush=True)
    (out / "opposite.txt").write_text(text + "\n")


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(exist_ok=True, parents=True)
    opposite(out)
    native(out)
    resolution(out)
