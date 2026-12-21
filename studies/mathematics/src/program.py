from supplement import *
from derivative_noise import noisy, extremal

forecast = None
steps = [
    (tag, fn, "synthetic")
    for tag, fn in [
        ("sharp", envelope),
        ("design", probes),
        ("small", small),
        ("paths", paths),
        ("reserved", reserve),
        ("rescue", rescue),
        ("extra", extra),
        ("derivative", noisy),
    ]
] + [("helium", helium, "viewer")]
tag = "MATH"


def verify(r):
    D = lambda n: pd.read_csv(r / (n + ".csv"))
    for n, count in [
        ("small", 120),
        ("contrasts", 840),
        ("winners", 480),
        ("impossible", 20),
        ("paths", 360),
        ("counts", 300),
        ("reserved", 30),
        ("retry", 120),
        ("helium", 124),
    ]:
        assert len(D(n)) == count, n
    assert all(
        str(extremal(j)[1]) == v
        for j, v in zip(range(3, 13), D("noise_mesh").exact, strict=True)
    )
    a = D("retry")
    assert (
        a.upper.notna().all()
        and a.violation.max() < 1e-8
        and a.gap.abs().max() < 1e-7
        and (a.truth <= a.upper + 1e-8).all()
    )
    v = D("contrasts")
    assert ((v.low <= v.true + 1e-10) & (v.true <= v.high + 1e-10)).all()
    assert D("small").fit_error.max() < 1e-8 and D("helium").epsilon.min() > 1e-5
    assert (D("paths").dual_gap.abs() < 1e-7).all() and D("orders").possible.sum() == 4
    assert D("faces").residual.max() < 1e-8 and D("faces").zeros.sum() > 0
    assert D("cone").gap.abs().max() < 1e-7
    assert protected()[1] == "-83/13824" and latent(F(0))[1] == F(1, 160)
    print(
        "Verified rational dual support, margins, 360 planted paths, 300 count experiments and 124 archive diagnostics."
    )


def macros(r):
    D = lambda n: pd.read_csv(r / (n + ".csv"))
    a = D("audit").iloc[0]
    c = D("counts")
    p = D("paths")
    s = D("small")
    u = D("retry")
    e = D("helium")
    z = D("small_cone")
    values = dict(
        nPair=len(D("contrasts")),
        nJoint=len(D("winners")),
        nUnique=sum(p.winners == 1),
        nSmall=sum(s.winners == 1),
        nFail=z.lower.isna().sum(),
        nWeak=sum(u.status == "AlmostSolved"),
        nFace=sum(D("faces").zeros > 0),
        faceCount=D("faces").zeros.sum(),
        rawLoss=f"{100 * abs(a.change):.2f}",
        tailPart=f"{100 * a.tail_share:.2f}",
        minTv=f"{100 * a.elementary_TV:.5f}",
        epsMin=f"{e.epsilon.min() * 1e3:.3f}",
        epsMax=f"{e.epsilon.max() * 1e3:.3f}",
        fitMax=f"{s.fit_error.max() * 1e15:.2f}",
        maxGap=f"{u.gap.abs().max() * 1e10:.3f}",
        maxRes=f"{u.violation.max() * 1e14:.3f}",
    )
    values["countRows"] = "".join(
        f"{k:,} & {len(g)} & {g.hit.sum()} & {g.min_eps.mean():.6f} & {g.tight_eps.mean():.6f} & {g.broad_eps.mean():.6f} "
        + r"\\ "
        for k, g in c.groupby("N")
    )
    values["pathRows"] = "".join(
        f"{n} & {len(g)} & {g.forced.mean() * 100:.2f} & {g.width.mean() * 1e6:.4f} & {(g.winners == 1).sum()} & {g.rank_outer.mean():.3f} "
        + r"\\ "
        for n, g in p.groupby("n")
    )
    values["archiveRows"] = "".join(
        f"{t / 100:.2f} & {g.bins.iloc[0]} & {g.zero.max()} & {g.iloc[0].epsilon * 1e3:.4f} & {g.iloc[1].epsilon * 1e3:.4f} & {g.moment.max():.2e} "
        + r"\\ "
        for t, g in e.query("t in [50,63,70,90,110]").groupby("t")
    )
    return values
