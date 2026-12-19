"""Godfrin et al. v1 ancillaries. Never label calculated quantities measured."""

from .sources import *
from .physics import KB, integrate, params
from .mechanisms import predict, markers, describe
from .protocol import jsonfile, now

G = PUBLIC / "anc"


def svp():
    a = np.genfromtxt(
        G / "DispersionP0allRange.txt", encoding="latin1", skip_header=2, delimiter="\t"
    )
    assert a.shape[1] == 3 and np.sum(np.isnan(a[:, 0])) == 1
    q, y, _ = a[np.isfinite(a[:, 0])].T
    assert np.all(np.diff(q) > 0) and q[-1] == 3.6
    return q, y * (1.602176634e-22 / KB)


def issue():
    q, E = svp()
    f = RES / "external_forecasts.csv"
    out = []
    for k in (3, 10, 20, 38, 50):
        for w in (1, 2, 4, 8, 16):
            out.append(
                dict(
                    half_span_Ainv=0.002 * k,
                    neighbors=k,
                    width=w,
                    **predict(params(q, E, k), w, h=0.002),
                )
            )
    if not f.exists():
        write(f, out)
        jsonfile(
            RES / "external_receipt.json",
            dict(
                utc=now(),
                sha256=sha(f),
                primary=38,
                scope="SVP with 0.076 inverse angstrom half-span matched to reference. Narrow windows test curvature noise.",
            ),
        )
    print(pd.DataFrame(out).query("neighbors==38")[["width", "a", "gap", "dilute"]])


def run():
    assert (
        sha(RES / "external_forecasts.csv")
        == json.loads((RES / "external_receipt.json").read_text())["sha256"]
    )
    q, E = svp()
    # Site mask and pressure convention, without filling multibar detector gaps.
    mult = pd.read_csv(
        G / "DispersionAllPressures.txt",
        encoding="utf-16",
        sep="\t",
        skiprows=3,
        header=None,
        na_values=["--", "NAN"],
    )
    info = []
    for i, P in enumerate([0, 0.51, 1.02, 2.01, 5.01, 10.01, 24.08]):
        y = pd.to_numeric(mult[2 + 2 * i], errors="coerce")
        k = mult[1]
        mask = (k > 1.6) & (k < 2.4) & y.notna()
        info.append(
            dict(
                bar=P,
                atm=P / 1.01325,
                first=k[y.notna()].min(),
                last=k[y.notna()].max(),
                missing=y.isna().sum(),
                roton_gap_sampled_K=y[mask].min() * 1.602176634e-22 / KB,
                valid=mask.sum(),
            )
        )
    write(RES / "external_inventory.csv", info)
    cv = pd.read_csv(
        G / "Cv-and-Entropy.txt", sep="\t", skiprows=2, header=None, na_values=["--"]
    )
    num = pd.read_csv(
        G / "ExcitationsNumberDensity.txt", sep="\t", skiprows=1, header=None
    )
    assert len(cv.columns) == 7 and len(num.columns) == 4
    cv.index = np.rint(cv[0] * 100).astype(int)
    num.index = np.rint(num[0] * 100).astype(int)
    V = 27.5793e-6
    density = 0.021836e30
    obs = []
    res = []
    for end in [3.0, 3.6]:
        for w in (1, 2, 4, 8, 16):
            rows = []
            keep = q <= end
            for t in TEMPS:
                z = integrate(q[keep], E[keep], t / 100, 1.103, width=w)
                rows.append(dict(t=t, T=t / 100, **describe(z)))
                if end == 3.6 and w == 4:
                    row = dict(
                        t=t,
                        source="Godfrin SVP calculated",
                        Cv=z.cv * V,
                        entropy=z.s * V,
                        Cv_residual=z.cv * V - cv.at[t, 1],
                        Cv_uncertainty=cv.at[t, 2],
                        entropy_residual=z.s * V - cv.at[t, 6],
                        N=z.N / density,
                        Nlow=z.lo.sum() / density,
                        Nhigh=z.hi.sum() / density,
                        normal=z.rho,
                    )
                    if t in num.index:
                        for j, key in enumerate(["Nlow", "Nhigh", "N"], 1):
                            row[key + "_residual"] = row[key] - num.at[t, j]
                    obs.append(row)
            res.append(dict(end=end, width=w, **markers(pd.DataFrame(rows))))
    write(RES / "external_validation.csv", obs)
    write(RES / "external_switch.csv", res)
    print(pd.DataFrame(obs).query("t==70").T)
