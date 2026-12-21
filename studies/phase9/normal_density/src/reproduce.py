from shell import *
import pandas as pd
import sys


def replay(out):
    f = field()
    print("Endpoint energies", f(cfg["segment"]))
    rows = []
    for n in (8, 16):
        ref = integrate(Map(f, 0), n)
        for s in cfg["s"]:
            m = Map(f, s)
            z = integrate(m, n)
            alt = integrate(m, 24, True)
            for t, (c, r), (d, v), (h, w) in zip(T, ref, z, alt):
                rows.append(
                    dict(
                        n=n,
                        s=s,
                        T=t,
                        Cv_J_m3K=c,
                        rho_kg_m3=r,
                        alt_Cv=d,
                        alt_rho=v,
                        rel_heat=d / c - 1,
                        ppm=1e6 * (v / r - 1),
                        coord_heat=d / h - 1,
                        coord_rho=v / w - 1,
                        margin=m.margin(),
                    )
                )
    df = pd.DataFrame(rows)
    df.to_csv(out / "replay.csv", index=False)
    print(df[df.n == 16].iloc[:, [1, 2, 3, 4, 7, 8, 11]].to_string(index=False))
    assert df[["rel_heat", "coord_heat", "coord_rho"]].abs().max().max() < 1e-9
    np.testing.assert_allclose(
        df.ppm,
        [
            0.0235,
            7.20376,
            23.95316,
            30.72465,
            31.15215,
            30.57955,
            0.23497,
            72.02608,
            239.49286,
            307.1966,
            311.47072,
            305.74561,
        ]
        * 2,
        atol=1e-5,
        rtol=0,
    )


if __name__ == "__main__":
    replay(Path(sys.argv[1]))
