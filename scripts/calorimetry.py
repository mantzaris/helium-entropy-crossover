"""Exploratory comparison to the indexed equation in Greywall's correction.
Comparison is to a fit to measured data, never point measurements or a fitted target.
"""

import numpy as np, pandas as pd
from helium_entropy.sources import PUBLIC, RES, DEV, TEMPS, write, curve
from helium_entropy.physics import KB, HB, integrate, split
from helium_entropy.external import svp


def volume(p):
    return np.polynomial.polynomial.polyval(
        p, [27.5780, -0.330592, 0.0135220, -5.33308e-4, 1.34656e-5, -1.48379e-7]
    )


def cv(V, T):
    # PRB 21,1329, units mJ/(mol K), V in cm^3/mol, T in K.
    a = 1084.9 - 96.573 * V + 2.1847 * V**2
    c = -1476.9 + 125.44 * V - 2.6693 * V**2
    e = 2427.4 - 204.98 * V + 4.3495 * V**2
    f = -31960 + 3365.4 * V
    x = (-18.077 + 1.7370 * V - 0.027790 * V**2) / T
    return (
        a * T**3
        + c * T**5
        + e * T**7
        + f * (x**1.5 + x**0.5 + 0.75 * x ** (-0.5)) * np.exp(-x)
    ) / 1000


def run():
    rows = []
    for P in (0,) + DEV:
        q, e = svp() if P == 0 else curve(P, 35)
        cut = 1.103 if P == 0 else q[split(q, e)[0]]
        V = volume(P / 100 * 1.01325)
        for t in range(35, 86):
            pred = integrate(q, e, t / 100, cut, direct=True, order=32).cv * V * 1e-6
            target = cv(V, t / 100)
            rows.append(
                dict(
                    P=P,
                    source="SVP" if P == 0 else "processed, frozen at 0.35 K",
                    t=t,
                    V=V,
                    predicted=pred,
                    fit=target,
                    relative=pred / target - 1,
                    path_minus=pred / cv(V, t / 100 - 0.003) - 1,
                    path_plus=pred / cv(V, t / 100 + 0.003) - 1,
                )
            )
    write(RES / "calorimetry.csv", rows)
    data = (PUBLIC / "2020-Dispersion-paper-v6d.tex").read_text()
    section = data.split("P     & n          & Neutron")[1].split("\\end{tabular}")[0]
    measurements = []
    for line in section.splitlines()[2:9]:
        p, n, v, sd, c, s, vm, thermal = [
            float(x) for x in line.split("\\\\")[0].split("&")
        ]
        vol = 6.02214076e23 / (n * 1e24)
        sound = (
            2 * np.pi**2 / 15 * KB**4 / HB**3 * vol * 1e-6 / (cv(vol, 1e-4) / 1e-12)
        ) ** (1 / 3)
        measurements.append(
            dict(
                bar=p,
                volume=vol,
                V_fit=volume(p),
                estimated=sound,
                vs_ultrasound=sound - c,
                vs_tabulated_Cv=sound - thermal,
                neutron_offset=v - c,
                neutron_sd=sd,
                calorimetric_offset=thermal - c,
            )
        )
    assert len(measurements) == 7
    write(RES / "sound.csv", measurements)
    d = pd.DataFrame(rows)
    print(d.groupby("P").relative.agg(["min", "median", "max"]))
    print(d[(d.P == 0) & (d.t == 70)].to_string(index=False))
    print(pd.DataFrame(measurements).round(4))


if __name__ == "__main__":
    run()
