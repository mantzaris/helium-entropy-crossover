"""Continuous checks of competing peaks and a direct Laplace integral in momentum."""

from windows6 import pairs, W, kernel
from b6source import read, save, OUT
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import ndtr
from math import exp, expm1, sqrt


def run():
    q, b, A, d = pairs()
    checks = []
    for r in read(OUT / "window_roots.csv"):
        if r["fine"] != "1" or r["kernel"] != "Laplace":
            continue
        y = b + A @ d["mixture"][int(r["side"] == "minus")]
        T = float(r["T"])

        def integ(c):
            left = c - W / 2
            right = c + W / 2
            s = 0.05 / sqrt(2)

            def sample(u):
                E = np.interp(u, q, y)
                if E < left:
                    k = 0.5 * exp((E - left) / s) * (-expm1(-W / s))
                elif E > right:
                    k = 0.5 * exp((right - E) / s) * (-expm1(-W / s))
                else:
                    k = 1 - 0.5 * (exp((left - E) / s) + exp((E - right) / s))
                return k * u * u / expm1(E / T) if u else 0.0

            pts = list(q[1:-1])
            for v in [left, right]:
                for i in np.flatnonzero((y[1:] - v) * (y[:-1] - v) < 0):
                    pts.append(
                        q[i] + (q[i + 1] - q[i]) * (v - y[i]) / (y[i + 1] - y[i])
                    )
            return quad(
                sample, 0, 3.6, points=pts, limit=3500, epsabs=1e-19, epsrel=2e-13
            )

        for k in ["low", "high"]:
            c = float(r[k + "_center"])
            g = float(r[k + "_mass"])
            val, err = integ(c)
            assert abs(val / g - 1) < 5e-12
            checks.append(
                dict(
                    side=r["side"],
                    band=k,
                    center=c,
                    recorded=g,
                    q_integral=val,
                    estimated_error=err,
                    relative=val / g - 1,
                )
            )
    assert len(checks) == 4
    save("cusp_check", checks)
    # Report numerator and denominator scales, adverse sign and branch outcomes.
    from fractions import Fraction as F
    import json

    p = json.loads((OUT / "certificate.json").read_text())
    assert F(p["adverse_rational"]) > F(1236, 1000)
    print("adverse bound", float(F(p["adverse_rational"])))
    for k, v in p["continuum"]["bounds"].items():
        print(k, float(F(v["numerator"])), float(F(v["denominator"])))
    print("cusp", max(abs(v["relative"]) for v in checks))


if __name__ == "__main__":
    run()
