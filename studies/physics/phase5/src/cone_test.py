"""A calorimetry-only compatibility test, valid for every positive static spectrum."""

from lab import *
from fractions import Fraction


def defect(t, Y, U, adjust):
    # End temperatures enclose the interior point in inverse temperature.
    i, j, k = np.where(
        (t[:, None, None] < t[None, :, None]) & (t[None, :, None] < t[None, None, :])
    )
    b = 1 / t
    a = (b[j] - b[k]) / (b[i] - b[k])

    def maxima(m):
        lo = np.log((Y - m * U - adjust) / b**2)
        hi = np.log((Y + m * U - adjust) / b**2)
        d = lo[j] - a * hi[i] - (1 - a) * hi[k]
        v = d.argmax()
        return d[v], (i[v], j[v], k[v]), a[v], (d > 0).sum()

    m = brentq(lambda m: maxima(m)[0], 0, 8, xtol=2e-14)
    z, ix, r, n = maxima(m)
    d, _, _, n = maxima(1.0)
    return dict(
        min_scale=m,
        first=int(ix[0]),
        middle=int(ix[1]),
        last=int(ix[2]),
        first_K=t[ix[0]],
        middle_K=t[ix[1]],
        last_K=t[ix[2]],
        weight=r,
        log_defect_at_one=d,
        failures_at_one=n,
        triples=len(i),
    )


def triple(t, u, w, h):
    b = 1 / t
    a = (b[1] - b[2]) / (b[0] - b[2])

    def f(lam):
        x = (u + np.array([1, -1, 1]) * lam * w - h) * t**2
        return np.log(x[1]) - a * np.log(x[0]) - (1 - a) * np.log(x[2])

    return brentq(f, -0.5, 5), f(1.0)


def rational(t, u, w):
    # Linear (convex) chord, adverse independent residual allowances, no logs.
    # The three input temperatures are exact table decimals. Convert those
    # decimals to fractions using the printed, rather than binary, precision.
    b = [Fraction(1) / Fraction("%.9f" % v) for v in t]
    r = (b[1] - b[2]) / (b[0] - b[2])
    v = [Fraction("%.9f" % y) / x**2 for x, y in zip(b, u)]
    c = r * v[0] + (1 - r) * v[2]
    # Worst-case path correction in [0,0.1%] on the middle reading only.
    lam = (v[1] * Fraction(999, 1000) - c) / (
        v[1] * Fraction(2, 100) + c * Fraction(1, 100)
    )
    assert lam > Fraction(123, 100)
    return dict(
        lower_numerator=lam.numerator,
        lower_denominator=lam.denominator,
        lower=float(lam),
        middle_path_fraction=0.001,
        weight_numerator=r.numerator,
        weight_denominator=r.denominator,
    )


def run():
    t, u, w, g = adopted()
    h = saturation(t)
    rows = []
    for variant, b in [("fixed", 0.0), ("common", 0.0025)]:
        for adjust in [0.0, 1.0, 2.0]:
            for shift in [0.0] if b == 0 else [-b, 0.0, b]:
                for a in CFG["stress_T_mK"]:
                    d = defect(t + a * 0.001, u * (1 + shift), u * (w - b), adjust * h)
                    rows.append(
                        dict(
                            model=variant,
                            correction=adjust,
                            gain=shift,
                            temperature_mK=a,
                            **d,
                        )
                    )
    z = save("chord_test", rows)
    base = z.query('model=="fixed" and temperature_mK==0 and correction==1').iloc[0]
    ids = np.array([base["first"], base.middle, base["last"]], int)
    t, u, w, h, g = [x[ids] for x in (t, u, w, h, g)]
    assert g.tolist() == [2, 3, 2]
    a = rational(t, u, w)
    a["ids_zero_based"] = ids.tolist()

    # Smallest opposite series-specific temperature shifts that remove
    # this one necessary obstruction. Other triples still need testing.
    def f(x):
        return triple(t + np.array([-1.0, 1.0, -1.0]) * x * 0.001, u, w * u, h)

    a["differential_threshold_mK"] = brentq(lambda x: f(x)[1], 0, 3)
    a["relative_threshold_mK"] = 2 * a["differential_threshold_mK"]
    for x in [0, 0.5, 1, 2, 3]:
        a["opposite_" + str(x)] = f(x)[0]
    dump("rational_test", a)
    print(
        z.query("correction==1 and gain<=0 and temperature_mK==0").to_string(
            index=False
        )
    )
    print(a)


if __name__ == "__main__":
    run()
