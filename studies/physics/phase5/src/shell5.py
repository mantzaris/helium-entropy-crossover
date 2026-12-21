"""A stringent roton shape stress, diagnostics for the scalar effective mass."""

from fit5 import *

LIMIT = 2 * MCOEF * (1 / 0.141 - 1 / 0.143)


def shell_raw(q):
    d = q - 1.918
    v = MCOEF / 0.141 * d * d / 0.06
    w = 1 - mix(abs(d), 0.12, 0.19)
    return np.stack(
        [
            0.06 * v**power * np.exp(-v / a) * w
            for power, a in [
                (1, 0.25),
                (1, 0.5),
                (1, 1),
                (1, 2),
                (1, 5),
                (1, 12),
                (2, 0.25),
                (2, 0.75),
                (2, 2),
                (2, 6),
                (3, 1),
            ]
        ],
        axis=1,
    )


def shell(q, e):
    B = shell_raw(q)
    grid = np.linspace(1.7, 2.14, 22001)
    dense = shell_raw(grid)
    ratio = np.max(abs(np.diff(dense, 2, axis=0)), axis=0) / (0.00002**2 * LIMIT * 0.95)
    keep = np.diff(e) != 0
    v = np.max(abs(np.diff(B, axis=0)[keep] / np.diff(e)[keep, None]), axis=0) / 0.70
    return B / np.maximum.reduce([ratio, v, np.max(abs(B), axis=0) / 0.009])


@lru_cache(None)
def classes():
    d = families()
    q = data()[0]
    z = d["smooth"][0]
    d["shell"] = (z, shell(q, z))
    return d


def curvature(q, e, b):
    k = abs(q - 1.918) <= 0.2 + 1e-10
    return np.max(abs(np.diff((e - b)[k], 2))) / 0.002**2 / LIMIT


def measure(x, y):
    res = {}
    for label, l, h, p in [
        ("025", 0.025, 0.025, 2),
        ("05", 0.05, 0.05, 2),
        ("10", 0.10, 0.10, 2),
        ("core", 0.10, 0.10, 4),
        ("broad", 0.2, 0.3, 4),
    ]:
        sel = (x >= 1.918 - l - 1e-10) & (x <= 1.918 + h + 1e-10)
        a = x[sel] - 1.918
        f = np.poly1d(np.polyfit(a, y[sel], p))
        r = min(
            (
                v.real
                for v in f.deriv().r
                if abs(v.imag) < 1e-8 and f.deriv(2)(v.real) > 0
            ),
            key=abs,
            default=np.nan,
        )
        res["m" + label] = 2 * MCOEF / f.deriv(2)(r)
        res["k" + label] = r + 1.918
        res["gap" + label] = f(r) / MU
        res["rms" + label] = np.mean(((f(a) - y[sel]) / MU) ** 2) ** 0.5
    return res


def main():
    q, e, x, y, s = data()
    z, B = classes()["shell"]
    record = []
    coeff = {}
    for mode in ["common", "fixed"]:
        for target in ["E", "C", "both"]:
            item, a = no_root_fit(q, z, B, mode, target)
            record.append(item)
            coeff[mode + "_" + target] = a.tolist()
    print(save("shell_fit", record)[["mode", "objective", "E", "C"]])
    dump("shell_fit_parameters", coeff)
    # Support certificates for the whole norm ball, using monotonic f(x).
    bounds = []
    t, u, w, g = adopted()
    for name, (z, B) in classes().items():
        v = abs(B).max(1)
        cmin = (heat(q, z + v, t) + saturation(t)) / u - 1
        cmax = (heat(q, z - v, t) + saturation(t)) / u - 1
        d = abs(z[np.searchsorted(q, x)] / MU - y) - v[np.searchsorted(q, x)] / MU
        for mode, b, h in [("fixed", 0, 0), ("common", 0.5, 0.0025)]:
            E = (d - b) / (s - b)
            C = (np.maximum(cmin, -cmax) - h) / (w - h)
            bounds.append(
                dict(
                    family=name,
                    mode=mode,
                    E_floor=E.max(),
                    q=x[E.argmax()],
                    C_floor=C.max(),
                    temperature=t[C.argmax()],
                )
            )
    print(save("family_obstructions", bounds))


if __name__ == "__main__":
    main()
