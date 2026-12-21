"""Exact noise-versus-mesh examples without allocating all N sites."""

from inverse_baseline import F, csv


def extremal(j):
    # R = 1. d is the difference of two compatible slopes.
    delta = F(1, 2**j)
    h = delta**2
    b = F(1, 2) + h
    points = [
        (F(0), delta),
        (h, delta),
        (h + 2 * delta, -delta),
        (b, -delta),
        (b + 2 * delta, delta),
        (F(1), delta),
    ]

    def I(t):
        val = F(0)
        for (x, y), (z, r) in zip(points, points[1:]):
            assert z > x and abs((r - y) / (z - x)) <= 1
            u = max(F(0), min(z, t) - x)
            val += y * u + (r - y) * u * u / (2 * (z - x))
        return val

    assert I(1) == 0 and points[0][1] == points[-1][1]
    assert I(h) == delta * h
    size = I(h) / h - 2 * I(F(1, 2))
    assert size == 2 * delta - 4 * delta * h - 4 * delta**2
    return points, size


def noisy(out):
    rows = []
    trace = []
    for j in range(3, 13):
        d = F(1, 2**j)
        pts, z = extremal(j)
        h = d * d
        b = 2 * d + h / 2
        rows.append(
            dict(
                j=j,
                N=int(1 / h),
                delta=float(d),
                eps=float(d / 2),
                h=float(h),
                size=float(z),
                exact=str(z),
                bound=float(b),
                ratio=float(z / (d / 2)),
                mesh_ratio=float(F(1, 2) * (1 - 2 * h)),
            )
        )
        for x, y in pts:
            trace.append(dict(j=j, x=float(x), slope_difference=float(y)))
    csv(out / "noise_mesh.csv", rows)
    csv(out / "slope_trace.csv", trace)
    return ["noise_mesh.csv", "slope_trace.csv"]
