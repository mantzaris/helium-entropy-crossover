"""Centered adjacent-moment construction and independent raw-coordinate readback."""

import csv
from argparse import ArgumentParser
from pathlib import Path

import mpmath as mp

WIDTHS = ("0.01", "0.002", "0.0001")
HERE = Path(__file__).resolve().parent


def solve(m, h):
    d = m - 1
    c = 1 - 2 * h
    # Taylor coefficients of (1+x)*sqrt(x)/2 in u, x = c + h*u.
    # h/c <= 1/98. Truncating after degree 64 gives < 1e-126 absolute error.
    q = mp.sqrt(c) / 2
    prev = mp.mpf(0)
    coeff = []
    for k in range(65):
        nxt = q * (mp.mpf(".5") - k) / (k + 1) * h / c
        coeff.append((1 + c) * q + h * prev)
        prev, q = q, nxt
    u = [-mp.cos(mp.pi * i / m) for i in range(1, m)]
    if d == 0:
        return [], 0
    for it in range(15):
        knots = [-mp.mpf(1), *u, mp.mpf(1)]
        signs = [(-1) ** (d - i) for i in range(m)]
        signed = []
        powers = knots[:]
        for k in range(d + len(coeff) - 1):
            signed.append(
                mp.fsum(s * (b - a) for s, a, b in zip(signs, powers, powers[1:]))
                / (k + 1)
            )
            powers = [a * b for a, b in zip(powers, knots)]
        y = mp.matrix([mp.fdot(coeff, signed[j : j + len(coeff)]) for j in range(d)])
        fac = [signs[i] * (1 + c + h * t) * mp.sqrt(c + h * t) for i, t in enumerate(u)]
        jac = mp.matrix([[fac[i] * t**j for i, t in enumerate(u)] for j in range(d)])
        step = mp.lu_solve(jac, y)
        u = [t - step[i] for i, t in enumerate(u)]
        assert all(a < b for a, b in zip([-1] + u, u + [1]))
        if max(map(abs, step)) < mp.mpf("1e-95"):
            return [c + h * t for t in u], it + 1
    raise ArithmeticError("centered iteration failed")


def readback(m, h, roots):
    knots = [1 - 3 * h, *roots, 1 - h]
    assert len(knots) == m + 1 and 0 < knots[0] < knots[-1] < 1
    gaps = [b - a for a, b in zip(knots, knots[1:])]
    assert min(gaps) > 0
    moments = []
    for j in range(m):
        v = [mp.sqrt(x) * x ** (j + 1) for x in knots]
        moments.append(
            mp.fsum(
                (-1) ** (m - i - 1) * (b - a) for i, (a, b) in enumerate(zip(v, v[1:]))
            )
            / (2 * j + 3)
        )
    delta = max(map(abs, moments))
    defect = max([abs(a + b) for a, b in zip(moments, moments[1:])] + [mp.mpf(0)])
    assert defect < mp.mpf("1e-60") * delta and moments[-1] > 0
    w = (knots[-1] ** mp.mpf("1.5") - knots[0] ** mp.mpf("1.5")) / 3
    ratio = w**m / (4 ** (m - 1) * delta)
    if m == 1:
        assert abs(ratio - 1) < mp.mpf("1e-140")
    else:
        assert 0 < ratio < 1
    return min(gaps), w, delta, ratio, defect / delta


def check(folder):
    with mp.workdps(180):
        rows = list(csv.DictReader((folder / "sharp.csv").open()))
        assert [(r["m"], r["h"]) for r in rows] == [
            (str(m), h) for m in range(1, 13) for h in WIDTHS
        ]
        values = {}
        for row in rows:
            m, h = int(row["m"]), row["h"]
            roots = list(map(mp.mpf, row["x_internal"].split()))
            v = readback(m, mp.mpf(h), roots)
            for x, col in zip(v, ["min_gap", "w", "delta", "ratio", "relative_defect"]):
                assert mp.almosteq(
                    mp.mpf(row[col]),
                    x,
                    rel_eps=mp.mpf("1e-48"),
                    abs_eps=mp.mpf("1e-142"),
                )
            values[m, h] = v[3]
        for m in range(2, 13):
            a, b, c = [values[m, h] for h in WIDTHS]
            assert a < b < c
        old = HERE.parent / "phase10/normal_density/results/constant.csv"
        n = 0
        for row in csv.DictReader(old.open()):
            key = int(row["m"]), row["h"]
            if key in values:
                assert abs(values[key] - mp.mpf(row["saturation"])) < mp.mpf("2e-15")
                n += 1
        assert n == 14
        reviewed = (HERE / "results/review.txt").read_text().splitlines()[2:14]
        for m, line in enumerate(reviewed, 1):
            assert int(line.split()[0]) == m
            for h, num in zip(WIDTHS, line.split()[1:], strict=True):
                assert abs(mp.mpf(num) - values[m, h]) < mp.mpf("5e-11")
        print(
            "JLTP 36 ordered solutions, 14 overlaps. Last ratio",
            mp.nstr(values[12, WIDTHS[-1]], 35),
        )


def run(folder):
    folder.mkdir(exist_ok=True, parents=True)
    with (folder / "sharp.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "m h iterations min_gap w delta ratio relative_defect x_internal".split()
        )
        for m in range(1, 13):
            for h in WIDTHS:
                with mp.workdps(145):
                    boundaries, it = solve(m, mp.mpf(h))
                    saved = " ".join(mp.nstr(t, 124) for t in boundaries)
                with mp.workdps(180):
                    numbers = readback(m, mp.mpf(h), list(map(mp.mpf, saved.split())))
                    w.writerow([m, h, it, *[mp.nstr(t, 58) for t in numbers], saved])
    check(folder)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out:
        run(args.out)
    else:
        check(HERE / "results")
