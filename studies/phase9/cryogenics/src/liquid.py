"""Offline saturation-path calculator. All internal energies in mJ/mol."""

from pathlib import Path
import json, subprocess, hashlib, re
from functools import lru_cache
import numpy as np
from scipy.interpolate import PchipInterpolator, CubicSpline, BSpline
from scipy.optimize import brentq

cfg = json.loads(
    (Path(__file__).resolve().parents[1] / "configs/design.json").read_text()
)
sources = ["Greywall", "Wiebes", "Phillips"]
methods = ["scaled", "raw", "log", "spline", "linear"]


@lru_cache(None)
def page(p, n):
    assert hashlib.sha256(Path(p).read_bytes()).hexdigest() == cfg["db_sha256"]
    return subprocess.check_output(
        ["pdftotext", "-layout", "-f", str(n), "-l", str(n), str(p), "-"], text=True
    )


def tables(p="runs/phase5/sources/db"):
    from decimal import Decimal as D

    loc = page(p, 23)
    assert "T 90" in loc and "1238" in loc and "J/mol" in loc
    array = []
    for a, b, c, e, g in re.findall(
        r"(\d\.\d{3} \d{3} \d{3})\s+(\d\.\d{3}) (\d\d)E2(\d\d)\s+([234])\b", loc
    ):
        t = D(a.replace(" ", ""))
        if D(".35") <= t <= D(".85"):
            array.append((int(g), t, D(b + c).scaleb(3 - int(e)), int(e)))
    assert [sum(row[3] == i for row in array) for i in [1, 2, 3]] == [4, 37, 25]
    ans = {}
    for j, (s, n, e) in enumerate(zip(sources, [28, 10, 28], [1, 2, 1]), 2):
        assert re.search(
            rf"{s}\s+{j}\s+Calorimeter\s+[^\n]*?\s{{4,}}{e}\s", page(p, 21)
        )
        x, y = np.array(sorted((t, c) for g, t, c, _ in array if g == j), float).T
        assert len(x) == n and np.all(np.diff(x) > 0)
        ans[s] = (x, y)
    return ans


def recommended(p="runs/phase5/sources/db"):
    text = page(p, 26).split("TABLE 7.2.")[1].split("TABLE 7.3.")[0]

    def extract(name):
        a = re.findall(name + r"\((\d+)\)5(2?\d\.[\d ]+)E([12])(\d)", text)
        return np.array(
            [
                (-1 if v[1] != "." else 1)
                * float(v[v.index(".") - 1 :].replace(" ", ""))
                * 10 ** (int(e) * (1 if sign == "1" else -1))
                for i, v, sign, e in a
            ]
        )

    k = extract("K")
    c = extract("C")
    assert (len(k), len(c)) == (26, 22)
    f = BSpline(k, c, 3, extrapolate=False)
    return Curve(np.unique(k), lambda t: 1000 * 10 ** f(t))


@lru_cache(None)
def rule(n):
    return np.polynomial.legendre.leggauss(n)


class Curve:
    def __init__(self, x, f):
        self.x = np.asarray(x)
        self.f = f

    def __call__(self, t):
        if np.min(t) < self.x[0] - 1e-13 or np.max(t) > self.x[-1] + 1e-13:
            raise ValueError("outside measured support")
        return self.f(np.asarray(t))

    def heat(self, a, b, entropy=False, n=10):
        if a > b:
            return -self.heat(b, a, entropy, n)
        if a == b:
            return 0.0
        self(np.array([a, b]))
        edges = np.r_[a, self.x[(self.x > a) & (self.x < b)], b]
        u, g = rule(n)
        h = np.diff(edges) / 2
        t = edges[:-1, None] + h[:, None] * (u + 1)
        return h @ ((self(t) / (t if entropy else 1)) @ g)

    def final(self, a, Q):
        if Q < 0:
            raise ValueError("positive pulse required")
        return brentq(lambda t: self.heat(a, t) - Q, a, self.x[-1], xtol=2e-14)


def make(x, y, m="scaled", shift=0):
    x = x + shift
    if m == "linear":
        return Curve(x, lambda t: np.interp(t, x, y))
    if m == "raw":
        return Curve(x, PchipInterpolator(x, y))
    if m == "log":
        f = PchipInterpolator(x, np.log(y))
        return Curve(x, lambda t: np.exp(f(t)))
    assert m in ("spline", "scaled")
    f = (CubicSpline if m == "spline" else PchipInterpolator)(x, y / x**3)
    return Curve(x, lambda t: t**3 * f(t))


def exact(x, y, a, b):
    # Independent polynomial algebra in local coordinates, SI scaling already applied.
    from numpy.polynomial import Polynomial as Poly

    f = PchipInterpolator(x, y / x**3)
    q = 0
    for u, v, c in zip(x, x[1:], f.c.T):
        if u >= b or v <= a:
            continue
        F = (Poly(c[::-1]) * Poly([u, 1]) ** 3).integ()
        q += F(min(v, b) - u) - F(max(u, a) - u)
    return q


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdf", default="runs/phase5/sources/db")
    ap.add_argument("--start", type=float, default=0.4)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--stop", type=float)
    g.add_argument("--pulse", type=float, help="mJ per mole, default 10")
    ap.add_argument("--method", choices=methods, default="scaled")
    ap.add_argument("--shift-mK", type=float, nargs=3, default=[0] * 3)
    args = ap.parse_args()
    for i, (s, (x, y)) in enumerate(tables(args.pdf).items()):
        f = make(x, y, args.method, args.shift_mK[i] / 1000)
        a = args.start
        b = (
            args.stop
            if args.stop is not None
            else f.final(a, 10 if args.pulse is None else args.pulse)
        )
        print(
            s,
            "T_f (K)",
            round(b, 8),
            "heat (mJ/mol)",
            round(f.heat(a, b), 8),
            "entropy change (mJ/mol/K)",
            round(f.heat(a, b, True), 8),
        )
