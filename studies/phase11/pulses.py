"""Independent pulse calculation. Use --pdf for the hash-checked DB article.
All temperatures are in kelvin, energies in mJ/mol and endpoint losses in mK.
"""

import argparse
import csv
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import PchipInterpolator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "phase9/cryogenics/src"))
from liquid import make, methods, recommended, tables

NAMES = ("fixed", "retro", "median", "two")
A, Q = [
    v.ravel()
    for v in np.meshgrid(
        np.arange(400, 501, 5) / 1000.0, np.arange(20, 201) / 20.0, indexing="ij"
    )
]
OLD = np.isin(A, [0.4, 0.45, 0.5]) & np.isin(Q, [1.0, 2.0, 5.0, 10.0])


class Primitive:
    """Piecewise Gauss integration. Invert in one knot cell by safeguarded Newton."""

    def __init__(self, f, domain, n):
        self.f = f
        self.u, self.w = np.polynomial.legendre.leggauss(n)
        lo, hi = domain
        self.x = np.unique(np.r_[lo, f.x[(lo < f.x) & (f.x < hi)], hi])
        self.y = np.r_[0.0, np.cumsum(self.part(self.x[:-1], self.x[1:]))]
        assert np.all(np.diff(self.y) > 0)

    def part(self, left, right):
        mid = (left + right) / 2
        half = (right - left) / 2
        values = self.f(mid[..., None] + half[..., None] * self.u)
        assert np.min(values) > 0
        return half * (values @ self.w)

    @staticmethod
    def locate(grid, t):
        if not (grid[0] <= np.min(t) and np.max(t) <= grid[-1]):
            raise ValueError("outside shared support")
        return np.clip(np.searchsorted(grid, t) - 1, 0, len(grid) - 2)

    def heat(self, t):
        k = self.locate(self.x, t)
        return self.y[k] + self.part(self.x[k], t)

    def inverse(self, y):
        k = self.locate(self.y, y)
        x0 = low = self.x[k]
        high = self.x[k + 1]
        t = low + (high - low) * ((y - self.y[k]) / (self.y[k + 1] - self.y[k]))
        for _ in range(16):
            f = self.y[k] + self.part(x0, t) - y
            step = f / self.f(t)
            ok = abs(step) < 2.0e-15
            if np.all(ok):
                return t
            low, high = np.where(f < 0, t, low), np.where(f > 0, t, high)
            v = t - step
            t = np.where(ok, t, np.where((v > low) & (v < high), v, (low + high) / 2))
        raise ArithmeticError("Newton inverse failed")


class Mesh:
    """Second method for every pulse, with no Gauss nodes or Newton iterations."""

    def __init__(self, f, domain, n):
        x = np.linspace(*domain, n)
        y = cumulative_simpson(f(x), x=x, initial=0.0)
        self.heat = PchipInterpolator(x, y, extrapolate=False)
        self.inverse = PchipInterpolator(y, x, extrapolate=False)


def design(p, by_heat):
    base = p.heat(A)
    fixed = float(p.inverse(p.heat(np.float64(0.4)) + 5.0))
    assert abs(fixed - 0.7035892084751834) < 1.0e-9
    end = p.inverse(base + Q)
    median = p.inverse(base + Q / 2)
    if by_heat:
        # A root in the first cell's heat coordinate, solved by a vector secant.
        def residual(q):
            return (
                p.inverse(base + q)
                - (p.inverse(base + q / 2) + p.inverse(base + (q + Q) / 2)) / 2
            )

        prev, q = Q * 0.2, Q * 0.7
        last = residual(prev)
        for _ in range(18):
            r = residual(q)
            if np.max(abs(r)) < 3.0e-15:
                break
            with np.errstate(invalid="ignore", divide="ignore"):
                step = np.where(abs(r) < 3.0e-15, 0.0, r * (q - prev) / (r - last))
            prev, q, last = q, q - step, r
            assert np.all((0 < q) & (q < Q))
        boundary = p.inverse(base + q)
    else:
        lo, hi = A, end
        for _ in range(49):
            boundary = (lo + hi) / 2
            q = p.heat(boundary) - base
            halfway = (p.inverse(base + q / 2) + p.inverse(base + (q + Q) / 2)) / 2
            lo, hi = (
                np.where(boundary < halfway, boundary, lo),
                np.where(boundary >= halfway, boundary, hi),
            )
    first, second = p.inverse(base + q / 2), p.inverse(base + (q + Q) / 2)
    assert np.all(
        (A < first) & (first < boundary) & (boundary < second) & (second < end)
    )
    assert np.max(abs(boundary - (first + second) / 2)) < 1.0e-12
    return (
        base,
        q,
        [end, boundary, median, first, second],
        (
            (np.full_like(A, fixed),),
            (np.full_like(A, 0.640),),
            (median,),
            (first, second),
        ),
    )


def calculate(data, nominal, method, engine, order):
    domain = (
        max(x.min() for x, y in data.values()),
        min(x.max() for x, y in data.values()),
    )
    p = engine(nominal, domain, order)
    base, q, geometry, designs = design(p, engine is Primitive)
    errors = np.zeros((4, A.size))
    inside = np.ones_like(errors, bool)
    endpoints = []
    for source, (x, y) in data.items():
        f = make(x, y, method)
        other = engine(f, domain, order)
        target = other.inverse(other.heat(A) + Q)
        endpoints.append(target)
        for j, sites in enumerate(designs):
            factors = []
            for site in sites:
                assert np.all((site >= domain[0]) & (site <= domain[1]))
                inside[j] &= (A <= site) & (site <= target)
                factors.append(f(site) / nominal(site))
            for signs in product((-0.001, 0.001), repeat=len(sites)):
                scale = [g * (1 + e) for g, e in zip(factors, signs, strict=True)]
                effective = Q / scale[0]
                if len(sites) == 2:
                    effective = (
                        np.minimum(q, effective)
                        + np.maximum(0.0, Q - q * scale[0]) / scale[1]
                    )
                prediction = p.inverse(base + effective)
                endpoints.append(prediction)
                errors[j] = np.maximum(errors[j], abs(target - prediction) * 1000.0)
    assert np.isfinite(endpoints).all() and np.isfinite(errors).all()
    return errors, inside, np.array(endpoints), np.array(geometry), q


def prior(loss):
    prior_dir = HERE.parent / "phase10/cryogenics/results"
    n = 0
    for file in ["by_pulse", "sweep"]:
        for row in csv.DictReader((prior_dir / (file + ".csv")).open()):
            idx = round((float(row["start"]) - 0.4) * 200) * 181 + round(
                (float(row["Q"]) - 1) * 20
            )
            if file == "by_pulse":
                if float(row["eta"]) != 0.001 or row["design"] not in NAMES:
                    continue
                pairs = [(row["design"], row["worst"])]
            else:
                pairs = [(s, row[s + "_0.001"]) for s in ("fixed", "median")]
            for model, val in pairs:
                assert abs(loss[NAMES.index(model), idx] - float(val)) < 1.0e-7
                n += 1
    assert n == 36 + 2 * 543


def save(file, names, rows):
    with file.open("w", newline="") as s:
        w = csv.writer(s, lineterminator="\n")
        w.writerow(names.split())
        w.writerows(rows)


def run(pdf, out):
    data, nominal = tables(pdf), recommended(pdf)
    out.mkdir(exist_ok=True, parents=True)
    summary, settings = [], []
    for method in methods:
        variants = [
            calculate(data, nominal, method, e, n)
            for e, n in [(Primitive, 16), (Primitive, 8), (Mesh, 20001), (Mesh, 100001)]
        ]
        loss, inside, ends, geom, q = variants[0]
        if method == "scaled":
            prior(loss)
            save(
                out / "geometry.csv",
                "start_K pulse_mJ_mol end_K boundary_K median_K z1_K z2_K cell1_mJ_mol",
                zip(A, Q, *geom, q, strict=True),
            )
            saved = geom
        assert np.array_equal(geom, saved)
        assert all(np.array_equal(inside, v[1]) for v in variants)
        differences = [np.max(abs(ends - v[2])) * 1000 for v in variants[1:]]
        assert differences[0] < 1.0e-8 and max(differences[1:]) < 1.0e-5
        assert all(np.array_equal(loss <= 1, v[0] <= 1) for v in variants)
        for j, name in enumerate(NAMES):
            e, ok = loss[j], inside[j]
            old = e[OLD]
            refinement = np.max(abs(variants[2][0][j] - variants[3][0][j]))
            assert refinement < 1.0e-5
            summary.append(
                (
                    method,
                    name,
                    sum(old <= 1),
                    max(old),
                    sum(ok[OLD]),
                    sum(e <= 1),
                    max(e),
                    sum(ok),
                    sum(ok & (e <= 1)),
                    sum(~np.isfinite(e)),
                    A[e.argmax()],
                    Q[e.argmax()],
                    *differences,
                    refinement,
                )
            )
        for i in range(A.size):
            settings.append(
                [method, A[i], Q[i], *loss[:, i], *inside[:, i].astype(int)]
            )
        print(method, (loss <= 1).sum(axis=1), loss.max(axis=1), flush=True)
    save(
        out / "settings.csv",
        "method start_K pulse_mJ_mol fixed_mK retro_mK median_mK two_mK fixed_in retro_in median_in two_in",
        settings,
    )
    save(
        out / "pulses.csv",
        "method design pass12 max12_mK in12 pass3801 max3801_mK in3801 pass_and_in invalid worst_start_K worst_pulse_mJ_mol gauss8_16_mK mesh20k_vs_gauss_mK mesh100k_vs_gauss_mK loss_refinement_mK",
        summary,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdf", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    run(args.pdf, args.out)
