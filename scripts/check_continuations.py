"""Independent segmented quadrature and checks of six explicit paths."""

from pathlib import Path
import numpy as np
import pandas as pd
from helium_entropy.sources import RES, archive, write
from helium_entropy.library import Library


def run():
    rows = []
    cost = pd.read_csv(RES / "forced.csv")
    for method in ("bspline", "chebyshev", "rbf"):
        lib = Library.legacy(method)
        with np.load(archive(method) / "paths" / f"w00625_zero_{method}.npz") as z:
            b = z["beta"][35:96]
            r = z["forward"][35:96]
        assert len(b) == 61 and np.max(abs(r.sum(1) - 1)) < 1e-8
        for label in (1, 3):
            ref = cost[
                (cost.method == method)
                & (cost.t == 90)
                & (cost.eps > 0)
                & (cost.cap_factor == label / 10)
            ].iloc[0]
            example = pd.read_csv(RES / f"continuation_{method}_{label}.csv")
            a = ref.cap
            d = example.delta.to_numpy()
            c = (1 - a) ** 3
            h = lambda x: c * x - np.maximum(x - a, 0) ** 3
            assert max(lib.top, r.max()) < a and min(d) > -1e-12 and abs(h(1.0)) < 1e-15
            change = d[:, None] * h(r)
            ga, half = lib.phi([a, a / 2]) @ b.T
            old = np.array([np.sum(lib.phi(x) @ v) for x, v in zip(r, b)])
            new = old + change.sum(1)
            jj = (new - (ga + d * h(a)) / a) / (
                half + d * h(a / 2) - (ga + d * h(a)) / 2
            )
            j = (old - ga / a) / (half - ga / 2)
            # h' is c throughout the occupied interval, including inactive cells.
            derr = np.max(
                np.abs(d[:, None] * ((c - 3 * np.maximum(r - a, 0) ** 2) - c))
            )
            err = abs(new - example.shifted).max()
            normalized = r / r.sum(1, keepdims=True)
            shifted_unit = old + d * np.sum(h(normalized), axis=1)
            corrected = (shifted_unit - (ga + d * h(a)) / a) / (
                half + d * h(a / 2) - (ga + d * h(a)) / 2
            )
            j_error = max(abs(corrected - j))
            assert err < 1e-10 and j_error < 1e-8 and derr == 0
            margin = new[45] - np.max(np.delete(new, 45))
            assert margin > 9.99e-9
            # Independent quadrature with the exact spline knots and different rule.
            cuts = np.r_[
                0, 1e-5 * np.expm1(np.linspace(0, lib.L, 7 * 80 + 1)), lib.top, a, 1
            ]
            cuts = np.unique(np.sort(cuts))
            x, w = np.polynomial.legendre.leggauss(20)
            u = (cuts[:-1, None] + np.diff(cuts)[:, None] * (x + 1) / 2).ravel()
            weights = (np.diff(cuts)[:, None] * w / 2).ravel()
            scores = lib.phi(u) @ b.T + h(u)[:, None] * d
            v = weights @ np.sum(np.diff(scores, axis=1) ** 2, axis=1) / 0.01
            rows.append(
                dict(
                    method=method,
                    cap=a,
                    peak=example.t.iloc[new.argmax()],
                    margin=margin,
                    max_score_error=err,
                    max_J_error=max(abs(jj - j)),
                    unit_mass_J_error=j_error,
                    max_simplex_error=max(abs(r.sum(1) - 1)),
                    max_derivative_change_after_intercept=derr,
                    alternative_cost=v,
                    relative_cost_error=v / ref.forced - 1,
                )
            )
    table = pd.DataFrame(rows)
    print(table.to_string(index=False))
    assert max(abs(table.relative_cost_error)) < 1e-5
    write(RES / "path_verification.csv", table)


if __name__ == "__main__":
    run()
