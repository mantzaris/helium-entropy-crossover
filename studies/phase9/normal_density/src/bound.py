"""Conditional bound where two coincident-anchor curves differ only above 8.7 K."""

from shell import *
import pandas as pd
import sys


def envelope(out):
    x = read(True)[0]
    l, r = cfg["segment"]
    x = np.unique(np.r_[l, x[(x > l) & (x < r)], r])
    w = np.diff(x)
    ref = integrate(Map(field(), 0), 12, True)[:, 1]
    n = 1 / np.expm1(8.7 / T)
    g = n * (1 + n) * (1 + 2 * n) / T
    # Center k^2 by weighted median when the energy measures agree.
    weights = x[1:] ** 2 * w**3 / 12
    c = x[1:][np.searchsorted(np.cumsum(weights), weights.sum() / 2)] ** 2
    spread = np.maximum(abs(x[:-1] ** 2 - c), abs(x[1:] ** 2 - c))
    factor = hb**2 * 1e50 / (6 * pi**2 * kb * T) * g * 1e6 / ref
    rows = []
    for cap in (1, 10, 50, 100, 1000):
        for i, t in enumerate(T):
            rows.append(
                dict(
                    cap=cap,
                    T=t,
                    anchors=len(x),
                    max_dk=max(w),
                    center=c,
                    absolute_ppm=cap * factor[i] * (weights @ x[1:] ** 2),
                    centered_ppm=cap * factor[i] * (weights @ spread),
                )
            )
    df = pd.DataFrame(rows)
    print(df[df["T"] == 0.7].to_string(index=False))
    df.to_csv(out / "anchor_bound.csv", index=False)


if __name__ == "__main__":
    envelope(Path(sys.argv[1]))
