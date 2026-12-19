"""Independent Fraction elimination. Verify exact cancellation without an LP or SymPy."""

import numpy as np, pandas as pd
from fractions import Fraction as F
from helium_entropy.physics import state
from helium_entropy.forward import encode
from helium_entropy.sources import RES


def verify(p, f, pairs):
    a, b = pairs.T
    assert np.all(p[a] > p[b])
    n = len(pairs)
    M = [
        [F(float(f[j, c])) - F(float(f[i, c])) for i, j in pairs] + [F(0)]
        for c in range(f.shape[1])
    ]
    M.append([F(1)] * (n + 1))
    orig = [r[:] for r in M]
    for i in range(n):
        k = next(j for j in range(i, len(M)) if M[j][i])
        M[i], M[k] = M[k], M[i]
        M[i] = [v / M[i][i] for v in M[i]]
        for j in range(len(M)):
            if i != j:
                M[j] = [x - M[j][i] * y for x, y in zip(M[j], M[i])]
    w = [M[i][-1] for i in range(n)]
    assert min(w) > 0 and sum(w) == 1
    assert all(sum(a * b for a, b in zip(r, w)) == r[-1] for r in orig)
    return np.array(list(map(float, w)))


def run():
    d = pd.read_csv(RES / "order_active.csv")
    count = 0
    for t, g in d.groupby("t"):
        z = state(250, int(t))
        for (support, feature), a in g.groupby(["support", "feature"]):
            ix, f, _, _ = encode(z, feature, support)
            pairs = np.searchsorted(np.flatnonzero(ix), a[["first", "second"]].values)
            assert (np.flatnonzero(ix)[pairs] == a[["first", "second"]].values).all()
            v = verify(z.p[ix] / z.p[ix].sum(), f, pairs)
            np.testing.assert_allclose(v, a.weight, atol=1e-15, rtol=1e-12)
            count += 1
    assert count == 516
    print("516 independent exact rational checks passed")


if __name__ == "__main__":
    run()
