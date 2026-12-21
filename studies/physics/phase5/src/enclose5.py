"""A priori sharp-window enclosure for the entire curvature-limited l1 shell.

Even a different coefficient at every knot is permitted in this relaxation.
Directed energy pads, positive Taylor evaluation and integer range sums. See
the derivation for the binary64 assumptions and common factor cancellation.
"""

from shell5 import *

SCALE = 2**60
PAD = 2.0e-12


def occupation(x):
    # expm1 via a positive-power polynomial and five duplications.
    assert np.all((x > 0) & (x <= 16))
    h = x / 32
    f = np.ones_like(x)
    for k in range(18, 1, -1):
        f = 1 + h * f / k
    f *= h
    for k in range(5):
        f = f * (2 + f)
    return 1 / f


def sums(q, e, d, t, band, upper, bits, step, window=None):
    lo, hi = CFG["bands_K"][band]
    unit = 2**bits
    limit = int((hi - lo - W) * unit)
    if upper:
        # One extra cell for an exact right endpoint, then sentinel.
        hist = np.zeros(limit + 2, dtype=np.int64)
    L, H = e - d, e + d
    dl, dh = np.diff(L), np.diff(H)
    dx = np.diff(q)
    mask = (np.minimum(L[1:], L[:-1]) - PAD <= hi) & (
        np.maximum(H[1:], H[:-1]) + PAD >= lo
    )
    ids = np.flatnonzero(mask)
    total = 0
    count = 0
    contribution = 0
    for group in range(0, len(ids), 10):
        j = ids[group : group + 10]
        n = np.maximum(
            1, np.ceil(np.maximum(abs(dl[j]), abs(dh[j])) / step).astype(int)
        )
        i = np.repeat(j, n)
        den = np.repeat(n, n)
        r = np.arange(len(i)) - np.repeat(n.cumsum() - n, n)
        a, b = r / den, (r + 1) / den
        dq = dx[i] / den
        ql = q[i] + dx[i] * a - PAD
        qh = q[i] + dx[i] * b + PAD
        low = L[i] + np.minimum(dl[i] * a, dl[i] * b) - PAD
        high = H[i] + np.maximum(dh[i] * a, dh[i] * b) + PAD
        count += len(i)
        if upper:
            # The only subcell meeting E=0 has E(q)>=q in these units.
            origin = low <= 0
            if np.any(origin):
                assert (
                    np.sum(origin) == 1
                    and i[origin][0] == 0
                    and r[origin][0] == 0
                    and L[1] > q[1]
                )
                extra = int(np.ceil(SCALE * t * qh[origin][0] ** 2))
                hist[0] += extra
                hist[-1] -= extra
                total += extra
            active = (~origin) & (low <= hi) & (high >= lo)
            mass = (dq[active] * qh[active] ** 2) * occupation(low[active] / t)
            val = np.ceil(mass * (1 + 1e-10) * SCALE).astype(np.int64)
            # Round bins outwards after translation. The grid covers centers,
            # rather than restricting admissible centers.
            l = np.floor((low[active] - W - lo - PAD) * unit).astype(int).clip(min=0)
            u = np.floor((high[active] - lo + PAD) * unit).astype(int).clip(max=limit)
            assert np.all(l <= u)
            np.add.at(hist, l, val)
            np.add.at(hist, u + 1, -val)
        else:
            assert lo <= window <= hi - W
            active = (low > window + PAD) & (high < window + W - PAD) & (ql > 0)
            mass = (dq[active] * ql[active] ** 2) * occupation(high[active] / t)
            val = np.floor(mass * (1 - 1e-10) * SCALE).astype(np.int64)
        assert (val >= 0).all()
        # Check partial sum range independently of int64 summation.
        assert int(val.max(initial=0)) * len(val) < 2**62
        total += int(val.sum())
        assert total < 2**61
        contribution += len(val)
    if upper:
        f = np.cumsum(hist)
        assert min(f) >= 0 and f[-1] == 0
        result = int(max(f))
        where = lo + np.argmax(f) / unit
    else:
        result = total
        where = window
    return result, where, count, contribution


def endpoint(t, below, bits, step):
    q = data()[0]
    e, b = classes()["shell"]
    assert max(abs(e)) < 19 and q.max() < 4 and min(np.diff(q)) > 0.001
    d = abs(b).max(axis=1)
    assert np.all(d[q < 1.72] == 0) and max(d) < 0.009
    # A low-band window near the central optimum or the fixed roton gap.
    known = (1.0896080984101495 - W / 2) if below else (741.8 * MU - 1e-9)
    up = int(below)
    a, x, n, k = sums(q, e, d, t, up, True, bits, step)
    h, y, m, j = sums(q, e, d, t, 1 - up, False, bits, step, known)
    return dict(
        T=t,
        side="below" if below else "above",
        bits=bits,
        step=step,
        upper_band=up,
        upper_int=a,
        lower_int=h,
        upper_left_bin=x,
        lower_left=y,
        pass_bound=a < h,
        slack=h / a - 1,
        subintervals=n + m,
        contributing=k + j,
    )


def main():
    q = data()[0]
    e, b = classes()["shell"]
    rec = []
    for bits, step, width in [
        (17, 1e-5, 0.0015),
        (19, 2e-6, 0.001),
        (20, 1.0e-6, 0.00096),
    ]:
        for sign in [-1, 1]:
            v = endpoint(0.71622 + sign * width / 2, sign < 0, bits, step)
            rec.append(v)
            print(v, flush=True)
        save("tube", rec)
    # Hash the defined floating arrays. No tabulated spectra in the export.
    dump(
        "shell_hashes",
        {
            k: hashlib.sha256(np.asarray(v, dtype="<f8").tobytes()).hexdigest()
            for k, v in [("q", q), ("background", e), ("columns", b)]
        },
    )


if __name__ == "__main__":
    main()
