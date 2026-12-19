import numpy as np

EPS = 1e-12


def maximum(t, s):
    t = np.asarray(t)
    s = np.asarray(s, float)
    if not np.isfinite(s).any():
        return dict(
            peak=np.nan,
            resolved=False,
            missing=len(t),
            near="",
            ties="",
            reason="no data",
            height=np.nan,
        )
    hi = np.nanmax(s)
    tie = np.where(abs(s - hi) <= 1e-10 * max(1, np.nanmax(abs(s))))[0]
    near = np.where(s >= hi - 0.01 * (hi - np.nanmin(s)))[0]
    missing = int((~np.isfinite(s)).sum())
    reason = (
        "missing"
        if missing
        else "flat"
        if len(tie) == len(t)
        else "split"
        if np.any(np.diff(tie) > 1)
        else "boundary"
        if 0 in tie or len(t) - 1 in tie
        else ""
    )
    j = tie[0]
    delta = np.nan
    if not reason and len(tie) == 1:
        delta = (s[j - 1] - s[j + 1]) / (2 * (s[j - 1] + s[j + 1] - 2 * s[j]))
    return dict(
        peak=(t[tie[0]] + t[tie[-1]]) / 2,
        resolved=not reason,
        missing=missing,
        near=" ".join(map(str, t[near])),
        ties=" ".join(map(str, t[tie])),
        height=hi,
        reason=reason,
        parabola=t[j] + 0.01 * delta,
    )


def switch(t, y):
    y = np.asarray(y)
    t = np.asarray(t)
    if not np.isfinite(y).all():
        return dict(root=np.nan, bracket="", events="", reason="invalid sector")
    nz = np.flatnonzero(y)
    events = [(i, j) for i, j in zip(nz, nz[1:]) if y[i] * y[j] < 0]
    up = [(i, j) for i, j in events if y[i] < 0]
    rec = dict(
        root=np.nan,
        bracket="",
        events=str([(float(t[i]), float(t[j])) for i, j in events]),
        reason="no upcrossing",
    )
    if up:
        i, j = up[0]
        rec.update(
            root=t[i] - y[i] * (t[j] - t[i]) / (y[j] - y[i])
            if j == i + 1
            else (t[i + 1] + t[j - 1]) / 2,
            bracket=f"{t[i]}-{t[j]}",
            reason="equality interval" if j > i + 2 else "",
        )
    return rec


def classify(a, d):
    b = abs(a) - abs(a - d)
    useful = abs(d) >= 0.02 - EPS
    return (
        b,
        bool(useful and a * d > 0 and b >= 0.01 - EPS),
        bool(useful and abs(a) <= 0.01 + EPS and b <= -0.01 + EPS),
    )


def verdict(a, d):
    rows = [classify(x, y) for x, y in zip(a, d, strict=True)]
    assert len(rows) == 5
    err = abs(np.subtract(a, d))
    lo, hi = [np.median(np.where(np.isfinite(err), err, x)) for x in [0, np.inf]]
    return (
        (
            "tracking"
            if sum(r[1] for r in rows) >= 4 and hi <= 0.02 + EPS
            else "stable"
            if sum(r[2] for r in rows) >= 4
            else "mixed or unresolved"
        ),
        lo,
        hi,
    )
