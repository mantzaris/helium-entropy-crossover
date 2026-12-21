"""Measurement-first fits. No spectral window or crossover evaluation in this file."""

from lab import *
from scipy.interpolate import make_lsq_spline
from scipy.optimize import linprog


def profiles(res, width, cap, L=None, R=None):
    # Exact projection on all scalar offset intervals, grouped by equal widths.
    uniq = np.unique(width)
    lo = np.stack([np.min(res[..., width == d], axis=-1) for d in uniq], axis=-1)
    hi = np.stack([np.max(res[..., width == d], axis=-1) for d in uniq], axis=-1)
    if L is not None:
        lo, hi = np.minimum(lo[L], lo[R]), np.maximum(hi[L], hi[R])
    v = uniq - cap
    assert min(v) > 0
    floor = np.maximum(
        np.max((hi - cap) / v, axis=-1), np.max((-cap - lo) / v, axis=-1)
    )
    for i in range(len(v)):
        floor = np.maximum(floor, np.max((hi[..., i, None] - lo) / (v[i] + v), axis=-1))
    left = np.maximum(-cap, np.max(hi - floor[..., None] * v, axis=-1))
    right = np.minimum(cap, np.min(lo + floor[..., None] * v, axis=-1))
    assert np.min(right - left) > -2e-11
    return floor, np.where(left > 0, left, np.where(right < 0, right, 0))


def metrics(r, c, L=None, R=None, mode="common"):
    _, _, _, y, s = data()
    _, _, w, _ = adopted()
    out = {}
    for label, f, width, cap in [("E", r, s, 0.5), ("C", c, w, 0.0025)]:
        if mode == "fixed":
            cap = 0.0
        if mode == "locked":
            width = width - cap
            cap = 0.0
        if mode == "scale" and label == "E":
            width = width / y
            f = f / y
            cap = 0.001

            # Variable widths use a monotone interval test.
            def calc(x):
                lo = np.max(f - x[..., None] * (width - cap), axis=-1)
                hi = np.min(f + x[..., None] * (width - cap), axis=-1)
                return np.maximum(lo, -cap), np.minimum(hi, cap)

            a, b = np.zeros(f.shape[:-1]), np.max(abs(f) / (width - cap), axis=-1)
            for _ in range(48):
                m = (a + b) / 2
                left, right = calc(m)
                a = np.where(left > right, m, a)
                b = np.where(left > right, b, m)
            lo, hi = calc(b)
            v, shift = b, (lo + hi) / 2
        else:
            v, shift = profiles(f, width, cap, L, R)
        out[label] = v
        out["shift_" + label] = shift
        out["cost_" + label] = abs(shift) / cap if cap else 0.0
    return out


def pair_loss(q, p, m, mode="common", interp=(None, None)):
    r, c = map(np.stack, zip(*(residuals(q, e, 10, f) for e, f in zip([p, m], interp))))
    if mode == "separate":
        a = metrics(r, c)
        return {k: float(v[np.argmax(a[k[-1]])]) for k, v in a.items()}
    r, c = [np.stack([a.min(0), a.max(0)]) for a in (r, c)]
    if mode == "scale":
        # Simultaneous bisection with common scale for both.
        _, _, _, y, s = data()
        f = r / y
        d = s / y - 0.001

        def profile(x):
            return max(abs(f - x) / d[None, :], key=lambda a: a.max()).max()

        ans = minimize_scalar(
            profile, bounds=(-0.001, 0.001), method="bounded", options={"xatol": 1e-15}
        )
        v, b = min((ans.fun, ans.x), (profile(-0.001), -0.001), (profile(0.001), 0.001))
        a = metrics(r, c, 0, 1)
        a.update(E=v, shift_E=b, cost_E=abs(b) / 0.001)
    else:
        a = metrics(r, c, 0, 1, mode=mode)
    return {k: float(v) for k, v in a.items()}


def mix(d, lo, hi):
    z = np.clip((d - lo) / (hi - lo), 0, 1)
    return z**3 * (10 + z * (-15 + 6 * z))


def acoustic(q, c=238.3):
    return c * HB * 1e10 / KB * q * (1 + 1.55 * q**2 - 3.34 * q**3)


def refit():
    # Fixed knots. Smooth independent of T* and C. All measured values enter the
    # weighted projection. Outside coverage join to the original extension.
    q, e, x, y, s = data()
    knots = np.r_[[x[0]] * 6, np.arange(0.2, 2.18, 0.05), [x[-1]] * 6]
    fn = make_lsq_spline(x, y * MU, knots, k=5, w=1 / s)
    base = fn(q.clip(x.min(), x.max()))
    # Limited first-order continuation for the smooth matching zones.
    base += np.minimum(q - x[0], 0) * fn(x[0], 1) + np.maximum(q - x[-1], 0) * fn(
        x[-1], 1
    )
    w = mix(q, 0.09, 0.21)
    z = (1 - w) * acoustic(q) + w * base
    w = mix(q, x[-1], x[-1] + 0.065)
    z = (1 - w) * z + w * e
    for center, level, mass, l, r in [
        (1.103, 1191, -0.545, 0.10, 0.17),
        (1.918, 741.8, 0.141, 0.20, 0.30),
    ]:
        # Higher coefficients fitted at fixed local gap, position and mass.
        take = (x >= center - l) & (x <= center + r)
        u = x[take] - center
        target = y[take] * MU - level * MU - MCOEF / mass * u**2
        c = np.linalg.lstsq(
            np.column_stack([u**3, u**4]) / s[take, None], target / s[take], rcond=None
        )[0]
        d = q - center
        local = level * MU + d**2 * (MCOEF / mass + d * (c[0] + d * c[1]))
        w = mix(abs(d), 0.065 if mass < 0 else 0.10, 0.115 if mass < 0 else 0.17)
        z = w * z + (1 - w) * local
    check_refit(q, z)
    return z


def check_refit(q, e):
    i, j = landmarks(q, e)
    assert abs(q[i] - 1.103) < 0.0021 and abs(q[j] - 1.918) < 0.0021
    k = np.searchsorted(q, 2.206)
    assert np.all(np.diff(e[: i + 1]) > 0)
    assert np.all(np.diff(e[i : j + 1]) < 0)
    assert np.all(np.diff(e[j : k + 1]) > 0)
    assert e[0] == 0 and min(e[1:]) > 0


def derivative(q, e, B, t, order=6):
    # Analytic Frechet derivative of the fixed radial quadrature.
    Q, E, M = nodes(q, e, order)
    L = np.column_stack([np.interp(Q, q, v) for v in B.T])
    x = E[None, :] / t[:, None]
    f = (0.5 * x / np.sinh(0.5 * x)) ** 2 * (FACTOR * M)
    g = f * (2 / x - 1 / np.tanh(x / 2)) / t[:, None]
    return f.sum(1), g @ L


def no_root_fit(q, e, B, mode="common", goal="both", custom=None):
    _, _, x, y, s = data()
    t, u, w, g = adopted()
    # LP in signed coordinates represented by two nonnegative parts.
    cap = np.array([0.5, 0.0025]) if mode == "common" else np.zeros(2)
    d = B.shape[1]
    F = B[np.searchsorted(q, x)] / MU
    start = np.zeros(d)
    best = None
    for k in range(9):
        z = e + B @ start
        C, J = derivative(q, z, B, t)
        r = np.interp(x, q, e) / MU - y
        c = (C + saturation(t) - J @ start) / u - 1
        mat = [np.ones(2 * d + 3)]
        mat[0][-3:] = 0
        rhs = [1.0]
        if custom is not None:
            A, lim = custom
            eq = np.c_[A, -A, np.zeros((len(A), 3))]
            mat.extend(np.r_[eq, -eq])
            rhs.extend(np.r_[lim, lim])
        for j, (D, f, v) in enumerate([(F, r, s), (J / u[:, None], c, w)]):
            if (goal == "E" and j == 1) or (goal == "C" and j == 0):
                continue
            A = np.c_[D, -D, np.zeros((len(D), 2))]
            A[:, 2 * d + j] = -cap[j]
            den = v - cap[j]
            mat.extend(
                np.c_[np.r_[A, -A] / np.tile(den, 2)[:, None], -np.ones(2 * len(D))]
            )
            rhs.extend(np.r_[-f, f] / np.tile(den, 2))
        lp = linprog(
            np.r_[np.zeros(2 * d + 2), 1.0],
            np.array(mat),
            rhs,
            bounds=[(0, None)] * (2 * d) + [(-1, 1)] * 2 + [(0, None)],
            method="highs-ds",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not lp.success:
            raise RuntimeError(lp.message)
        a = lp.x[:d] - lp.x[d : 2 * d]
        y1 = e + B @ a
        r1, c1 = residuals(q, y1, 10)
        z1 = metrics(r1, c1, mode=mode)
        value = max(z1["E"], z1["C"]) if goal == "both" else z1[goal]
        if best is None or value < best[0]:
            best = (value, a.copy(), {k: float(x) for k, x in z1.items()}, lp.fun)
        if max(abs(start - a)) < 1e-8:
            break
        start = a
    value, a, z1, linear = best
    assert np.linalg.norm(a, 1) < 1.0000001
    amp, slope = physical(q, e, e + B @ a)
    return dict(
        mode=mode,
        objective=goal,
        iterations=k + 1,
        norm1=sum(abs(a)),
        achieved=value,
        lp_linear=linear,
        amp=amp,
        slope=slope,
        **z1,
    ), a


def families():
    q, e, *_ = data()
    return {"native": (e, basis(q, e)), "smooth": (refit(), basis(q, refit()))}


def main():
    q, e, x, y, s = data()
    t, u, w, g = adopted()
    rows = []
    params = {}
    for label, (z, B) in families().items():
        for mode in ["fixed", "common"]:
            ref = metrics(*residuals(q, z), mode=mode)
            rows.append(dict(family=label, mode=mode, objective="reference", **ref))
            for goal in ["E", "C", "both"]:
                item, a = no_root_fit(q, z, B, mode, goal)
                rows.append(dict(family=label, **item))
                params[label + "_" + mode + "_" + goal] = a.tolist()
    # A root-free scan over the separate compensated family, including its origin.
    for label, (z, B) in families().items():

        def obj(amp):
            v = compensated(q, z, amp)[0]
            m = metrics(*residuals(q, v))
            return max(m["E"], m["C"])

        amps = np.linspace(-0.65, 0.65, 27)
        values = np.array(list(map(obj, amps)))
        j = values.argmin()
        opt = minimize_scalar(
            obj, bounds=(amps[max(0, j - 1)], amps[min(26, j + 1)]), method="bounded"
        )
        val, b = min((values[j], amps[j]), (opt.fun, opt.x))
        d = metrics(*residuals(q, compensated(q, z, b)[0]))
        rows.append(
            dict(
                family=label,
                mode="common",
                objective="compensated",
                achieved=val,
                amplitude=b,
                **d,
            )
        )
    dump("fit_parameters", params)
    print(
        save("root_free_fit", rows)[
            ["family", "mode", "objective", "E", "C", "shift_E", "shift_C", "norm1"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
