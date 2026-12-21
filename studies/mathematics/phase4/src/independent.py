"""Independent pressure verification. Two raw inputs. No network or embedded code."""

import os

for k in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[k] = "1"
from pathlib import Path
import base64, csv, gzip, json, math, re
from collections import Counter
from fractions import Fraction as F
import numpy as np
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parents[4]
SOURCE = Path(
    os.environ.get("P4_INPUT", ROOT / "plan2/ExtraExperiments/Helium-4_pressure_update")
)
DEST = Path(os.environ.get("P4_SCRATCH", ROOT / "runs/phase4/private")) / "independent"
DEST.mkdir(exist_ok=True, parents=True)
PRESSURES = [1, *range(10, 201, 10)]  # tenths atm
TEMPS = range(10, 121, 5)  # hundredths K
BANDS = ((F(1, 2), F(3, 2)), (F(1, 5), F(6)))
SLACK = F("1e-10")
LD = np.longdouble
N = 1930


def scale(x, k):
    y = F(str(x)) * k
    assert y.denominator == 1
    return int(y)


def read_inputs():
    with (SOURCE / "pressure/scores_and_betas.csv").open() as f:
        scores = {}
        for r in csv.DictReader(f):
            if r["series"] != "coarse_survey":
                continue
            p, t = scale(r["P_atm"], 10), scale(r["T_K"], 100)
            assert p in PRESSURES and t in TEMPS and r["accepted"] in ("0", "1")
            group = scores.setdefault((r["method"], p), {})
            assert t not in group
            group[t] = (
                (F(r["score"]), F(r["native_TV_pct"]) / 100)
                if r["accepted"] == "1"
                else None
            )
    assert set(scores) == {
        (m, p) for m in ["bspline", "chebyshev", "rbf"] for p in PRESSURES
    }
    assert all(set(rows) == set(TEMPS) for rows in scores.values())
    html = (SOURCE / "histograms/Histogram_explorer.html").read_text()
    data, _ = json.JSONDecoder().raw_decode(html.split("const D=", 1)[1].lstrip())
    blobs = re.findall(r"H4sI[A-Za-z0-9+/]+={0,2}", html)
    assert len(blobs) == 1
    energies = np.frombuffer(
        gzip.decompress(base64.b64decode(blobs[0], validate=True)), dtype="<f8"
    ).reshape(len(data["P"]), len(data["T"]), 121)
    pi = {scale(p, 10): i for i, p in enumerate(data["P"])}
    ti = {scale(t, 100): i for i, t in enumerate(data["T"])}
    assert data["nbins"] == N and data["width"] == 1 / 64 and data["nq"] == 121
    assert np.array_equal(data["q"], np.arange(121) / 40)
    return scores, {
        (p, t): energies[pi[p], ti[t]].astype(LD) for p in PRESSURES for t in TEMPS
    }


def gl(n, other=False):
    x, w = roots_legendre(n) if other else np.polynomial.legendre.leggauss(n)
    w = w.astype(LD)
    return (x.astype(LD) + 1) / 2, w / w.sum()


GLprimary = gl(16)
GLsecondary = gl(32, True)


def mass(e, t, other=False):
    # Partition every segment by its image in energy, retaining either orientation.
    assert e[0] == 0 and min(e[1:]) > 0 and max(e) * 64 <= N
    width = LD(1) / 64
    de = np.diff(e)
    assert np.all(de != 0)
    lo = np.minimum(e[:-1], e[1:])
    hi = np.maximum(e[:-1], e[1:])
    ij = np.floor(lo * 64).astype(int)
    count = np.ceil(hi * 64).astype(int) - ij
    i = np.repeat(np.arange(120), count)
    j = ij[i] + np.arange(len(i)) - (np.cumsum(count) - count)[i]
    left = np.maximum(lo[i], j * width)
    right = np.minimum(hi[i], (j + 1) * width)
    assert np.all(left < right)
    q0 = i.astype(LD) / 40
    slope = 1 / (40 * de[i])
    T = LD(t) / 100
    if other:
        # Integrate in q after computing the q limits of each bin.
        x, w = GLsecondary
        a = q0 + slope * (left - e[i])
        b = q0 + slope * (right - e[i])
        q = a[:, None] + (b - a)[:, None] * x
        E = e[i, None] + (q - q0[:, None]) * (40 * de[i, None])
        length = abs(b - a)
    else:
        # Integrate in energy, with the positive Jacobian of q(E).
        x, w = GLprimary
        E = left[:, None] + (right - left)[:, None] * x
        q = q0[:, None] + slope[:, None] * (E - e[i, None])
        length = (right - left) * abs(slope)
    pieces = length * np.sum(w * q * q / np.expm1(E / T), axis=1)
    out = np.zeros(N, dtype=LD)
    np.add.at(out, j, pieces)
    assert np.all(pieces > 0) and np.isfinite(out).all()
    return out


def integers(x):
    a = [z.as_integer_ratio() for z in x]
    d = max(i[1] for i in a)
    return [n * (d // b) for n, b in a]


def hist(v, cut=False):
    # An integer list represents the distribution after dividing by its exact total.
    arr = sorted(v, reverse=True)
    total = sum(arr)
    if cut:
        arr = [x if x * 10**13 >= total else 0 for x in arr]
    return arr


def peaks(rows):
    # Adjacency is measured on the grid, never on a shortened accepted list.
    candidates = []
    for t in range(30, 111, 5):
        if all(rows.get(u) is not None for u in (t - 5, t, t + 5)):
            if rows[t - 5][0] < rows[t][0] > rows[t + 5][0]:
                candidates.append(t)
    return sorted(candidates, key=lambda t: -rows[t][0])


def ratio(v):
    return F(max(v[7 * 64 : 10 * 64]), max(v[: 7 * 64]))


def crossings(ratios, rows=None):
    out = []
    for t in TEMPS[:-1]:
        if rows is not None and (rows[t] is None or rows[t + 5] is None):
            continue
        l, r = ratios[t], ratios[t + 5]
        if l < 1 <= r:
            out.append((t, (t + 5 * (1 - l) / (r - l)) / 100))
    return out


def relation(x, y):
    assert (
        len(x) == len(y)
        and x == sorted(x, reverse=True)
        and y == sorted(y, reverse=True)
    )
    sx, sy = sum(x), sum(y)
    gaps = []
    g = 0
    for a, b in zip(x, y):
        g += a * sy - b * sx
        gaps.append(g)
    assert gaps.pop() == 0
    lo, hi = min(gaps), max(gaps)
    mode = (
        "cross"
        if lo < 0 < hi
        else "later_majorizes"
        if lo < 0
        else "peak_majorizes"
        if hi > 0
        else "equal"
    )
    ks = [k + 1 for k, v in enumerate(gaps) if v < 0]
    signs = [v > 0 for v in gaps if v != 0]
    mz = min((abs(v) for v in gaps if v), default=0)
    d = sx * sy
    return dict(
        order=mode,
        min_prefix_gap=float(F(lo, d)),
        min_k=gaps.index(lo) + 1,
        max_prefix_gap=float(F(hi, d)),
        max_k=gaps.index(hi) + 1,
        first_negative_k=ks[0] if ks else "",
        last_negative_k=ks[-1] if ks else "",
        n_negative=len(ks),
        n_positive=sum(signs),
        n_ties=len(gaps) - len(signs),
        n_sign_changes=sum(a != b for a, b in zip(signs, signs[1:])),
        min_nonzero_abs_gap=float(F(mz, d)),
    )


def budgeted(x, eps):
    """Represent the center and radius over a common denominator."""
    den = sum(x)
    d = math.lcm(den, eps.denominator)
    return [a * (d // den) for a in x], eps.numerator * (d // eps.denominator), d


def sharp(x, eps):
    a, b, d = budgeted(x, eps)
    b = min(b, d - a[0])
    a[0] += b
    for i in range(len(a) - 1, 0, -1):
        z = min(a[i], b)
        a[i] -= z
        b -= z
        if b == 0:
            break
    assert b == 0 and sum(a) == d and a == sorted(a, reverse=True)
    return a, d


def flattened(x, eps, unbounded=False):
    # Transfer mass out of the largest entries, then into the smallest.
    # If unlimited labels are allowed the added mass can be arbitrarily diffuse.
    a, b, d = budgeted(x, eps)
    n = len(a)
    if not unbounded and n * b >= sum(max(n * t - d, 0) for t in a):
        return [1] * n, n
    top = -b
    for k, v in enumerate(a, 1):
        top += v
        if k == n or top >= k * a[k]:
            break
    bottom = b
    if unbounded:
        bottom = 0
        h = 1
    else:
        for h, v in enumerate(reversed(a), 1):
            bottom += v
            if h == n or bottom <= h * a[n - h - 1]:
                break
    m = math.lcm(k, h)
    l = bottom * (m // h)
    u = top * (m // k)
    assert 0 <= l <= u
    z = [min(u, max(l, t * m)) for t in a]
    assert sum(z) == (d - b if unbounded else d) * m
    return z, d * m


def hinge(xp, xq):
    # Hinge gap K(t) = sum(peak_i-t)+ - sum(later_i-t)+. Sweep from 1 to 0.
    # All coordinates and gaps scaled by one integer D. Integrate sign pieces exactly.
    a, da = xp
    b, db = xq
    d = math.lcm(da, db)
    events = Counter(t * (d // da) for t in a)
    events.subtract(t * (d // db) for t in b)
    events[0] += 0
    h = z = 0
    left = d
    positive = negative = 0
    neg_length = 0
    for point in sorted(events, reverse=True):
        delta = left - point
        r = h + delta * z
        if r * h < 0:
            denom = abs(r - h)
            positive += F(delta * max(r, h) ** 2, denom)
            negative -= F(delta * min(r, h) ** 2, denom)
            neg_length += F(delta * (-min(r, h)), denom)
        elif min(r, h) < 0:
            negative += delta * (h + r)
            neg_length += delta
        else:
            positive += delta * (h + r)
        z += events[point]
        h = r
        left = point
    assert h == sum(a) * (d // da) - sum(b) * (d // db)
    pos = F(positive, 2 * d * d)
    neg = F(negative, 2 * d * d)
    assert pos + neg == F(sum(t * t for t in a), 2 * da * da) - F(
        sum(t * t for t in b), 2 * db * db
    )
    return pos, neg, F(neg_length, d), F(max(events), d)


def down(x):
    v = float(x)
    return math.nextafter(v, -math.inf) if F(v) > x else v


def extremal(x, y, ex, ey):
    a = flattened(x, ex)
    b = sharp(y, ey)
    pos, neg, lenneg, width = hinge(a, b)
    dz, ez, _, _ = hinge(flattened(x, ex, True), b)
    # Evaluate explicit adverse examples on smaller balls, reserving the same
    # 1e-10 for center error inward as for the outward positive test.
    i_pos, i_neg, i_len, i_end = hinge(
        flattened(x, ex - 2 * SLACK), sharp(y, ey - 2 * SLACK)
    )
    result = dict(
        tv_peak=float(ex),
        tv_later=float(ey),
        positive_area=float(pos),
        negative_area=float(neg),
        quadratic_gap=float(pos + neg),
        negative_length=float(lenneg),
        support_end=float(width),
    )
    for code, (lo, hi) in zip(("narrow", "wide"), BANDS):
        lb = lo * pos + hi * neg
        lb_free = lo * dz + hi * ez
        # If the extrema permit completion with integral of curvature one,
        # the box optimum is also attained with the prescribed slope drop.
        intrinsic = width * lo + (hi - lo) * lenneg
        attainable = intrinsic + (1 - width) * lo <= 1 <= intrinsic + (1 - width) * hi
        assert lb_free <= lb
        result[code + "_lb"] = down(lb)
        result[code + "_extra_bins_lb"] = down(lb_free)
        result[code + "_slope_one_attained"] = int(attainable)
        result[code + "_outer_status"] = (
            "positive" if lb > 0 else "zero" if lb == 0 else "negative_bound"
        )
        complete = (1 - lo * i_end - (hi - lo) * i_len) / (1 - i_end)
        witness = ""
        witness_value = ""
        completion = ""
        if i_pos + i_neg < 0:
            witness = "constant_one"
            witness_value = float(i_pos + i_neg)
            completion = 1
        elif lo <= complete <= hi and lo * i_pos + hi * i_neg < 0:
            witness = "piecewise"
            witness_value = float(lo * i_pos + hi * i_neg)
            completion = float(complete)
        assert not (witness and lb > 0)
        result[code + "_inner_example"] = witness
        result[code + "_inner_gap"] = witness_value
        result[code + "_inner_completion"] = completion
        result[code + "_status"] = (
            "positive" if lb > 0 else "negative_witness" if witness else "unresolved"
        )
    return result


def tests():
    # Linear E(q)=10q, T=0.5. Bose integral at upper limit 60 is indistinguishable
    # from the full integral 2*zeta(3)*(T/10)^3 at this precision.
    x = np.arange(121, dtype=LD) / 4
    exact = 2 * LD("1.2020569031595942854") * (LD("0.05") ** 3)
    for other in [False, True]:
        assert abs(mass(x, 50, other).sum() / exact - 1) < LD("3e-16")
    assert relation([3, 1], [2, 2])["order"] == "peak_majorizes"
    assert relation([6, 2, 2], [5, 4, 1])["order"] == "cross"
    assert relation([10**80 + 1, 10**80 - 1], [1, 1])["order"] == "peak_majorizes"
    assert hist([10**13 - 1, 1], True) == [10**13 - 1, 1]
    assert hist([10**13, 1], True) == [10**13, 0]
    assert peaks(
        {
            25: (1,),
            30: (3,),
            35: (1,),
            40: None,
            45: (6,),
            50: (1,),
            105: (2,),
            110: (5,),
            115: (1,),
        }
    ) == [110, 30]
    r = {t: F(t, 42) for t in TEMPS}
    assert crossings(r) == [(40, F(42, 100))]
    assert not crossings(r, {t: None if t == 45 else (1,) for t in TEMPS})
    assert hinge(([3, 1], 4), ([1, 1], 2))[:2] == (F(1, 16), 0)
    # K changes sign at .3, with a .02 positive trapezoid and a .01 negative triangle.
    assert hinge(([6, 2, 2], 10), ([5, 4, 1], 10))[:2] == (F(2, 100), -F(1, 100))
    # Enumerate a 3-dimensional simplex at resolution 1/12. Every feasible
    # candidate is less concentrated than sharp and more than flattened.
    for center in ([9, 2, 1], [6, 6, 0], [5, 4, 3], [12, 0, 0]):
        for delta in [0, 1, 2, 4, 8]:
            flat, df = flattened(center, F(delta, 12))
            steep, ds = sharp(center, F(delta, 12))
            for i in range(13):
                for j in range(13 - i):
                    w = [i, j, 12 - i - j]
                    if sum(abs(a - b) for a, b in zip(w, center)) <= 2 * delta:
                        w.sort(reverse=True)
                        assert relation(steep, w)["min_prefix_gap"] >= 0
                        assert relation(w, flat)["min_prefix_gap"] >= 0
    print("Unit tests passed.")


def write(name, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with (DEST / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def main():
    tests()
    scores, energy = read_inputs()
    main = []
    extra = []
    cross = []
    max_tv = LD(0)
    max_cross = 0
    disagreement = []
    for p in PRESSURES:
        vs = {}
        alt = {}
        ratios = {}
        ratios2 = {}
        for t in TEMPS:
            u = mass(energy[p, t], t)
            v = mass(energy[p, t], t, True)
            max_tv = max(max_tv, abs(u / u.sum() - v / v.sum()).sum() / 2)
            vs[t] = integers(u)
            alt[t] = integers(v)
            ratios[t] = ratio(vs[t])
            ratios2[t] = ratio(alt[t])
        cr = crossings(ratios)
        cr2 = crossings(ratios2)
        assert len(cr) == len(cr2) == 1
        max_cross = max(max_cross, abs(cr[0][1] - cr2[0][1]))
        a, tstar = cr[0]
        cross.append(
            dict(
                pressure_atm=p / 10,
                bracket_low_K=a / 100,
                bracket_high_K=(a + 5) / 100,
                ratio_low=float(ratios[a]),
                ratio_high=float(ratios[a + 5]),
                cross_K=float(tstar),
            )
        )
        for m in ["bspline", "chebyshev", "rbf"]:
            rr = scores[m, p]
            pp = peaks(rr)
            eligible = crossings(ratios, rr)
            assert len(eligible) <= 1
            start = dict(
                method=m,
                pressure_atm=p / 10,
                n_strict_peaks=len(pp),
                cross_K=float(tstar),
                cross_adjacent_accepted_K=float(eligible[0][1]) if eligible else "",
            )
            if not pp:
                main.append({**start, "peak_status": "absent"})
                continue
            assert len(pp) == 1 or rr[pp[0]][0] > rr[pp[1]][0]
            for rank, t in enumerate(pp, 1):
                for cut in [False, True]:
                    x, y = hist(vs[t], cut), hist(vs[t + 5], cut)
                    cmp = relation(x, y)
                    cp = relation(hist(alt[t], cut), hist(alt[t + 5], cut))
                    if not all(
                        cmp[k] == cp[k]
                        for k in (
                            "order",
                            "n_negative",
                            "n_positive",
                            "n_ties",
                            "n_sign_changes",
                        )
                    ):
                        disagreement.append((m, p, t, cut))
                    result = extremal(x, y, rr[t][1] + SLACK, rr[t + 5][1] + SLACK)
                    record = {
                        **start,
                        "peak_status": "present",
                        "rank": rank,
                        "peak_K": t / 100,
                        "later_K": (t + 5) / 100,
                        "peak_minus_cross_K": float(F(t, 100) - tstar),
                        "center": "cut" if cut else "raw",
                        "peak_removed_mass": float(1 - F(sum(x), sum(vs[t]))),
                        "later_removed_mass": float(1 - F(sum(y), sum(vs[t + 5]))),
                        "peak_nonzero": sum(a > 0 for a in x),
                        "later_nonzero": sum(a > 0 for a in y),
                        **cmp,
                        **result,
                    }
                    for field in ("peak_removed_mass", "later_removed_mass"):
                        assert 0 <= record[field] <= N * 1e-13 and (
                            cut or record[field] == 0
                        )
                    (main if rank == 1 else extra).append(record)
    write("selected.csv", main)
    write("secondary.csv", extra)
    write("crossings.csv", cross)
    print("Grid comparisons, primary vs. alternative quadrature")
    print(f"Max TV {max_tv:.7g}, max abs crossing deviation {float(max_cross):.7g} K")
    print("Prefix sign count discrepancies", disagreement)
    print(
        "Absent",
        [
            (r["method"], r["pressure_atm"])
            for r in main
            if r["peak_status"] == "absent"
        ],
    )
    print(
        "Unique crossings",
        len(cross),
        "range",
        min(r["cross_K"] for r in cross),
        max(r["cross_K"] for r in cross),
    )
    for tag, allr in [("selected", main), ("secondary", extra)]:
        for m in ("bspline", "chebyshev", "rbf", "all"):
            for center in ("raw", "cut"):
                rows = [
                    r
                    for r in allr
                    if r.get("center") == center and (m == "all" or m == r["method"])
                ]
                print(
                    tag,
                    m,
                    center,
                    len(rows),
                    dict(Counter(r["order"] for r in rows)),
                    *(
                        (
                            key,
                            dict(Counter(r[key + "_status"] for r in rows)),
                            sum(r[key + "_extra_bins_lb"] > 0 for r in rows),
                        )
                        for key in ("narrow", "wide")
                    ),
                )


if __name__ == "__main__":
    main()
