"""Immutable inputs, SI factors and fixed families. No legacy solver imports."""

from pathlib import Path
from functools import lru_cache
import hashlib, json, os, re, subprocess
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_legendre
from scipy.interpolate import PchipInterpolator

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[2]
P3 = HERE.parent / "phase3/results"
P4 = HERE.parent / "phase4/results"
DATA = ROOT / ".external/public/anc"
WORK = ROOT / os.environ.get("P5_WORK", "runs/phase5/main")
DB = ROOT / os.environ.get("P5_DB", "runs/phase5/sources/db")
CFG = json.loads((HERE / "configs/design.json").read_text())
KB = 1.380649e-23
MU = 1.602176634e-25 / KB  # K per microelectronvolt
V = 27.578e-6
FACTOR = V * KB * 1e30 / (2 * np.pi**2)
HB = 6.62607015e-34 / (2 * np.pi)
MASS = 4.002602e-3 / 6.02214076e23
MCOEF = HB**2 * 1e20 / (2 * MASS * KB)
W = 1 / 64
TS = np.arange(35, 86) / 100
SIG = CFG["blur_mK"]


def save(key, rows):
    WORK.mkdir(exist_ok=True, parents=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(WORK / (key + ".csv"), index=False, float_format="%.16g")
    return frame


def dump(key, obj):
    WORK.mkdir(exist_ok=True, parents=True)
    (WORK / (key + ".json")).write_text(
        json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


def sha(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()


@lru_cache(None)
def data():
    ref = pd.read_csv(
        DATA / "DispersionP0allRange.txt",
        header=None,
        skiprows=2,
        sep="\t",
        encoding="latin1",
        na_values=["--", "NAN"],
    )
    assert ref[0].isna().sum() == 1
    q, e, _ = ref.dropna(subset=[0]).to_numpy().T
    raw = DATA / "DispersionAllPressures.txt"
    assert (
        raw.read_text(encoding="utf-16").splitlines()[2].split("\t")[2:4]
        == ["P=0 bar"] * 2
    )
    a = np.genfromtxt(
        raw, encoding="utf-16", skip_header=3, delimiter="\t", usecols=[1, 2, 3]
    )
    mask = np.isfinite(a[:, 1])
    assert (
        np.array_equal(mask, np.isfinite(a[:, 2]))
        and mask.sum() == 1010
        and len(mask) == 1050
    )
    x, y, s = a[mask].T
    assert len(q) == 1727 and q[0] == 0 and q[-1] == 3.6 and min(s) > 0
    assert np.all(np.diff(q) > 0) and np.all(np.diff(x) > 0)
    assert np.array_equal(q[np.searchsorted(q, x)], x)
    return (
        q,
        e * (1000 * MU),
        x,
        y * 1000,
        s * 1000,
    )  # K for prediction, microeV for observations


def landmarks(q, e):
    i = np.flatnonzero((q >= 0.8) & (q <= 1.5))
    m = i[e[i].argmax()]
    return m, m + np.argmin(e[m:])


def nodes(q, e, order=10, limit=0.125, interp=None):
    z, h = rule(order)
    pieces = np.maximum(1, np.ceil(abs(np.diff(e)) / limit).astype(int))
    i = np.repeat(np.arange(len(q) - 1), pieces)
    d = np.diff(q)[i] / pieces[i]
    a = q[i] + (np.arange(len(i)) - np.repeat(np.cumsum(pieces) - pieces, pieces)) * d
    p = (a[:, None] + d[:, None] * z).ravel()
    return (
        p,
        (np.interp(p, q, e) if interp is None else interp(p)),
        (d[:, None] * h).ravel() * p**2,
    )


@lru_cache(None)
def rule(order):
    z, h = roots_legendre(order)
    return (z + 1) / 2, h / 2


def heat(q, e, t=TS, order=10, interp=None):
    p, u, w = nodes(q, e, order, interp=interp)
    t = np.atleast_1d(t)

    # Numerically regular at the acoustic endpoint. Positive Gauss nodes exclude zero.
    def segment(temps):
        x = 0.5 * u[None, :] / temps[:, None]
        return ((x / np.sinh(x)) ** 2) @ (FACTOR * w)

    return np.concatenate([segment(t[i : i + 24]) for i in range(0, len(t), 24)])


def grey(t, v=27.578):
    # Corrected polynomials in volume, independently evaluated in Horner form.
    x = ((-0.027790 * v + 1.7370) * v - 18.077) / t
    a = (2.1847 * v - 96.573) * v + 1084.9
    c = (-2.6693 * v + 125.44) * v - 1476.9
    e = (4.3495 * v - 204.98) * v + 2427.4
    f = -31960 + 3365.4 * v
    return 0.001 * (
        t**3 * (a + t * t * (c + t * t * e))
        + f * (x * x + x + 0.75) * np.exp(-x) / np.sqrt(x)
    )


def saturation(t):
    # Donnelly & Barenghi Tables 1.2 and 17.3, low-T vapor law in sec.17.
    a = (
        np.interp(
            t,
            np.arange(35, 86, 5) / 100,
            [
                0.042,
                0.058,
                0.080,
                0.107,
                0.139,
                0.175,
                0.214,
                0.254,
                0.292,
                0.325,
                0.348,
            ],
        )
        * 1e-3
    )
    l = 59.83 / 8.314510
    p = np.exp(12.2440 - l / t) * t**2.5
    dp = p * (l / t**2 + 2.5 / t)
    return t * V * a * (145.14 * 238.3**2 * a + dp)


@lru_cache(None)
def adopted():
    assert sha(DB) == "c3e03d88b803d36628587638be98e0f3af1e6613b15f81e04eedcc17f3d5442e"
    body = subprocess.check_output(
        ["pdftotext", "-layout", "-f", "23", "-l", "23", str(DB), "-"], text=True
    )
    # Poppler maps superscript minus to 2 in E203 = E-03. Only sub-kelvin rows.
    pat = r"(0\.\d{3} \d{3} \d{3})\s+(\d\.\d{3} \d{2})E2(\d\d)\s+([1-4])\b"
    triples = [
        (float(a.replace(" ", "")), float(b.replace(" ", "") + "e-" + c), int(k))
        for a, b, c, k in re.findall(pat, body)
    ]
    t, v, g = np.array(sorted(triples)).T
    sel = (t >= 0.35) & (t <= 0.85)
    t, v, g = t[sel], v[sel], g[sel].astype(int)
    assert set(g) == {2, 3, 4} and min(t) == 0.351177931 and max(t) == 0.841734070
    assert abs(v[t == 0.700368882][0] - 0.0390665) < 1e-13 and np.all(np.diff(t) > 0)
    widths = np.array([CFG["C_marginal_fraction"][str(k)] for k in g])
    return t, v, widths, g


def basis(q, e):
    i, j = landmarks(q, e)
    x = np.where(q > q[i], (e - e[j]) / 0.06, 0.0)
    cols = [
        0.0015 * e * np.exp(-((q / 0.14) ** 4)),
        0.004 * np.exp(-x / 5) * (q > q[i]),
    ]
    cols.extend(0.0408 * x * np.exp(-x / a) for a in [0.28, 0.65, 1.4, 3.2, 7, 16])
    cols.extend(0.03 / a * x * x * np.exp(-x / a) for a in [0.40, 1.6, 6.0])
    b = np.stack(cols, axis=1)
    d = np.diff(e)
    keep = d != 0
    b /= np.maximum(
        1,
        np.maximum(
            abs(b).max(0) / 0.009,
            abs(np.diff(b, axis=0)[keep] / d[keep, None]).max(0) / 0.70,
        ),
    )
    for k in np.flatnonzero(~keep):
        b[k + 1] = b[k]
    return b


def compensated(q, e, amp, shape=1):
    i, j = landmarks(q, e)
    v = np.where(q > q[i], (e - e[j]) / 0.06, 0.0)
    f = amp * 0.06 * v**shape * np.exp(-v)
    ref = heat(q, e, [0.85])[0]

    def fun(c):
        return heat(q, e + f * (1 - c * v), [0.85])[0] - ref

    c = brentq(fun, 0, 3, xtol=2e-14) if amp else 0.0
    y = e + f * (1 - c * v)
    assert np.array_equal(np.sign(np.diff(y)), np.sign(np.diff(e)))
    return y, c


def residuals(q, e, order=8, interp=None):
    _, _, x, y, s = data()
    t, u, w, g = adopted()
    r = (np.interp(x, q, e) if interp is None else interp(x)) / MU - y
    c = (heat(q, e, t, order, interp) + saturation(t)) / u - 1
    return r, c


def physical(q, e, y):
    d = np.diff(e)
    k = d != 0
    assert (
        e[0] == y[0] == 0
        and min(y[1:]) > 0
        and np.array_equal(np.sign(np.diff(y)), np.sign(d))
    )
    return np.max(abs(y - e)), np.max(abs(np.diff(y - e)[k] / d[k]))


def ladder():
    q, e, x, y, s = data()

    def generate(a):
        return [compensated(q, e, j * a) for j in (1, -1)]

    def d(a):
        (p, _), (m, _) = generate(a)
        return np.linalg.norm(np.interp(x, q, p - m) / MU / s)

    pairs = {}
    for name, n in [("D1", 1), ("D2", 2), ("D4", 4), ("original", None)]:
        amp = brentq(lambda a: d(a) - n, 0, 0.65, xtol=5e-15) if n else 0.65
        (p, c1), (m, c2) = generate(amp)
        pairs[name] = (p, m, dict(amp=amp, cplus=c1, cminus=c2))
    item = next(
        t
        for t in json.loads((P3 / "nonlinear_pairs.json").read_text())
        if t["sigma"] == 0 and t["tol"] == 1e-6
    )
    a = 0.92 * np.array(item["coeff"])
    b = basis(q, e) @ a
    pairs["uniform"] = (e + b, e - b, dict(coeff=a.tolist()))
    return pairs
