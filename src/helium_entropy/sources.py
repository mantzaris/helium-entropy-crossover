"""Read-only, fail-closed adapters. No script in the viewer is evaluated."""

from pathlib import Path
import hashlib, os, gzip, base64, json
from functools import lru_cache
import numpy as np
import pandas as pd

ROOT = Path(
    os.getenv(
        "HELIUM_SOURCE_ROOT", Path.home() / "Documents/Latex/RafaelDomenikosResearch"
    )
)
VIEW = Path(
    os.getenv("HELIUM_VIEWER", ROOT / "concepts/histogram_pressure_temperature.html")
)
AUDIT = Path(os.getenv("HELIUM_AUDIT", ROOT / "mynotes/Helium_merit_checks"))
UP = Path(os.getenv("HELIUM_UPSTREAM", ".external/rafael-helium"))
REV = "601f6a6472ff1352e9b9ebb0dae6ba6842c641d9"
DIGEST = "f52409d29366f9e25dc5d28cc62874d3b4e38f04b3fe0a17da1666f12c3f5f1a"
DEV = (10, 250, 500, 1000, 1500, 2000)
TEST = (125, 375, 750, 1250, 1750)
TEMPS = range(35, 121)
PILOT = (35, 50, 54, 63, 68, 70, 71, 75, 80, 100, 105, 120)
RES = Path("results")
PUBLIC = Path(".external/public")


def sha(f):
    with open(f, "rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def write(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    pd.DataFrame(rows).to_csv(tmp, index=False)
    tmp.replace(path)


def scope(P, split):
    allowed = {"development": DEV, "reserved": TEST, "prediction": TEST}
    if P not in allowed.get(split, ()):
        raise PermissionError((P, split))


@lru_cache(None)
def _decode():
    if sha(VIEW) != DIGEST:
        raise ValueError("Unreviewed viewer")
    b = VIEW.read_bytes()
    d = json.loads(b.split(b"const D=", 1)[1].split(b";", 1)[0])
    for key, expected in zip(
        "PTq",
        [np.arange(10, 2001, 5) / 100, np.arange(10, 211) / 100, np.arange(121) / 40],
    ):
        np.testing.assert_allclose(d[key], expected, rtol=0, atol=1e-12)
    a = gzip.decompress(
        base64.b64decode(
            b.split(b'application/octet-stream">', 1)[1].split(b"</script>", 1)[0]
        )
    )
    if len(a) != 399 * 201 * 121 * 8 or d["nq"] != 121:
        raise ValueError("byte count")
    return np.array(d["q"]), np.frombuffer(a, "<f8").reshape(399, 201, 121)


def curve(P: int, t: int, split="development"):
    scope(P, split)
    if split == "prediction" and t != 35:
        raise PermissionError("only the .35 K spectrum")
    if not 10 <= t <= 210 or (P != 250 and not 35 <= t <= 120):
        raise ValueError(t)
    q, E = _decode()
    y = E[(P - 10) // 5, t - 10]
    if not (np.isfinite(y).all() and y[0] == 0 and min(y[1:]) > 0):
        raise ValueError((P, t))
    return q.copy(), y.copy()


def archive(kind):
    return UP / (
        "occupation_chebyshev_minimum_variation"
        if kind == "chebyshev"
        else "occupation_minimum_variation_full"
    )


def audit():
    q, E = _decode()
    base = UP / "E_qTP_interpolator"
    u = lambda k: np.load(base / (k + ".npy"))
    j = np.array([np.argmin(abs(u("T_vals") - i / 100)) for i in range(10, 211)])
    np.testing.assert_allclose(
        u("T_vals")[j], np.arange(10, 211) / 100, atol=1e-12, rtol=0
    )
    np.testing.assert_allclose(u("q_vals"), q, atol=1e-12)
    assert u("P_vals").item() == 2.5 and u("original_finite_mask")[:, j, 0].all()
    delta = E[48] - u("E_grid_filled")[:, j, 0].T
    assert abs(delta).max() < 1e-10
    print(
        "Decoded",
        E.shape,
        "reference max abs K",
        abs(delta).max(),
        "distinct reference curves",
        len(np.unique(E[48], axis=0)),
    )
    return delta


def manifest():
    entries = [
        (
            VIEW,
            "local viewer",
            "K, atm, inverse angstrom",
            "processed grid, no full mask",
        ),
        (AUDIT / "check_helium.py", "local audit", "SI", "independent calculation"),
        (AUDIT / "comparison.csv", "local comparison", "SI, %", "audit outputs"),
        (UP / "provenance/release_sha256.json", REV, "K, atm", "export checksums"),
        (
            UP / "brooks_donnelly_reference/reference.csv",
            REV,
            "SI and J/g",
            "transcription",
        ),
    ]
    entries += [
        (
            f,
            "2012.09067v1" if "2604" not in f.name else "2604.24802v1",
            "see source headers",
            "paper, supplement or ancillary calculation",
        )
        for f in sorted(PUBLIC.rglob("*"))
        if f.is_file() and f.suffix in (".txt", ".tex", ".pdf", ".gz")
    ]
    write(
        "data/manifest.csv",
        [
            dict(
                source=s,
                locator=f.name,
                sha256=sha(f),
                units=u,
                processing=k,
                redistribution="reference only",
                access="2026-12-18",
            )
            for f, s, u, k in entries
        ],
    )
