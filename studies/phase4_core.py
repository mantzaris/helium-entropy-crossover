"""Shared input, provenance and table helpers. No component executes viewer code."""

import os, sys, gzip, base64, csv, hashlib, json, zipfile, re, tarfile, time
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd

S = Path(__file__).resolve().parent
ROOT = S.parent
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
R = Path(
    os.getenv("P4_INPUT", ROOT / "plan2/ExtraExperiments/Helium-4_pressure_update")
)
H = R / "pressure"
C = R / "controls"
U = Path(os.getenv("HELIUM_UPSTREAM", ROOT / ".external/rafael-helium"))
VIEW = Path(
    os.getenv(
        "HELIUM_VIEWER",
        Path.home()
        / "Documents/Latex/RafaelDomenikosResearch/concepts/histogram_pressure_temperature.html",
    )
)
V = R / "histograms/Histogram_explorer.html"
P4 = Path(os.getenv("P4_OUT", S))
SCR = Path(os.getenv("P4_SCRATCH", ROOT / "runs/phase4/private"))
M = P4 / "mathematics/phase4"
P = P4 / "physics/phase4"
FAMILIES = ["bspline", "chebyshev", "rbf"]
N = 1930
W = 1 / 64
PRESS = [10, 100, 200, 250] + list(range(300, 2001, 100))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def save(base, name, rows):
    p = base / "results" / (name + ".csv")
    p.parent.mkdir(exist_ok=True, parents=True)
    df = pd.DataFrame(rows)
    assert len(df) > 0 and all("Unnamed" not in k for k in df.columns)
    tmp = p.with_suffix(".tmp")
    df.to_csv(tmp, index=False, float_format="%.17g")
    tmp.replace(p)
    return df


def dump(p, obj):
    p.parent.mkdir(exist_ok=True, parents=True)
    p.write_text(
        json.dumps(
            obj, indent=2, sort_keys=True, allow_nan=False, default=lambda a: a.item()
        )
        + "\n"
    )


def read(f):
    return pd.read_csv(f, float_precision="round_trip")


def data(base, name):
    return read(base / "results" / (name + ".csv"))


def archive(k):
    return U / (
        "occupation_chebyshev_minimum_variation"
        if k == "chebyshev"
        else "occupation_minimum_variation_full"
    )


def path(k):
    return np.load(archive(k) / "paths" / f"w00625_zero_{k}.npz", allow_pickle=False)


def ref():
    return np.load(archive("rbf") / "source/inputs/w00625_zero.npz", allow_pickle=False)


def statecols(d):
    d = d.copy()
    d["P"] = np.rint(d.P_atm * 100).astype(int)
    d["t"] = np.rint(d.T_K * 100).astype(int)
    return d


def scores():
    return statecols(read(H / "scores_and_betas.csv")).sort_values(["P", "method", "t"])


def decode(f):
    b = f.read_bytes()
    d = json.loads(b.split(b"const D=", 1)[1].split(b";", 1)[0])
    raw = gzip.decompress(
        base64.b64decode(
            b.split(b'application/octet-stream">', 1)[1].split(b"</script>", 1)[0]
        )
    )
    return (
        d,
        np.frombuffer(raw, "<f8").reshape(len(d["P"]), len(d["T"]), d["nq"]),
        hashlib.sha256(raw).hexdigest(),
    )


@lru_cache(None)
def curves():
    d, x, h = decode(V)
    assert np.array_equal(np.rint(np.array(d["P"]) * 100).astype(int), PRESS)
    assert np.allclose(d["q"], np.arange(121) / 40, rtol=0, atol=1e-14) and np.allclose(
        d["T"], np.arange(10, 211) / 100, rtol=0, atol=1e-14
    )
    assert (
        d["width"] == W
        and d["nbins"] == N
        and (x[:, :, 0] == 0).all()
        and (x[:, :, 1:] > 0).all()
        and np.isfinite(x).all()
        and x.max() < N * W
    )
    return np.array(d["q"]), x


def curve(p, t):
    q, x = curves()
    return q, x[PRESS.index(p), t - 10]


def inputs():
    r = R.parent / (R.name + ".zip")
    with zipfile.ZipFile(r) as z:
        members = [k for k in z.namelist() if not k.endswith("/")]
        keys = {str(f.relative_to(R.parent)) for f in R.rglob("*") if f.is_file()}
        assert (
            z.testzip() is None and set(members) == keys and len(members) == len(keys)
        )
        assert all(z.read(k) == (R.parent / k).read_bytes() for k in members)
    checks = [x.split("  ", 1) for x in (R / "SHA256SUMS.txt").read_text().splitlines()]
    assert len(checks) == len(members) - 1 and all(sha(R / k) == v for v, k in checks)
    assert sha(R / "Pressure_brief.pdf") == sha(
        R.parent / "Helium-4_pressure_brief.pdf"
    )
    m = U / "provenance/release_sha256.json"
    manifest = read(ROOT / "data/manifest.csv")
    assert (
        sha(m) == manifest.loc[manifest.locator == m.name, "sha256"].item()
        and sha(VIEW) == manifest.loc[manifest.locator == VIEW.name, "sha256"].item()
    )
    entries = json.loads(m.read_text())["files"]
    assert all(sha(U / k) == v for k, v in entries.items())
    with tarfile.open(U.parent / "upstream.tar.gz") as tar:
        tag = tar.next().name.rsplit("-", 1)[-1]
    assert tag == manifest.loc[manifest.locator == m.name, "source"].item()
    a = json.loads((R / "histograms/data_audit.json").read_text())
    d, x, hash1 = decode(V)
    d0, x0, hash0 = decode(VIEW)
    print("digests", hash1, hash0, flush=True)
    assert a["payload_sha256"] == hash1 and a["original_payload_sha256"] == hash0
    idx = [int(np.argmin(abs(np.array(d0["P"]) - p))) for p in d["P"]]
    assert np.allclose(np.array(d0["P"])[idx], d["P"], rtol=0, atol=1e-13)
    assert np.array_equal(x0[idx], x) and d["q"] == d0["q"] and d["T"] == d0["T"]
    q, _ = curves()
    g = U / "E_qTP_interpolator"
    u = lambda s: np.load(g / (s + ".npy"))
    j = [np.argmin(abs(u("T_vals") - t)) for t in d["T"]]
    assert u("P_vals").item() == 2.5 and u("original_finite_mask")[:, j, 0].all()
    err = float(abs(x[3] - u("E_grid_filled")[:, j, 0].T).max())
    assert err < 1e-10
    comp = []
    for k, expected in json.loads(
        (H / "original_survey/configuration.json").read_text()
    )["source_hashes"].items():
        f = U / k
        got = sha(f) if f.is_file() else ""
        comp.append(
            dict(
                file=k,
                expected_sha256=expected,
                release_sha256=got,
                status="absent"
                if not got
                else "match"
                if got == expected
                else "different",
            )
        )
    save(P, "source_match", comp)
    info = dict(
        archive_sha256=sha(r),
        archive_members=len(members),
        verified_member_checksums=len(checks),
        viewer_sha256=sha(VIEW),
        viewer_payload_sha256=hash0,
        subset_payload_sha256=hash1,
        matching_states=len(idx) * x.shape[1],
        matching_nodes=x.size,
        absolute_node_delta_K=err,
        flat_segments=int((np.diff(x, axis=2) == 0).sum()),
        max_energy_K=float(x.max()),
        upstream_revision=tag,
        upstream_manifest_sha256=sha(m),
        release_files=len(entries),
        inputs_sha256=sha(R / "SHA256SUMS.txt"),
        source_config_sha256=sha(H / "original_survey/configuration.json"),
        phase3_manifest=sha(S / "phase3_manifest.csv"),
        identifiability=sha(ROOT / "results/identifiability.csv"),
        pressure_baseline=sha(S / "physics/results/pressure.csv"),
    )
    for base in [M, P]:
        dump(base / "configs/inputs.json", info)
    print(info)


def maxima(t, y, step):
    t = np.asarray(t)
    y = np.asarray(y, dtype=float)
    i = np.arange(1, len(t) - 1)
    ok = (
        (t[i] >= 30)
        & (t[i] <= 110)
        & (t[i] - t[i - 1] == step)
        & (t[i + 1] - t[i] == step)
    )
    return i[ok & (y[i - 1] < y[i]) & (y[i] > y[i + 1])]


def brackets(t, y, step):
    items = []
    for a, b, l, h in zip(t, t[1:], y, y[1:]):
        if b - a == step and l < 1 <= h:
            items.append(
                dict(
                    lo=int(a),
                    hi=int(b),
                    rlo=l,
                    rhi=h,
                    root=(a + (b - a) * (1 - l) / (h - l)) / 100,
                )
            )
    return items


def height(p):
    low, high = p[:448].max() / W, p[448:640].max() / W
    return low, high, high / low


def cut(p):
    p = p / p.sum()
    a = np.where(p >= 1e-13, p, 0.0)
    return a / a.sum()


def tv(p, q):
    return float(abs(p - q).sum() / 2)


def signedpair(t, c, step):
    if c is None:
        return dict(
            error_mK=np.nan, absolute_mK=np.nan, inside=False, within=False, sign=np.nan
        )
    v = t / 100 - c["root"]
    return dict(
        error_mK=1000 * v,
        absolute_mK=1000 * abs(v),
        inside=bool(c["lo"] <= t <= c["hi"]),
        within=bool(abs(v) <= step / 100 + 1e-12),
        sign=0 if abs(v) < 1e-12 else int(np.sign(v)),
    )


if __name__ == "__main__":
    inputs()
