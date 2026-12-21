"""Replay only the already-inspected exact archive, in two private external trees."""

from pathlib import Path, PurePosixPath
import hashlib, os, sys, subprocess, zipfile, argparse, json

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = "46bb56107ebe197e7d8cce7150265d8a1024a188df7e24ea4207aca7903c8aa2"
SCRIPTS = {
    "verify.py": "191641bf209dd41646ac520eb1dd43b62920f53a8f324590b0f1fc1d14f95f2d",
    "plots.py": "8e102257bb49c9a02a62c20ac7d1e15f0e08869148315340f76fd639fa010112",
}


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def raster(f):
    return subprocess.check_output(
        ["pdftoppm", "-singlefile", "-scale-to", "1200", "-png", str(f)]
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("zip", type=Path)
    ap.add_argument("dest", type=Path)
    args = ap.parse_args()
    if sha(args.zip) != ARCHIVE:
        raise ValueError("The archive differs from the locally inspected copy")
    d = args.dest.resolve()
    if d.is_relative_to(ROOT):
        raise ValueError("Choose an external private destination")
    d.mkdir(exist_ok=False, parents=True)
    a = d / "untouched"
    b = d / "working"
    a.mkdir()
    b.mkdir()
    with zipfile.ZipFile(args.zip) as z:
        if z.testzip() is not None:
            raise ValueError("CRC error")
        for n in z.namelist():
            p = PurePosixPath(n)
            if (
                len(p.parts) != 2
                or p.parts[0] != "Helium_pressure_checks"
                or p.name in (".", "..")
                or (a / p.name).exists()
            ):
                raise ValueError(n)
            (a / p.name).write_bytes(z.read(n))
            if p.name in SCRIPTS:
                (b / p.name).write_bytes(z.read(n))
    if len(list(a.iterdir())) != 16 or any(sha(b / n) != v for n, v in SCRIPTS.items()):
        raise ValueError("Archive content failed")
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        MPLBACKEND="Agg",
        MPLCONFIGDIR=str(d / "mpl"),
        PYTHONDONTWRITEBYTECODE="1",
    )
    for n in SCRIPTS:
        with (d / (n + ".txt")).open("w") as f:
            subprocess.run(
                [sys.executable, "-B", str(b / n)],
                cwd=ROOT,
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
                check=True,
            )
    results = {f.name: sha(f) == sha(b / f.name) for f in sorted(a.glob("*.csv"))}
    if len(results) != 6 or not all(results.values()):
        raise ValueError(results)
    for k in ("pressure", "mechanism"):
        results[k + "_png_bytes"] = sha(a / (k + ".png")) == sha(b / (k + ".png"))
        results[k + "_pdf_render"] = raster(a / (k + ".pdf")) == raster(
            b / (k + ".pdf")
        )
    (d / "check.json").write_text(json.dumps(results, indent=2) + "\n")
    print(results)


if __name__ == "__main__":
    main()
