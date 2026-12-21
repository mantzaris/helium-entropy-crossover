"""Run from checkout root with the local interpreter. Always use a new destination."""

from pathlib import Path
import argparse
import hashlib
import os
import sys
import subprocess
import time

HERE = Path("studies/phase10")
OLD = Path("studies/phase9")
REF = "35d975efcc76b03c3326f599ed7ff5c489010770"
TRACKS = ["physica_a", "normal_density", "cryogenics"]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def frozen(path):
    if str(path).startswith(("runs/", ".external/")):
        return path.read_bytes()
    return subprocess.check_output(["git", "show", f"{REF}:{path}"])


def baseline(dest):
    for listing in [
        OLD / "baseline.sha256",
        OLD / "previews.sha256",
        HERE / "papers.sha256",
        HERE / "dependencies.sha256",
    ]:
        lines = listing.read_text().splitlines()
        for entry in lines:
            want, filename = entry.split("  ", 1)
            path = Path(filename)
            if listing.name == "dependencies.sha256":
                data = path.read_bytes()
            else:
                data = frozen(path)
            if sha(data) != want:
                raise ValueError((listing, path))
        print(listing, len(lines), "verified", flush=True)
    # The frozen table test must see its own six TeX documents and result tables.
    for name in ("PhysicaA", "JLTP", "Cryogenics"):
        for doc in ("main", "supplement"):
            f = Path("papers") / name / (doc + ".tex")
            (dest / f).parent.mkdir(parents=True, exist_ok=True)
            (dest / f).write_bytes(frozen(f))
    for f in [OLD / "check_tables.py", *OLD.glob("*/results/*.csv")]:
        (dest / f).parent.mkdir(parents=True, exist_ok=True)
        (dest / f).write_bytes(frozen(f))
    call(OLD / "check_tables.py", cwd=dest)


def call(*args, cwd=None):
    start = time.monotonic()
    subprocess.run([sys.executable, "-B", *args], cwd=cwd, check=True)
    print("Took", round(time.monotonic() - start, 2), "s", *args, flush=True)


def generate(out):
    call(HERE / "prb/src/replay5.py", out / "prb/p5")
    call(HERE / "prb/src/fixed.py", out / "prb/fixed")
    call(HERE / "prb/src/check.py", out / "prb/independent")
    call(HERE / "prb/src/trace.py", out / "prb/trace")
    call(OLD / "run.py", "all", out / "phase9")
    call(HERE / "physica_a/src/compare.py", out / "physica_a")
    call(HERE / "normal_density/src/partition.py", out / "normal_density")
    call(HERE / "cryogenics/src/pulse.py", out / "cryogenics")


def pairs():
    for d in ("p5", "fixed", "independent", "trace"):
        path = HERE / "prb/results" / d
        target = Path("prb") / d
        if d in ("p5", "fixed"):
            target = target / "results"
        for f in path.glob("*"):
            if f.is_file():
                yield f, target / f.name
    folder = HERE / "prb/figures"
    for f in folder.glob("*/*"):
        target = Path(
            "prb/p5/art" if f.parent.name.startswith("PHYS-P5") else "prb/fixed"
        )
        yield f, target / "figures" / f.relative_to(folder)
    for study in (HERE, OLD):
        for k in TRACKS:
            for name in ("results", "figures"):
                for f in (study / k / name).glob("*"):
                    if f.is_file():
                        prev = study == OLD or f.name == "certificate.csv"
                        yield (
                            f,
                            (Path("phase9") if prev else Path()) / k / name / f.name,
                        )


def compare(paths, dest):
    lines = []
    for original, target in sorted(pairs()):
        digest = sha(original.read_bytes())
        for tree in paths:
            other = tree / target
            if sha(other.read_bytes()) != digest:
                raise ValueError((other, original))
        lines.append(f"{digest}  {original}\n")
    (dest / "matched.sha256").write_text("".join(lines))
    print(
        len(lines),
        "reference files matched in each of",
        len(paths),
        "trees",
        flush=True,
    )


def main():
    if not __debug__:
        raise RuntimeError("Do not disable Python assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("destination", type=Path)
    ap.add_argument(
        "--compare",
        nargs="+",
        type=Path,
        help="inspect prior complete runs instead of generating a new tree",
    )
    ap.add_argument(
        "--portable",
        action="store_true",
        help="also run the separate portable integer verifier",
    )
    ap.add_argument(
        "--packages",
        action="store_true",
        help="also build the release archives from committed files",
    )
    args = ap.parse_args()
    out = args.destination.resolve()
    out.mkdir(parents=True, exist_ok=False)
    os.environ.update(
        PYTHONDONTWRITEBYTECODE="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        MPLCONFIGDIR=str(out / "mpl"),
        PYTHONPATH=str(Path("src").resolve()),
    )
    baseline(out / "historical")
    call(
        "-m",
        "pytest",
        "-q",
        "-p",
        "no:cacheprovider",
        "tests/test_physics.py",
        "tests/test_edges.py",
        "tests/test_extensions.py",
        "studies/physics/phase5/tests",
        "studies/physics/phase6/tests",
    )
    if not args.compare:
        generate(out / "generated")
    else:
        call(OLD / "run.py", "all", OLD, "--test-only")
    compare(args.compare or [out / "generated"], out)
    call("-m", "pytest", "-q", "-p", "no:cacheprovider", HERE / "tests")
    if args.portable:
        call(HERE / "physica_a/src/verify_arrays.py", "runs/phase4/private")
    if args.packages:
        call(HERE / "verify_release.py", out / "exports")


if __name__ == "__main__":
    main()
