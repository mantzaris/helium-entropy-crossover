"""Regenerate the independent analysis and external replay in a fresh scratch tree."""

from pathlib import Path
import os, subprocess, sys, tempfile, shutil, hashlib, argparse

base = Path(__file__).resolve().parent
root = base.parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--audit", type=Path, required=True, help="authorized Helium_PRB_phase5_review.zip"
)
parser.add_argument("--no-build", action="store_true")
args = parser.parse_args()
assert __debug__ and args.audit.is_file()
os.chdir(root)
work = root / "runs/phase6"
work.mkdir(parents=True, exist_ok=True)
out = Path(tempfile.mkdtemp(dir=work, prefix="restore-B-"))
print("Scratch", out.relative_to(root), flush=True)
results = out / "results"
results.mkdir()
env = dict(
    os.environ,
    PYTHONDONTWRITEBYTECODE="1",
    MPLBACKEND="Agg",
    MPLCONFIGDIR=str(out / "mpl"),
    TMPDIR=str(out),
    B6_OUT=str(results),
    P5_WORK=str(out / "previous"),
    P5_DB=str(root / "runs/phase5/sources/db"),
    PHASE3_OUT=str(out / "historical"),
    ART6=str(out),
    TEX6=str(out / "tex"),
)
for k in [
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
]:
    env[k] = "1"
env["PYTHONPATH"] = os.pathsep.join(
    str(root / d)
    for d in [
        "studies/physics/phase6/src",
        "studies/physics/phase5/src",
        "studies/physics/phase3/src",
        "studies/physics/src",
        "studies",
        "src",
        "scripts",
    ]
)


def run(n, *args):
    subprocess.run(
        [sys.executable, "-B", str(base / "src" / n), *map(str, args)],
        env=env,
        check=True,
    )


def check(d):
    for p in sorted(d.rglob("*")):
        if p.is_file():
            v = base / p.relative_to(out)
            if not v.is_file() or p.read_bytes() != v.read_bytes():
                raise ValueError(f"Difference at {v.name}")
    return len([p for p in d.rglob("*") if p.is_file()])


subprocess.run(
    ["sha256sum", "--quiet", "-c", base / "configs/inputs.sha256"], check=True
)
for script in [
    "heat6.py",
    "contact6.py",
    "windows6.py",
    "physical6.py",
    "spot6.py",
    "repeat6.py",
]:
    run(script)
run("certificate.py", env["P5_DB"])
run("contact6.py", "check", env["P5_DB"])
print("Frozen independent files reproduced", check(results), flush=True)
run("audit6.py", args.audit, out / "review")
shutil.copyfile(
    base.parent / "phase5/results/robust_profile.csv", results / "gaussian_context.csv"
)
assert check(results) == 34
print("Verified all 34 primary numerical and contextual files", flush=True)
if not args.no_build:
    subprocess.run(
        [sys.executable, str(root / "studies/phase6/build.py"), "PRB"],
        env=env,
        check=True,
    )
    print(
        "Figure components and reports", check(out / "figures") + check(out / "report")
    )
