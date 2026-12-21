"""Regenerate the independent analysis and external replay in a fresh scratch tree."""

from pathlib import Path
import os, subprocess, sys, tempfile, shutil, hashlib, argparse

base = Path(__file__).resolve().parent
root = base.parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--audit",
    type=Path,
    required=True,
    help="authorized Helium_phase4_author_audit.zip",
)
parser.add_argument("--no-build", action="store_true")
args = parser.parse_args()
assert __debug__ and args.audit.is_file()
os.chdir(root)
work = root / "runs/phase6"
work.mkdir(parents=True, exist_ok=True)
out = Path(tempfile.mkdtemp(dir=work, prefix="restore-M-"))
print("Scratch", out.relative_to(root), flush=True)
results = out / "results"
results.mkdir()
env = dict(
    os.environ,
    PYTHONDONTWRITEBYTECODE="1",
    MPLBACKEND="Agg",
    MPLCONFIGDIR=str(out / "mpl"),
    TMPDIR=str(out),
    M6_OUT=str(results),
    P4_SCRATCH=str(root / "runs/phase4/private"),
    PHASE3_OUT=str(out / "previous"),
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
        "studies/mathematics/phase6/src",
        "runs/plan2/cone",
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
for script in ["spin6.py", "controls6.py", "paths6.py", "exact6.py", "summary6.py"]:
    run(script)
run("spin6.py", "check")
assert check(results) == 24
print("Frozen independent files reproduced", check(results), flush=True)
run("auditM6.py", args.audit, out / "review")
assert check(results) == 28
print("Verified all 28 primary numerical and contextual files", flush=True)
if not args.no_build:
    subprocess.run(
        [sys.executable, str(root / "studies/phase6/build.py"), "PRE"],
        env=env,
        check=True,
    )
    print(
        "Figure components and reports", check(out / "figures") + check(out / "report")
    )
