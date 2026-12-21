"""Run at repository root, always with a new destination."""

import os, sys, subprocess, time, argparse
from pathlib import Path

here = Path(__file__).resolve().parent
pipelines = {
    "physica_a": ["reproduce", "mechanism", "controls", "envelope", "certify"],
    "cryogenics": ["reproduce", "paths", "design", "bounds"],
    "normal_density": ["reproduce", "restrict", "bound"],
}
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("track", choices=["all", *pipelines])
ap.add_argument("destination", type=Path)
ap.add_argument("--test-only", action="store_true")
args = ap.parse_args()
for k, pipeline in pipelines.items():
    if args.track not in ("all", k):
        continue
    root = here / k
    target = args.destination.resolve() / k
    rows = target / "results"
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONPATH=os.pathsep.join(
            map(str, [root / "src", here / "shared", Path("src").resolve()])
        ),
        TRACK_OUTPUT=str(target),
    )

    def call(*args):
        start = time.monotonic()
        subprocess.run([sys.executable, "-B", *args], check=True, env=env)
        print(
            k,
            Path(args[0]).name,
            round(time.monotonic() - start, 2),
            "seconds",
            flush=True,
        )

    if not args.test_only:
        rows.mkdir(exist_ok=False, parents=True)
        env["MPLCONFIGDIR"] = str(args.destination.resolve() / "mplcache")
        for job in pipeline:
            call(root / "src" / (job + ".py"), rows)
        call(root / "src/figures.py", target)
    call("-m", "pytest", "-q", "-p", "no:cacheprovider", root / "tests")
