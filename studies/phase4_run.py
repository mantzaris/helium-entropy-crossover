"""Generate fresh Phase 4 results and require an exact comparison, never overwrite the study."""

from pathlib import Path
import argparse, os, subprocess, sys, time, resource, json, hashlib

S = Path(__file__).resolve().parent
ROOT = S.parent


def hashfile(f):
    return hashlib.sha256(f.read_bytes()).digest()


def run():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--dest", type=Path, required=True, help="new, non-existent replay directory"
    )
    ap.add_argument(
        "--review",
        type=Path,
        help="external directory with untouched and working copies",
    )
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    if a.workers < 1:
        raise ValueError("workers must be positive")
    dest = a.dest.resolve()
    if dest.is_relative_to(S):
        raise ValueError("use a fresh scratch directory outside studies")
    dest.mkdir(parents=True, exist_ok=False)
    out = dest / "studies"
    paths = [S, ROOT / "src", ROOT / "scripts", ROOT / "runs/plan2/cone"]
    env = dict(
        os.environ,
        PYTHONPATH=os.pathsep.join(map(str, paths)),
        P4_OUT=str(out),
        P4_SCRATCH=str(dest / "private"),
        P4_WORKERS=str(a.workers),
        MPLBACKEND="Agg",
        PYTHONDONTWRITEBYTECODE="1",
    )
    for k in (
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "OMP_NUM_THREADS",
    ):
        env[k] = "1"
    m = "mathematics/phase4/src/"
    p = "physics/phase4/src/"
    jobs = [
        ["phase4_core.py"],
        [p + "histogram.py"],
        [p + "paths.py"],
        [m + "tv_order.py"],
        [m + "fine.py"],
        [m + "independent.py"],
        [m + "crosscheck.py"],
        [p + "controls.py"],
        [p + "windows.py"],
        [m + "envelope.py"],
        [p + "near.py"],
    ]
    if a.review:
        jobs.append(["phase4_compare.py", "--review", str(a.review.resolve())])
    jobs.extend(
        [
            [m + "refit.py", "--workers", str(a.workers), *flags]
            for flags in ([], ["--dense"])
        ]
    )
    jobs.append(["phase4_post.py"])
    stats = []
    for j, job in enumerate(jobs):
        tic = time.monotonic()
        label = str(j).zfill(2) + "_" + Path(job[0]).stem
        log = dest / (label + ".txt")
        with log.open("w") as f:
            cmd = [
                "/usr/bin/time",
                "-o",
                str(dest / (label + ".time")),
                "-f",
                "%e %U %S %M %x",
                sys.executable,
                "-B",
                str(S / job[0]),
                *job[1:],
            ]
            ret = subprocess.run(
                cmd, cwd=ROOT, env=env, stdout=f, stderr=subprocess.STDOUT
            ).returncode
        if ret:
            print(log.read_text()[-1200:])
            raise RuntimeError((job[0], ret))
        wall, user, system, rss, rc = (dest / (label + ".time")).read_text().split()
        stats.append(
            dict(
                name=label,
                wall=round(time.monotonic() - tic, 3),
                user=float(user),
                system=float(system),
                max_rss_KiB=int(rss),
            )
        )
        print(stats[-1], flush=True)
        (dest / "runtime.json").write_text(json.dumps(stats, indent=2) + "\n")
    files = [x.relative_to(out) for x in out.rglob("*") if x.is_file()]
    expected = []
    for k in ("mathematics", "physics"):
        base = S / k / "phase4"
        expected.append((base / "configs/inputs.json").relative_to(S))
        for f in (base / "results").glob("*"):
            if f.name.endswith(("_figures.csv", "_claims.csv")):
                continue
            if not a.review and f.stem in (
                "comparisons",
                "dimension_check",
                "downsampling",
                "dense_fixed",
            ):
                continue
            expected.append(f.relative_to(S))
    assert set(expected) == set(files), set(expected) ^ set(files)
    mismatch = [str(x) for x in files if hashfile(S / x) != hashfile(out / x)]
    if mismatch:
        raise ValueError(("byte mismatch", mismatch))
    print(
        "Byte-identical independent replay",
        len(files),
        "objects. Review audit",
        bool(a.review),
    )


if __name__ == "__main__":
    run()
