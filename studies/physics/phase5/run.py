"""One-command calculation in a fresh directory. Does not edit any historical outputs."""

from pathlib import Path
import os, sys, subprocess, time, resource, json, hashlib

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TASKS = [
    "benchmarks",
    "thermal5",
    "cone_test",
    "fit5",
    "shell5",
    "catalog5",
    "diagnose5",
    "optimize5",
    "witness5",
    "track5",
    "enclose5",
    "robust5",
    "probe5",
    "frontier5",
    "cross5",
    "curved5",
]


def run(where):
    src = HERE / "src"
    folder = (ROOT / where).resolve()
    if not folder.is_relative_to((ROOT / "runs/phase5").resolve()) or folder.exists():
        raise ValueError("Choose a new name inside runs/phase5/")
    dest = folder / "tables"
    dest.mkdir(parents=True)
    paths = [
        src,
        HERE.parent / "phase3/src",
        HERE.parent / "src",
        ROOT / "studies",
        ROOT / "src",
        ROOT / "scripts",
    ]
    env = dict(
        os.environ,
        PYTHONPATH=os.pathsep.join(map(str, paths)),
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        P5_WORK=str(dest),
        PHASE3_OUT=str(folder / "inherited_scratch"),
        MPLBACKEND="Agg",
        MPLCONFIGDIR=str(folder / "mpl"),
        PYTHONDONTWRITEBYTECODE="1",
        TMPDIR=str(folder),
    )
    subprocess.run(
        ["sha256sum", "--quiet", "-c", str(HERE / "configs/inputs.sha256")],
        cwd=ROOT,
        check=True,
    )
    t0 = time.monotonic()
    info = []
    for name in TASKS:
        t = time.monotonic()
        print("running", name, round(t - t0, 2), flush=True)
        with (folder / (name + ".txt")).open("w") as f:
            code = subprocess.run(
                [sys.executable, str(src / (name + ".py"))],
                cwd=ROOT,
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
            ).returncode
        info.append(dict(task=name, seconds=time.monotonic() - t, code=code))
        (folder / "timing.json").write_text(json.dumps(info, indent=2) + "\n")
        if code:
            raise RuntimeError(name + " failed, see scratch log")
    elapsed = time.monotonic() - t0
    print(
        "finished",
        len(info),
        round(elapsed, 2),
        resource.getrusage(resource.RUSAGE_CHILDREN),
        flush=True,
    )
    compare(dest)


def compare(dest):
    import numpy as np
    import pandas as pd
    import csv

    expected = {
        f.name
        for f in (HERE / "results").iterdir()
        if f.suffix in [".csv", ".json"]
        and not f.name.startswith(
            ("audit_", "PHYS-P5", "runtime", "reproduction", "validation_inventory")
        )
    }
    expected.update({"PHYS-P5_curved.csv", "PHYS-P5_cubic_compare.csv"})
    found = {f.name for f in dest.iterdir()}
    assert expected == found, (expected - found, found - expected)
    checks = []
    for name in sorted(expected):
        p, q = HERE / "results" / name, dest / name
        same = p.read_bytes() == q.read_bytes()
        err = 0
        if not same:
            if p.suffix != ".csv":
                raise ValueError("parameter difference " + name)
            a, b = [pd.read_csv(f, float_precision="round_trip") for f in (p, q)]
            pd.testing.assert_frame_equal(
                a, b, atol=2e-9, rtol=1e-11, check_exact=False
            )
            v = (
                (a.select_dtypes(include="number") - b.select_dtypes(include="number"))
                .abs()
                .max()
                .max()
            )
            if np.isfinite(v):
                err = float(v)
        checks.append([name, same, err, hashlib.sha256(q.read_bytes()).hexdigest()])
    with (dest.parent / "comparison.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["file", "identical", "max_numeric", "sha256_replay"])
        w.writerows(checks)
    print(
        "Numerical replay",
        sum(int(x[1]) for x in checks),
        "byte-identical of",
        len(checks),
    )


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--compare":
        compare(Path(sys.argv[2]))
    else:
        run(sys.argv[1])
