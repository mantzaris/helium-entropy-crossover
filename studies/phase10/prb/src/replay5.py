"""Run the original full nonlinear search with the SI correction injected before imports.
Called from checkout root. All writers are redirected to a fresh directory.
"""

import os, runpy, subprocess, sys, time
from pathlib import Path

BASE = Path("studies/physics/phase5").resolve()
TASKS = "benchmarks thermal5 cone_test fit5 shell5 catalog5 diagnose5 optimize5 witness5 track5 enclose5 robust5 probe5 frontier5 cross5 curved5".split()


def execute():
    import lab
    import numpy as np

    t, y, _, _ = lab.adopted()
    old = lab.saturation(t)

    # Keep the compressibility contribution intact. Replace the one vapor derivative.
    def corrected(t):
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
        L = 59.83 / 8.314510
        dp = 0.1 * np.exp(12.244 - L / t) * t**2.5 * (L / t**2 + 2.5 / t)
        return t * lab.V * a * (145.14 * 238.3**2 * a + dp)

    assert abs(max(old / y) * 1e6 - 270.2261523) < 1e-6
    assert abs(max(corrected(t) / y) * 1e6 - 264.6337083) < 1e-6
    lab.saturation = corrected
    runpy.run_path(str(BASE / "src" / (sys.argv[2] + ".py")), run_name="__main__")


def run(out):
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=False)
    src = [
        BASE / "src",
        BASE.parent / "phase3/src",
        BASE.parent / "src",
        Path("studies"),
        Path("src"),
        Path("scripts"),
    ]
    env = dict(
        os.environ,
        PYTHONPATH=os.pathsep.join(map(str, src)),
        P5_WORK=str(out / "results"),
        PHASE3_OUT=str(out / "inherited"),
        P5_DB=str(Path("runs/phase5/sources/db").resolve()),
        MKL_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        MPLCONFIGDIR=str(out / "mpl"),
        TMPDIR=str(out),
        P5_ART=str(out / "art"),
        P5_TABLES=str(out / "results"),
    )
    for task in TASKS + ["plates"]:
        t = time.monotonic()
        with (out / (task + ".log")).open("w") as fh:
            p = subprocess.run(
                [sys.executable, "-B", __file__, "one", task],
                env=env,
                stdout=fh,
                stderr=subprocess.STDOUT,
                check=False,
            )
        if p.returncode:
            raise RuntimeError((out / (task + ".log")).read_text()[-1400:])
        print(out.name, task, round(time.monotonic() - t, 2), flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 2:
        execute()
    else:
        run(sys.argv[1])
