"""Numerical replay. Run each program in its own process to isolate optimizer schedulers."""

import os, sys, subprocess, time
from pathlib import Path

P = Path(__file__).resolve().parent
ROOT = P.parent
cmds = {
    "mathematics": "exact interior validation measurements consolidation equilibria",
    "physics": "reversal diameter diagnostics reconstruct continuous",
}
if __name__ == "__main__":
    d = sys.argv[1]
    cwd = P / d / "phase3"
    env = dict(os.environ)
    for k in [
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "OMP_NUM_THREADS",
    ]:
        env[k] = "1"
    env["PYTHONPATH"] = os.pathsep.join(
        str(ROOT / f) for f in ["studies", "src", "scripts", "runs/plan2/cone"]
    )
    if "--replay" in sys.argv:
        env["PHASE3_OUT"] = str(ROOT / "runs/phase3/replay" / d)
        env["PHASE3_CACHE"] = "replay-cache"
    for k in cmds[d].split():
        started = time.time()
        subprocess.run(
            [sys.executable, "-u", str(cwd / "src" / (k + ".py"))],
            env=env,
            cwd=ROOT,
            check=True,
        )
        print("completed", k, round(time.time() - started, 2), "s", flush=True)
    if "--replay" in sys.argv:
        files = sorted(
            f
            for f in (cwd / "results").glob("*")
            if f.suffix in (".csv", ".json") and "-P3_" not in f.name
        )
        mismatches = []
        for f in files:
            if (
                f.read_bytes()
                != (Path(env["PHASE3_OUT"]) / "results" / f.name).read_bytes()
            ):
                mismatches.append(f.name)
                print("DIFFERENCE", f.name, flush=True)
        print("compared", len(files))
        if mismatches:
            raise SystemExit("Different results: " + str(mismatches))
