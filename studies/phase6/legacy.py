"""Rebuild prior illustrations from the selected derived inputs. Never writes to a prior study."""

from pathlib import Path
import os, sys, hashlib, json, subprocess, shutil, tempfile

here = Path(__file__).resolve().parent
root = here.parents[1]
studies = root / "studies"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def bases():
    for a in ["physics", "mathematics"]:
        for i in [3, 4, 5] if a == "physics" else [3, 4]:
            yield studies / a / f"phase{i}", i


def derived(b):
    inputs = {}
    for meta in sorted((b / "figures").glob("*/metadata.json")):
        for s, h in json.loads(meta.read_text())["inputs"].items():
            assert s.replace("_", "").isalnum()
            path = b / "results" / (s + ".csv")
            assert sha(path) == h
            inputs[path] = h
    return sorted(inputs)


def script(b, i):
    return b / "src" / ("plates.py" if i == 5 else "plots.py")


def legacy():
    count = plots = inputs = 0
    with tempfile.TemporaryDirectory(prefix="prior-render-") as temp:
        w = Path(temp)
        for b, i in bases():
            out = w / b.parent.name / b.name
            (out / "results").mkdir(parents=True)
            paths = derived(b)
            for v in paths:
                shutil.copyfile(v, out / "results" / v.name)
            inputs += len(paths)
            env = dict(
                os.environ,
                PYTHONDONTWRITEBYTECODE="1",
                SOURCE_DATE_EPOCH="1797638400",
                OPENBLAS_NUM_THREADS="1",
                OMP_NUM_THREADS="1",
                NUMEXPR_NUM_THREADS="1",
                MKL_NUM_THREADS="1",
                MPLBACKEND="Agg",
                MPLCONFIGDIR=str(w / "mpl"),
                PYTHONPATH=os.pathsep.join(map(str, [here / "plotting", studies])),
                P3_ART=str(out),
                P4_ART=str(out),
                P4_TABLES=str(w),
                P5_ART=str(out),
                P5_TABLES=str(out / "results"),
            )
            subprocess.run(
                [sys.executable, "-B", script(b, i)], cwd=w, env=env, check=True
            )
            for f in (b / "figures").glob("*/metadata.json"):
                d = f.parent
                for name in [
                    d.name + ".pdf",
                    d.name + ".png",
                    "points.csv",
                    "metadata.json",
                ]:
                    p = out / "figures" / d.name / name
                    assert sha(p) == sha(d / name), p.relative_to(w)
                    count += 1
                plots += 1
            print(b.relative_to(root), len(paths), "derived input tables", flush=True)
    assert (plots, count, inputs) == (22, 88, 66)
    print(
        "Earlier figures reproduced",
        plots,
        "components",
        count,
        "derived CSV inputs",
        inputs,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    legacy()
