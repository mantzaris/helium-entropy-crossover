"""Study-local outputs, tamper-evident receipts, and atomic checkpoints."""

import os, sys, hashlib, time, json, platform, subprocess, resource, io
from pathlib import Path
import numpy as np, pandas as pd, scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / p) for p in ("src", "scripts", "runs/plan2/cone")]


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def git(*a):
    return subprocess.check_output(["git", *a], cwd=ROOT)


def put(p, b):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    t = p.with_suffix(p.suffix + f".{os.getpid()}.tmp")
    t.write_bytes(b if isinstance(b, bytes) else b.encode())
    os.replace(t, p)


def dump(p, obj):
    put(
        p,
        json.dumps(
            obj,
            indent=2,
            sort_keys=True,
            default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o),
        )
        + "\n",
    )


def csv(p, d):
    put(p, pd.DataFrame(d).to_csv(index=False))


def read(n):
    return pd.read_csv(ROOT / "results" / (n + ".csv"))


def seal(p, d):
    if p.exists():
        if json.loads(p.read_text()) != d:
            raise ValueError(
                "Lock mismatch. Preserve existing inputs and document an amendment."
            )
    else:
        dump(p, d)


def filesum(root, items):
    return {str(p.relative_to(root)): digest(p) for p in sorted(items) if p.is_file()}


def setup(name):
    base = ROOT / "studies" / name
    dest = Path(os.environ.get("HELIUM2_OUT", base)).resolve()
    for k in ["results", "figures", "report"]:
        (dest / k).mkdir(parents=True, exist_ok=True)
    return base, dest


def signature(base):
    cfg = base / "configs"
    return dict(
        protocol=digest(cfg / "protocol.json"),
        manifest=digest(ROOT / "data/manifest.csv"),
        original=digest(ROOT / "results/protocol/locked_protocol.json"),
        inventory=digest(ROOT / "results/inventory.csv"),
        source=filesum(
            ROOT,
            [
                ROOT / "results" / s
                for s in (
                    "forced.csv",
                    "reference.csv",
                    "mechanisms.csv",
                    "resolution.csv",
                    "decisions.csv",
                )
            ]
            + list((ROOT / "src/helium_entropy").glob("*.py")),
        ),
    )


def freeze(base):
    f = base / "configs"
    assert (base / "results/fixtures.csv").exists() and (
        base / "results/audit.csv"
    ).exists()
    seal(f / "freeze.json", signature(base))
    print("Frozen", digest(f / "freeze.json"))


def checklock(base):
    assert json.loads((base / "configs/freeze.json").read_text()) == signature(base), (
        "protocol or inherited input changed"
    )


def stage(base, out, tag, fn, resume=False):
    src = filesum(
        ROOT,
        [
            Path(__file__),
            base / "run.py",
            *list((base / "src").glob("*.py")),
            *list((base / "configs").glob("*")),
        ],
    )
    deps = {
        "src": src,
        "tag": tag,
        "dest": str(out),
        "environment": [
            platform.python_version(),
            np.__version__,
            pd.__version__,
            scipy.__version__,
        ],
    }
    key = hashlib.sha256(json.dumps(deps, sort_keys=True).encode()).hexdigest()[:16]
    log = ROOT / "runs/plan2" / base.name / key / (tag + ".json")
    if resume and log.exists():
        rec = json.loads(log.read_text())
        if (
            rec.get("ok")
            and rec["outputs"]
            and all(
                (out / f).exists() and digest(out / f) == v
                for f, v in rec["outputs"].items()
            )
        ):
            print("Verified cached stage", tag, key, flush=True)
            return
    start = time.time()
    rec = {
        **deps,
        "head": git("rev-parse", "HEAD").decode().strip(),
        "diff": hashlib.sha256(git("diff", "HEAD", "--", "studies")).hexdigest(),
        "started": start,
        "ok": False,
    }
    if log.exists():
        put(log.with_suffix("." + str(time.time_ns()) + ".json"), log.read_bytes())
    dump(log, rec)
    try:
        result = fn(out / "results")
        rec["outputs"] = filesum(out, [out / "results" / p for p in result])
        assert len(rec["outputs"]) == len(result)
        rec["ok"] = True
    except BaseException as e:
        rec["error"] = repr(e)
        raise
    finally:
        rec.update(
            seconds=time.time() - start,
            peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            childKiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        )
        dump(log, rec)
        print(
            tag, key, round(rec["seconds"], 2), "s", rec["peakKiB"], "KiB", flush=True
        )


def dispatch(name, audit, fixtures, steps, verify, forecast=None):
    base, out = setup(name)
    a = sys.argv[1]
    flags = sys.argv[2:]
    if a in ["audit", "fixtures"]:
        return stage(base, out, a, dict(audit=audit, fixtures=fixtures)[a])
    if a == "freeze":
        return freeze(base)
    checklock(base)
    if a == "forecast":
        return forecast(base, True)
    if a == "all":
        if forecast and "--synthetic-only" not in flags:
            forecast(base, False)
        for tag, fn, kind in steps:
            if "--synthetic-only" in flags and kind != "synthetic":
                continue
            if "--no-external" in flags and kind == "external":
                continue
            if "--only" in flags and tag not in flags[flags.index("--only") + 1].split(
                ","
            ):
                continue
            stage(base, out, tag, fn, "--resume" in flags)
    elif a == "report":
        from publish import build

        verify(out / "results")
        build(base, out)
    elif a == "verify":
        verify(out / "results")
        if "--reports" in flags:
            from publish import inspect

            inspect(base, out)
    else:
        raise SystemExit(
            "Choose audit, fixtures, freeze, forecast (physics), all, verify or report"
        )
