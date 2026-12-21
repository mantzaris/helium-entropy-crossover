"""Build an allowlisted, reproducible local review ZIP. Run in a verified checkout."""

from pathlib import Path, PurePosixPath
import os, sys, argparse, subprocess, zipfile, hashlib, re
from legacy import bases, derived, script, studies, root, here, sha
from verify import checksha


def git(*a):
    return subprocess.check_output(["git", *a], cwd=root)


def pathset():
    paths = {
        root / "LICENSE",
        studies / "common.py",
        studies / "charts.py",
        studies / "phase3_common.py",
    }
    regions = [here]
    for s in ["physics", "mathematics"]:
        pf = studies / s / "phase6"
        checksha(pf, "MANIFEST.sha256", True)
        regions.append(pf)
        paths.add(
            pf.parent
            / "results"
            / ("PHYS_claims.csv" if s == "physics" else "MATH_claims.csv")
        )
    for r in regions:
        for name in (
            git("ls-files", "-z", "--", str(r.relative_to(root))).decode().split("\0")
        ):
            if name:
                paths.add(root / name)
    for b, i in bases():
        paths.add(script(b, i))
        paths.update(derived(b))
        paths.add(next((b / "results").glob("*_claims.csv")))
        for p in (b / "figures").glob("*/metadata.json"):
            k = p.parent.name
            paths.update(
                [
                    p,
                    p.parent / (k + ".pdf"),
                    p.parent / (k + ".png"),
                    p.parent / "points.csv",
                ]
            )
    for p in [
        "mathematics/phase3/results/regimes.csv",
        "mathematics/phase4/results/majorization.csv",
        "physics/phase4/results/peaks.csv",
        "physics/phase5/results/independent_thermal.csv",
        "physics/phase5/results/benchmark_absolute.csv",
        "physics/phase5/results/interval_checks.csv",
        "physics/phase5/results/pressure_LOO.csv",
        "physics/phase5/results/robust.json",
    ]:
        paths.add(studies / p)
    return sorted(paths)


def collect():
    assert git("branch", "--show-current").strip() == b"main"
    assert not git("status", "--porcelain", "--", "studies", "LICENSE").strip()
    files = pathset()
    names = {p.relative_to(root).as_posix() for p in files}
    tracked = set(git("ls-files", "-z").decode().split("\0"))
    assert names <= tracked, names - tracked
    results = {}
    for p in files:
        rel = p.relative_to(root)
        assert p.is_file() and not p.is_symlink() and p.resolve() == p
        assert p.name == "LICENSE" or p.suffix in {
            ".md",
            ".py",
            ".csv",
            ".json",
            ".tex",
            ".bib",
            ".sha256",
            ".pdf",
            ".png",
            ".txt",
            ".sh",
        }
        assert all(
            not x.startswith(".")
            and x not in {"private", "runs", "plan2", "__pycache__", "local", "inputs"}
            for x in rel.parts
        )
        data = p.read_bytes()
        if p.suffix not in {".png", ".pdf"}:
            text = data.decode("utf-8")
            assert not re.search(
                r"/(?:home|Users)/|file:/{3}|-----BEGIN [A-Z ]*PRIVATE KEY|gh[pousr]_[A-Za-z0-9]{24,}",
                text,
            ), rel
        results[rel.as_posix()] = data
    commit = git("rev-parse", "HEAD").decode().strip()
    results["OPEN_ME.md"] = f"""# Phase 6 · Helium research verification

[Start with the joint index](studies/phase6/README.md) · [Author decisions](studies/phase6/AUTHOR_DECISIONS.md) · [All figures](studies/phase6/FIGURES.md)

| Paper | Author record | Technical record | Evidence |
|---|---|---|---|
| PRB | [Report](studies/physics/phase6/report/PRB_RESEARCH_REPORT.pdf) | [Appendix](studies/physics/phase6/report/PRB_TECHNICAL_APPENDIX.pdf) | [Review package](studies/physics/phase6/README.md) |
| PRE | [Report](studies/mathematics/phase6/report/PRE_RESEARCH_REPORT.pdf) | [Appendix](studies/mathematics/phase6/report/PRE_TECHNICAL_APPENDIX.pdf) | [Review package](studies/mathematics/phase6/README.md) |

This is an author-review snapshot of local main at {commit}. Shared data do not represent independent experiments. Raw and restricted inputs, private audits, history and environments are excluded. The [software license](LICENSE) does not grant rights over outside data or articles.

From this directory, verify the inventory and then reproduce the evidence checks and scientific graphics. A matching runtime is required for byte comparisons. See [environment and commands](studies/phase6/VERIFICATION.md).

~~~sh
sha256sum --quiet -c SHA256SUMS
python -B studies/phase6/verify.py both --rebuild
~~~

Do not infer authority for a public push or submission from this local export.
""".encode()
    results["SHA256SUMS"] = "".join(
        hashlib.sha256(data).hexdigest() + "  " + name + "\n"
        for name, data in sorted(results.items())
    ).encode()
    return results


def export(dest):
    dest = dest.resolve()
    assert not dest.is_relative_to(root) and dest.is_dir()
    output = dest / "Phase-6.zip"
    receipt = dest / "Phase-6.zip.sha256"
    if output.exists() or receipt.exists():
        raise FileExistsError("Use a fresh destination")
    files = collect()
    with zipfile.ZipFile(
        output, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=8
    ) as z:
        for name, blob in sorted(files.items()):
            p = PurePosixPath("Phase-6") / name
            assert not p.is_absolute() and ".." not in p.parts
            meta = zipfile.ZipInfo(str(p), (2026, 12, 19, 0, 0, 0))
            meta.create_system = 3
            meta.external_attr = 0o100644 << 16
            z.writestr(meta, blob, compress_type=zipfile.ZIP_DEFLATED, compresslevel=8)
    with zipfile.ZipFile(output) as z:
        assert z.testzip() is None and len(z.namelist()) == len(files)
        for name, blob in files.items():
            assert z.read("Phase-6/" + name) == blob
    with receipt.open("x") as r:
        r.write(sha(output) + "  " + output.name + "\n")
    print(
        "Verified ZIP", len(files), "files", output.stat().st_size, "bytes", sha(output)
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "destination",
        type=Path,
        help="existing empty output directory outside the checkout",
    )
    export(parser.parse_args().destination)
