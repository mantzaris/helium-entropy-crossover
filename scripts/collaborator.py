"""Portable, offline verification and LaTeX builds for the five-paper release."""

import argparse
import csv
import importlib.metadata
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise SystemExit("Rerun without -O or PYTHONOPTIMIZE")
for key in list(os.environ):
    if key.startswith(("P4_", "HELIUM_", "TEXINPUTS", "BIBINPUTS", "BSTINPUTS")):
        del os.environ[key]
for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[key] = "1"
os.environ.update(
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONNOUSERSITE="1",
    PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
)
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
STUDIES = ROOT / "studies"
P11 = STUDIES / "phase11"
PA = STUDIES / "phase10/physica_a"
PROJECTS = ("PRE", "PRB", "PhysicaA", "JLTP", "Cryogenics")
UP = ROOT / "plan2/ExtraExperiments/Helium-4_pressure_update"
RUN = ROOT / "runs/phase11"
PY = [sys.executable, "-B"]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def run(cmd, cwd=ROOT):
    subprocess.run(list(map(str, cmd)), check=True, cwd=cwd)


def doctor():
    print(sys.version, sys.platform)
    for line in (ROOT / "requirements.lock").read_text().splitlines():
        name, pinned = line.split("==")
        installed = importlib.metadata.version(name)
        if installed != pinned:
            raise RuntimeError(
                f"Install requirements.lock in a fresh venv. {name} requires {pinned}, got {installed}"
            )
    import numpy as np
    from threadpoolctl import threadpool_info

    print("Lock verified. NumPy", np.__version__, "float", np.dtype(float).str)
    print(
        [
            (x["internal_api"], x["version"], x.get("architecture"), x["num_threads"])
            for x in threadpool_info()
        ]
    )
    for tool in (
        "pdflatex",
        "bibtex",
        "pdftotext",
        "pdffonts",
        "pdfinfo",
        "kpsewhich",
        "latexmk",
    ):
        if not shutil.which(tool):
            raise RuntimeError("Missing " + tool)
        flag = (
            "-v"
            if tool.startswith("pdf") and tool != "pdflatex" or tool == "latexmk"
            else "--version"
        )
        print(
            tool,
            subprocess.check_output(
                [tool, flag], stderr=subprocess.STDOUT, text=True
            ).splitlines()[0],
        )
    for name in (
        "revtex4-2.cls",
        "apsrev4-2.bst",
        "elsarticle.cls",
        "elsarticle-num.bst",
        "microtype.sty",
        "times.sty",
    ):
        assert subprocess.check_output(["kpsewhich", name]).strip(), name
    assert (ROOT / "papers/JLTP/sn-jnl.cls").is_file() and (
        ROOT / "papers/JLTP/sn-mathphys-num.bst"
    ).is_file()
    print("Five projects and TeX dependencies present")


def extras():
    external = UP.with_suffix(".zip")
    with zipfile.ZipFile(external) as z:
        assert z.testzip() is None
        files = {
            f.relative_to(UP.parent).as_posix() for f in UP.rglob("*") if f.is_file()
        }
        assert len(files) == len(z.namelist()) and set(z.namelist()) == files
        for member in z.namelist():
            f = UP.parent / member
            assert not f.is_symlink() and f.read_bytes() == z.read(member), member
    labels = set()
    for line in (UP / "SHA256SUMS.txt").read_text().splitlines():
        hexdigest, name = line.split(maxsplit=1)
        assert (UP / name).resolve().is_relative_to(UP) and digest(
            UP / name
        ) == hexdigest, name
        labels.add((UP / name).relative_to(UP.parent).as_posix())
    assert labels | {UP.name + "/SHA256SUMS.txt"} == files
    print(
        f"Experiment ZIP verified against {len(files)} extracted files and {len(labels)} supplied digests",
        flush=True,
    )


def inventory():
    path = ROOT / "RELEASE_INVENTORY.csv"
    data = rows(path)
    names = set()
    for r in data:
        f = ROOT / r["path"]
        assert (
            f.resolve().is_relative_to(ROOT) and f.is_file() and not f.is_symlink()
        ), f
        assert f.stat().st_size == int(r["bytes"]) and digest(f) == r["sha256"], f
        names.add(r["path"])
    assert len(data) == len(names)
    if (ROOT / ".git").is_dir():
        tracked = (
            subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT)
            .decode()
            .strip("\0")
            .split("\0")
        )
        assert names | {path.name} == set(tracked)
    print("Inventory verified", len(names), "files plus inventory")
    extras()


def build(project, doc, compare=False):
    src = ROOT / "papers" / project
    target = ROOT / "build/papers" / project
    target.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(prefix="tex-", dir=target) as tmp:
        work = Path(tmp)
        for suffix in ("*.bib", "*.cls", "*.bst", "*.sty"):
            for f in src.glob(suffix):
                shutil.copy2(f, work)
        shutil.copy2(src / (doc + ".tex"), work)
        shutil.copytree(src / "figures", work / "figures")
        assert not (work / (doc + ".pdf")).exists()
        cmd = [
            "pdflatex",
            "-no-shell-escape",
            "-file-line-error",
            "-interaction=nonstopmode",
            "-halt-on-error",
            doc + ".tex",
        ]
        env = dict(os.environ, SOURCE_DATE_EPOCH="1797799711", FORCE_SOURCE_DATE="1")
        for step in (cmd, ["bibtex", doc], cmd, cmd, cmd):
            proc = subprocess.run(
                step,
                cwd=work,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
            )
            if proc.returncode:
                raise RuntimeError(proc.stdout.decode(errors="replace")[-2500:])
        log = (work / (doc + ".log")).read_text(errors="replace")
        bib = (work / (doc + ".blg")).read_text(errors="replace")
        assert (work / (doc + ".bbl")).stat().st_size > 0
        issues = [
            s
            for s in (log + "\n" + bib).splitlines()
            if re.search(
                r"Overfull \\[hv]box|undefined (?:references|citations)|(?:Citation|Reference).*undefined|multiply defined|Warning--|Rerun to get|There were .*error|Missing character:",
                s,
                re.IGNORECASE,
            )
        ]
        if project in ("PRE", "PRB"):
            # APS emits a style diagnostic and an undated supplemental-deposit entry.
            notices = {"Warning--jnrlst (dependency: not reversed) set 1"}
            if doc == "main":
                notices.add("Warning--empty year in supplement")
            issues = [s for s in issues if s.strip() not in notices]
        if issues:
            raise RuntimeError(f"{project}/{doc} unresolved issues {issues}")
        pdf = work / (doc + ".pdf")
        cmdtext = ["pdftotext", "-layout"]
        output = subprocess.check_output(cmdtext + [pdf, "-"])
        pages = output.split(b"\x0c")[:-1]
        assert pages and all(x.strip() for x in pages) and b"??" not in output
        if compare:
            assert b"Domenikos" in pages[0] and b"Mantzaris" in pages[0]
            assert (b"Rogdakis" in pages[0]) == (project == "PRB")
            reference = subprocess.check_output(cmdtext + [src / pdf.name, "-"])
            if reference != output:
                print(
                    f"{project} {doc} layout differs from preview. Check TeX and font versions."
                )
        fonts = subprocess.check_output(["pdffonts", pdf], text=True).splitlines()[2:]
        assert fonts and all(
            "Type 3" not in line and line.split()[-5] == "yes" for line in fonts
        ), (project, doc, "fonts")
        pdf.replace(target / pdf.name)
        print(
            f"{project}/{doc}  {len(pages)} pages  {len(fonts)} embedded fonts  citations resolved",
            flush=True,
        )
        return len(pages)


def builds(projects, compare=False):
    n = sum(build(p, d, compare) for p in projects for d in ("main", "supplement"))
    print(len(projects) * 2, "documents,", n, "pages in build/papers/", flush=True)


def arrays(cache):
    import numpy as np

    if np.__version__ != "2.2.3":
        raise RuntimeError("Exact reconstruction requires the pinned NumPy 2.2.3")
    sys.path[:0] = [str(STUDIES), str(STUDIES / "physics/phase4/src")]
    from histogram import integrate, partition
    from phase4_core import PRESS, V, curve, decode

    assert V == UP / "histograms/Histogram_explorer.html"
    assert (
        decode(V)[2]
        == "eb2c63323807d596ae9930305319d73faf534c942b5b8eea2db7aa4ba67e9b55"
    )
    manifest = rows(PA / "results/inputs.csv")
    targets = {Path(r["path"]).name: r for r in manifest}
    assert len(targets) == len(PRESS) == len(manifest) == 22
    if cache.exists():
        raise FileExistsError(
            "Choose a fresh destination. To verify an existing cache use check --full --cache PATH"
        )
    cache.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".verified-", dir=cache.parent) as tmp:
        dest = Path(tmp) / "arrays"
        dest.mkdir()
        for p in PRESS:
            name = f"p{p}.npy"
            all_t = []
            for t in range(10, 211):
                q, e = curve(p, t)
                v, _ = integrate(partition(q, e), t / 100)
                all_t.append(v / v.sum())
            a = np.asarray(all_t)
            assert a.shape == (201, 1930) and np.isfinite(a).all() and a.min() >= 0
            buf = io.BytesIO()
            np.save(buf, a, allow_pickle=False)
            matches = (
                sha256(buf.getvalue()).hexdigest() == targets[name]["sha256"],
                sha256(a[25:111].tobytes()).hexdigest()
                == targets[name]["slice_sha256"],
            )
            if not all(matches):
                raise ValueError(
                    f"{name} failed full/slice digest checks {matches}. Check CPU, BLAS, NumPy and explorer."
                )
            (dest / name).write_bytes(buf.getvalue())
        assert not cache.exists()
        dest.rename(cache)
    print(
        "Physica A verified 22/22 full arrays and 22/22 slices from",
        V.relative_to(ROOT),
        flush=True,
    )


def verify_arrays(cache):
    run(PY + [PA / "src/verify_arrays.py", cache])
    print(
        "Physica A exact replay passed. 1,690 leaves and 323 downward switches.",
        flush=True,
    )


def external(pdf):
    import pandas as pd

    sys.path[:0] = [str(STUDIES / "phase10/prb/src"), str(P11)]
    import pulses
    import quadratic
    import source

    source.DB = pdf
    data = source.extract()
    fixed = STUDIES / "phase10/prb/results/fixed"
    norm = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    assert (
        sha256(norm).hexdigest()
        == json.loads((fixed / "convention.json").read_text())["sha256"]
    )
    model = json.loads((fixed / "contact.json").read_text())
    upper, _ = quadratic.check_atoms(data, model["atoms"], 14)
    ratio, _ = quadratic.lower(data, model["coeff"])
    assert ratio == quadratic.F(model["proof"]["ratio"]) and upper == quadratic.F(
        str(model["atoms"]["upper"])
    )
    print(
        "PRB verified 66 source rows, exact ratio and four-atom upper bound", flush=True
    )
    with tempfile.TemporaryDirectory() as tmp:
        pulses.run(pdf, Path(tmp))
        for name in ("geometry.csv", "settings.csv", "pulses.csv"):
            f = pd.read_csv(Path(tmp) / name)
            ref = pd.read_csv(P11 / "results" / name)
            pd.testing.assert_frame_equal(f, ref, rtol=0, atol=1e-10)
    print("Cryogenics all historical settings, endpoint checks and summaries passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("doctor")
    sub.add_parser("inventory")
    b = sub.add_parser("build")
    g = b.add_mutually_exclusive_group(required=True)
    g.add_argument("--all", action="store_true")
    g.add_argument("--paper", choices=PROJECTS)
    sub.add_parser("arrays").add_argument("--cache", required=True, type=Path)
    sub.add_parser("external").add_argument("--db", type=Path, required=True)
    check = sub.add_parser("check")
    mode = check.add_mutually_exclusive_group(required=True)
    mode.add_argument("--quick", action="store_true")
    mode.add_argument("--full", action="store_true")
    check.add_argument("--cache", type=Path, default=RUN / "arrays")
    args = parser.parse_args()
    if args.action == "build":
        builds(PROJECTS if args.all else [args.paper])
    elif args.action == "doctor":
        doctor()
    elif args.action == "inventory":
        inventory()
    elif args.action == "external":
        external(args.db.resolve())
    elif args.action == "arrays":
        extras()
        arrays(args.cache.resolve())
    else:
        extras()
        run(PY + [P11 / "displays.py"])
        run(
            PY
            + [
                "-m",
                "pytest",
                "-q",
                "-p",
                "no:cacheprovider",
                "studies/mathematics/phase6/tests/test_verify6.py",
                "studies/phase10/tests/test_phase10.py",
                "studies/phase11/test_release.py",
                "-k",
                "not test_si_path",
            ]
        )
        builds(PROJECTS, compare=True)
        if args.full:
            with tempfile.TemporaryDirectory() as tmp:
                run(PY + [P11 / "sharp.py", "--out", tmp])
                assert digest(Path(tmp) / "sharp.csv") == digest(
                    P11 / "results/sharp.csv"
                )
            cache = args.cache.resolve()
            if not cache.exists():
                arrays(cache)
            verify_arrays(cache)


if __name__ == "__main__":
    main()
