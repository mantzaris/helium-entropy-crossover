"""Deterministic local export from reviewed committed blobs. No repository history."""

from pathlib import Path, PurePosixPath
import hashlib
import sys
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[3]
PHYS = "studies/physics/"
BASE = PHYS + "phase5/"
EXTRAS = [
    PHYS + entry
    for entry in (
        "phase3/figures/",
        "phase4/figures/",
        "phase3/literature/data_inventory.csv",
        "phase3/literature/novelty.csv",
        "phase4/literature/extension.md",
        "phase3/results/PHYS-P3_claims.csv",
        "phase4/results/PHYS-P4_claims.csv",
    )
]
ALLOWED = {".py", ".md", ".tex", ".bib", ".sha256", ".json", ".csv", ".png", ".pdf"}


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def sha(x):
    return hashlib.sha256(x).hexdigest()


def package(dest):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert git("branch", "--show-current").strip() == b"main"
    assert git("rev-parse", "--show-toplevel").decode().strip() == str(ROOT)
    assert not git("status", "--porcelain", "--", BASE)
    rev = git("rev-parse", "HEAD").decode().strip()
    head = (
        git("ls-tree", "-r", "--name-only", rev, "--", BASE, *EXTRAS)
        .decode()
        .splitlines()
    )
    files = {}
    for name in head:
        p = PurePosixPath(name)
        assert name.startswith(BASE) or any(
            name == s or (s.endswith("/") and name.startswith(s)) for s in EXTRAS
        )
        assert (
            not p.is_absolute()
            and ".." not in p.parts
            and not any(s.startswith(".") for s in p.parts)
        )
        assert p.suffix.lower() in ALLOWED and "__pycache__" not in p.parts
        raw = git("show", rev + ":" + name)
        if p.suffix not in {".pdf", ".png"}:
            assert not any(
                token in raw
                for token in [
                    b"/ho" + b"me/",
                    b"gh" + b"p_",
                    b"BEGIN " + b"PRIVATE KEY",
                ]
            ), name
        files[name] = raw
    sealed = files[BASE + "MANIFEST.sha256"].decode().splitlines()
    names = set()
    for line in sealed:
        h, n = line.split("  ", 1)
        names.add(BASE + n)
        assert sha(files[BASE + n]) == h, n
    assert names | {BASE + "MANIFEST.sha256"} == {
        n for n in files if n.startswith(BASE)
    }
    files["OPEN_ME.md"] = (
        (
            "# Helium spectral crossover · PRB research record\\n\\n"
            "Local main commit `"
            + rev
            + "`. This snapshot contains research outputs without Git history.\\n\\n"
            "Start with the [decision]("
            + BASE
            + "PRB_DECISION.md), [report]("
            + BASE
            + "report/PRB_RESEARCH_REPORT.pdf) "
            "and [appendix](" + BASE + "report/PRB_TECHNICAL_APPENDIX.pdf). "
            "See [reproduction]("
            + BASE
            + "REPRODUCE.md) for an offline build and the separate input-dependent numerical run. "
            "The earlier physics directories contain selected figure and reference material only. "
            "The experimental inputs and private audit are omitted.\\n\\n"
            "After extraction, run `sha256sum --quiet -c SHA256SUMS` and `python3 -B "
            + BASE
            + "check.py` here.\\n"
        )
        .replace("\\n", "\n")
        .encode()
    )
    files["SHA256SUMS"] = "".join(
        sha(v) + "  " + k + "\n" for k, v in sorted(files.items())
    ).encode()
    with zipfile.ZipFile(
        dest, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as out:
        for k, v in sorted(files.items()):
            info = zipfile.ZipInfo("Phase-5/" + k, (2026, 12, 19, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            out.writestr(info, v, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None and len(z.namelist()) == len(files)
        for k, v in files.items():
            assert z.read("Phase-5/" + k) == v
    print(rev, len(files), sha(dest.read_bytes()), dest.name)


if __name__ == "__main__":
    package(Path(sys.argv[1]).resolve())
