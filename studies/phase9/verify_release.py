"""From checkout root, export tracked author copies to a new directory and test both build orders."""

import argparse
import csv
import hashlib
import os
import re
import subprocess
import tempfile
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

TRACKS = {"PhysicaA": "physica_a", "Cryogenics": "cryogenics", "JLTP": "normal_density"}
DOCS = ("main", "supplement")
STUDIES = Path("studies/phase9")
ROOTS = [STUDIES, *(Path("papers") / key for key in TRACKS)]
VENDOR = {"sn-jnl.cls", "sn-mathphys-num.bst", "lppl.txt"}
FILES = {
    "main.tex",
    "supplement.tex",
    "references.bib",
    "README.md",
    "main.pdf",
    "supplement.pdf",
}
ENV = dict(os.environ, SOURCE_DATE_EPOCH="1797799711", FORCE_SOURCE_DATE="1")
for key in ("TEXINPUTS", "BSTINPUTS", "BIBINPUTS", "TEXMFOUTPUT"):
    ENV.pop(key, None)


def run(*args, cwd=None):
    proc = subprocess.run(
        args,
        check=False,
        cwd=cwd,
        env=ENV,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if proc.returncode:
        raise RuntimeError(proc.stdout.decode(errors="replace")[-2400:])
    return proc.stdout


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def pack(path, files):
    with ZipFile(path, "x") as archive:
        for dest, src in sorted(files.items()):
            info = ZipInfo(str(dest), date_time=(2026, 12, 20, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            archive.writestr(info, src.read_bytes(), compress_type=ZIP_DEFLATED)
    with ZipFile(path) as archive:
        check(archive.testzip() is None and len(archive.namelist()) == len(files), path)
        for name, src in files.items():
            check(archive.read(str(name)) == src.read_bytes(), name)
    print(path.name, len(files), "members verified", flush=True)


def inspect(pdf):
    first = run("pdftotext", "-layout", "-f", "1", "-l", "1", pdf, "-").decode()
    check(
        first.index("George-Rafael Domenikos") < first.index("Alexander V. Mantzaris"),
        pdf,
    )
    for entry in [
        "georgios.rd@ntu.edu.sg",
        "Alexander.Mantzaris@ucf.edu",
        "Nanyang",
        "University of Central Florida",
    ]:
        check(entry in first, entry)
    text = run("pdftotext", "-layout", pdf, "-")
    check(b"??" not in text, pdf)
    fonts = run("pdffonts", pdf).decode().splitlines()[2:]
    check(
        fonts
        and all(
            re.search(r"\byes\s+(yes|no)\s+(yes|no)\s+\d+\s+\d+\s*$", x) for x in fonts
        ),
        fonts,
    )
    pages = int(re.search(rb"Pages:\s*(\d+)", run("pdfinfo", pdf))[1])
    pixels = run("pdftoppm", "-scale-to", "1420", pdf)
    check(pixels.startswith(b"P6") and len(pixels) > pages * 1000000, pdf)
    return pages, digest(text), digest(pixels)


def build(path, order, ref):
    with tempfile.TemporaryDirectory() as tmp:
        dst = Path(tmp)
        with ZipFile(path) as archive:
            for item in archive.namelist():
                if item not in {"main.pdf", "supplement.pdf"}:
                    archive.extract(item, dst)
        for name in order:
            check(not (dst / (name + ".pdf")).exists(), "stale preview")
            run(
                "latexmk",
                "-norc",
                "-pdf",
                "-latexoption=-no-shell-escape",
                "-halt-on-error",
                "-interaction=nonstopmode",
                name + ".tex",
                cwd=dst,
            )
            for ext in (".log", ".blg"):
                log = (dst / (name + ext)).read_text(errors="replace")
                issues = [
                    line
                    for line in log.splitlines()
                    if re.search(
                        r"Overfull|Warning|undefined|multiply defined|Missing character|Rerun to get|^!",
                        line,
                    )
                ]
                check(not issues, (path, name, issues))
            check(
                inspect(dst / (name + ".pdf")) == ref[name],
                (path, name, "render changed"),
            )
            print(path.stem, name, "clean build and page comparison passed", flush=True)


def project(key, files, out):
    root = Path("papers") / key
    ref = {}
    source = ""
    for name in DOCS:
        tex = (root / (name + ".tex")).read_text()
        for orcid in ("0000-0002-1046-1068", "0000-0002-0026-5725"):
            check(orcid in tex, orcid)
        check(
            not re.search(
                r"\\(?:input|include|write18)\b|/home/|TODO|FIXME|\.\./", tex
            ),
            name,
        )
        source += tex
        ref[name] = inspect(root / (name + ".pdf"))
        print(key, name, *ref[name], flush=True)
    with (root / "review/evidence.csv").open() as f:
        data = list(csv.reader(f))
    check(len(data) == 9 and all(len(row) == 7 for row in data), data)
    for row in data[1:]:
        check(re.search(r"\b" + row[0] + r"\b", source), row[0])
    figs = {f for f in files if f.parent == root / "figures" and f.suffix == ".pdf"}
    check(len(figs) == 4, figs)
    for fig in figs:
        check("{" + fig.stem + "}" in source, fig)
        check(
            fig.read_bytes()
            == (STUDIES / TRACKS[key] / "figures" / fig.name).read_bytes(),
            fig,
        )
    names = FILES | (VENDOR if key == "JLTP" else set())
    members = {Path(n): root / n for n in names}
    members.update({f.relative_to(root): f for f in figs})
    check(set(members.values()) <= set(files), "uncommitted source")
    path = out / (key + ".zip")
    pack(path, members)
    for order in (DOCS, DOCS[::-1]):
        build(path, order, ref)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    out = parser.parse_args().destination.resolve()
    out.mkdir(parents=True, exist_ok=False)
    run("git", "diff", "--exit-code", "HEAD", "--", *ROOTS)
    files = {}
    for item in (
        run("git", "ls-tree", "-r", "--name-only", "-z", "HEAD", "--", *ROOTS)
        .decode()
        .split("\0")
    ):
        if not item or item.endswith("/.gitattributes"):
            continue
        src = Path(item)
        check(
            src.is_file()
            and not src.is_symlink()
            and src.resolve() == Path.cwd() / src,
            src,
        )
        check(
            src.suffix
            in {
                ".md",
                ".txt",
                ".py",
                ".csv",
                ".pdf",
                ".bib",
                ".tex",
                ".json",
                ".sha256",
                ".cls",
                ".bst",
            },
            src,
        )
        if src.suffix == ".pdf":
            check(
                src.parent.name == "figures"
                or (src.parent in ROOTS[1:] and src.name in FILES),
                src,
            )
        files[src] = src
    for key in TRACKS:
        project(key, files, out)
    pack(out / "Phase-9-private-author-review.zip", files)
    with (out / "SHA256SUMS.txt").open("x") as summary:
        for path in sorted(out.glob("*.zip")):
            print(digest(path.read_bytes()), path.name, sep="  ", file=summary)
    print(run("sha256sum", "-c", "SHA256SUMS.txt", cwd=out).decode())


if __name__ == "__main__":
    main()
