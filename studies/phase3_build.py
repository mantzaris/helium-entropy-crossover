"""Deterministic PDF compilation and checks, independent of restricted inputs."""

from pathlib import Path
import os, sys, subprocess, shutil

root = Path(__file__).resolve().parent.parent
study = sys.argv[1]
assert study in ("mathematics", "physics")
prefix = "MATH" if study == "mathematics" else "PHYSICS"
base = root / "studies" / study / "phase3"
out = Path(os.getenv("P3_ART", base))
build = root / "runs" / "phase3" / "typeset" / study
build.mkdir(parents=True, exist_ok=True)
(out / "report").mkdir(exist_ok=True, parents=True)
env = dict(
    os.environ, SOURCE_DATE_EPOCH="1797638400", FORCE_SOURCE_DATE="1", MPLBACKEND="Agg"
)
if "--text" not in sys.argv:
    subprocess.run(
        [sys.executable, str(base / "src/plots.py")], check=True, cwd=root, env=env
    )
for d in [base / "report/src", base / "derivations"]:
    for p in d.glob("*"):
        if p.suffix in (".tex", ".bib"):
            shutil.copyfile(p, build / p.name)
figdir = build / "figures"
if figdir.is_symlink():
    figdir.unlink()
figdir.symlink_to((out / "figures").resolve(), target_is_directory=True)


def run(cmd):
    j = subprocess.run(
        cmd, cwd=build, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT
    )
    if j.returncode:
        raise RuntimeError(j.stdout.decode(errors="replace")[-1400:])


for code, title in [
    ("research", "RESEARCH_REPORT"),
    ("technical", "TECHNICAL_APPENDIX"),
]:
    cmd = [
        "pdflatex",
        "-no-shell-escape",
        "-halt-on-error",
        "-interaction=nonstopmode",
        code + ".tex",
    ]
    run(cmd)
    if code == "technical":
        run(["bibtex", code])
    run(cmd)
    run(cmd)
    log = (build / (code + ".log")).read_text(errors="replace")
    issues = [
        s
        for s in log.splitlines()
        if "Overfull" in s or "undefined" in s or "Missing character" in s
    ]
    if issues:
        raise ValueError(issues[:15])
    f = out / "report" / (prefix + "_FINAL_" + title + ".pdf")
    shutil.copyfile(build / (code + ".pdf"), f)
    txt = subprocess.check_output(["pdftotext", str(f), "-"]).decode().strip()
    pages = txt.split("\f")
    print(
        f.name,
        len(pages),
        len(txt.split()),
        [(i + 1, len(z)) for i, z in enumerate(pages) if len(z) < 350],
    )
    assert "??" not in txt and len(pages) > 6
    info = subprocess.check_output(["pdffonts", str(f)]).decode()
    assert "Type 3 " not in info and all("yes" in z for z in info.splitlines()[2:])
    run(["pdftoppm", "-scale-to", "1020", "-png", str(f), str(build / code)])
