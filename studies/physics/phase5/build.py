"""Deterministic PDF compilation and checks, independent of restricted inputs."""

from pathlib import Path
import os, sys, subprocess, shutil

base = Path(__file__).resolve().parent
root = base.parents[2]
prefix = "PRB"
out = Path(os.getenv("P5_ART", base)).resolve()
build = Path(os.getenv("P5_TYPESET", root / "runs" / "phase5" / "typeset")).resolve()
build.mkdir(parents=True, exist_ok=True)
(out / "report").mkdir(exist_ok=True, parents=True)
env = dict(
    os.environ, SOURCE_DATE_EPOCH="1797638400", FORCE_SOURCE_DATE="1", MPLBACKEND="Agg"
)
env["PYTHONPATH"] = os.pathsep.join([str(root / "studies"), env.get("PYTHONPATH", "")])
if "--text" not in sys.argv:
    subprocess.run(
        [sys.executable, str(base / "src/plates.py")], check=True, cwd=root, env=env
    )
for d in [base / "report/src", base / "derivations"]:
    for p in d.glob("*"):
        if p.suffix in (".tex", ".bib"):
            shutil.copyfile(p, build / p.name)
figdir = build / "figures"
figdir.mkdir(exist_ok=True)
for material, count in [
    (base.parent / "phase3" / "figures", 5),
    (base.parent / "phase4" / "figures", 3),
    (out / "figures", 6),
]:
    sources = sorted(material.glob("*/*.pdf"))
    assert len(sources) == count, (material, len(sources))
    for f in sources:
        dest = figdir / f.parent.name
        dest.mkdir(exist_ok=True)
        shutil.copyfile(f, dest / f.name)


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
        if "Overfull" in s
        or "undefined" in s
        or "Missing character" in s
        or "multiply defined" in s
    ]
    if issues:
        raise ValueError(issues[:15])
    f = out / "report" / (prefix + "_" + title + ".pdf")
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
