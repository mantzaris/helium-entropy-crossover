"""Standalone deterministic report builder for the author records."""

from pathlib import Path
import os, sys, shutil, subprocess, tempfile, re

here = Path(__file__).resolve().parent
root = here.parents[1]


def build(code):
    subject = {"PRB": "physics", "PRE": "mathematics"}[code]
    base = here.parent / subject / "phase6"
    out = Path(os.environ.get("ART6", base)).resolve()
    work = Path(os.environ.get("TEX6", root / "runs/phase6/typeset" / code)).resolve()
    work.mkdir(parents=True, exist_ok=True)
    (out / "report").mkdir(parents=True, exist_ok=True)
    env = dict(
        os.environ,
        SOURCE_DATE_EPOCH="1797638400",
        FORCE_SOURCE_DATE="1",
        MPLBACKEND="Agg",
        PYTHONDONTWRITEBYTECODE="1",
        ART6=str(out),
    )
    env["PYTHONPATH"] = str(here) + os.pathsep + env.get("PYTHONPATH", "")
    if "--text" not in sys.argv:
        subprocess.run(
            [sys.executable, str(base / "src/figures6.py")], env=env, check=True
        )
    for d in [base / "report/src", base / "derivations"]:
        for p in d.glob("*"):
            if p.suffix in [".tex", ".bib"]:
                shutil.copyfile(p, work / p.name)
    for source in [
        base.parent / ("phase" + str(i))
        for i in ([3, 4, 5] if code == "PRB" else [3, 4])
    ] + [out]:
        for p in sorted((source / "figures").glob("*/*.pdf")):
            dest = work / "figures" / p.parent.name
            dest.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, dest / p.name)

    def run(cmd):
        v = subprocess.run(
            cmd, cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT
        )
        if v.returncode:
            raise RuntimeError(v.stdout.decode(errors="replace")[-1300:])

    failed = []
    for k, t in [("research", "RESEARCH_REPORT"), ("technical", "TECHNICAL_APPENDIX")]:
        cmd = [
            "pdflatex",
            "-no-shell-escape",
            "-halt-on-error",
            "-interaction=nonstopmode",
            k + ".tex",
        ]
        run(cmd)
        if "\\bibdata{" in (work / (k + ".aux")).read_text():
            run(["bibtex", k])
            blg = (work / (k + ".blg")).read_text()
            assert "Warning--" not in blg
        run(cmd)
        run(cmd)
        log = (work / (k + ".log")).read_text(errors="replace")
        issues = [
            s
            for s in log.splitlines()
            if any(
                p in s
                for p in (
                    "Overfull",
                    "undefined",
                    "Missing character",
                    "multiply defined",
                    "destination with the same identifier",
                    "Token not allowed",
                )
            )
        ]
        if issues:
            failed.extend([(k, i) for i in issues])
        p = work / (k + ".pdf")
        pages = (
            subprocess.check_output(["pdftotext", "-layout", str(p), "-"])
            .decode()
            .rstrip()
            .split("\f")
        )
        print(k, len(pages), "pages", min(map(len, pages)), "min. chars", flush=True)
        (work / (k + ".txt")).write_text("\f".join(pages))
        if "--inspect" in sys.argv:
            run(["pdftoppm", "-scale-to", "1100", "-png", p.name, k])
        if not issues:
            shutil.copyfile(p, out / "report" / (code + "_" + t + ".pdf"))
    if failed:
        raise ValueError(failed[:25])


if __name__ == "__main__":
    build(sys.argv[1])
