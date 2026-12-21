"""Build both reports from sealed study data with no dependence on private spectra."""

from common import *
import shutil, re


def inspect(base, out):
    from program import tag

    ix = pd.read_csv(out / "results" / f"{tag}_figures.csv")
    for f in ix.figure:
        d = out / "figures" / f
        meta = json.loads((d / "metadata.json").read_text())
        for p, h in meta["files"].items():
            assert digest(d / p) == h
        for p, h in meta["inputs"].items():
            assert digest(out / "results" / (p + ".csv")) == h
        assert set(pd.read_csv(d / "points.csv").panel) == set("ABCD")
    claims = pd.read_csv(out / "results" / f"{tag}_claims.csv")
    assert set(claims.figure) <= set(ix.figure) and not claims.isna().any().any()
    for f in claims.table:
        assert (out / "results" / f).is_file()
    for title in ["FINDINGS_REPORT", "TECHNICAL_APPENDIX"]:
        pdf = out / "report" / f"{'PHYSICS' if tag == 'PHYS' else tag}_{title}.pdf"
        s = subprocess.check_output(["pdftotext", str(pdf), "-"]).decode()
        pages = s.strip().split("\f")
        assert (
            len(pages) >= 6
            and "??" not in s
            and all(len(p.strip()) >= 220 for p in pages)
        )
        info = subprocess.check_output(["pdffonts", str(pdf)]).decode()
        assert "Type 3 " not in info and all("yes" in z for z in info.splitlines()[2:])
        print(pdf.name, len(pages), "pages", len(s.split()), "words", digest(pdf)[:12])


def build(base, out):
    from program import tag, macros
    from graphics import gallery

    if base != out:
        p = f"{tag}_claims.csv"
        put(out / "results" / p, (base / "results" / p).read_bytes())
    gallery(out)
    builddir = ROOT / "runs/plan2" / base.name / "typeset"
    builddir.mkdir(parents=True, exist_ok=True)
    r = out / "results"
    src = base / "report/src"
    values = macros(r)
    nums = "".join(
        "\\newcommand{\\" + k + "}{" + str(v) + "}\n" for k, v in values.items()
    )
    put(builddir / "numbers.tex", nums)
    put(out / "report/src/numbers.tex", nums)
    for k in ["common.tex", "findings.tex", "technical.tex", "references.tex"]:
        shutil.copyfile(src / k, builddir / k)
    for p in (base / "derivations").glob("*.tex"):
        shutil.copyfile(p, builddir / p.name)
    if (builddir / "figures").is_symlink() and (builddir / "figures").resolve() != (
        out / "figures"
    ).resolve():
        (builddir / "figures").unlink()
    if not (builddir / "figures").exists():
        (builddir / "figures").symlink_to(
            (out / "figures").resolve(), target_is_directory=True
        )
    for code, title in [
        ("findings", "FINDINGS_REPORT"),
        ("technical", "TECHNICAL_APPENDIX"),
    ]:
        for n in range(2):
            j = subprocess.run(
                [
                    "pdflatex",
                    "-no-shell-escape",
                    "-halt-on-error",
                    "-interaction=nonstopmode",
                    code + ".tex",
                ],
                cwd=builddir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                env={
                    **os.environ,
                    "SOURCE_DATE_EPOCH": "1797638400",
                    "FORCE_SOURCE_DATE": "1",
                },
            )
            if j.returncode:
                raise ValueError(j.stdout.decode(errors="replace")[-1400:])
        log = (builddir / (code + ".log")).read_text(errors="replace")
        print([s for s in log.splitlines() if "Overfull" in s or "undefined" in s][:10])
        f = (
            out
            / "report"
            / (("PHYSICS" if tag == "PHYS" else tag) + "_" + title + ".pdf")
        )
        put(f, (builddir / (code + ".pdf")).read_bytes())
        subprocess.run(
            ["pdftoppm", "-scale-to", "950", "-png", str(f), str(builddir / code)],
            check=True,
        )
    inspect(base, out)
