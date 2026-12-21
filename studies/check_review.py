"""Offline evidence and graphic integrity. No project imports or spectrum access."""

from pathlib import Path
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def readcsv(p):
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def check(tr, tag, rerender):
    study = ROOT / tr
    results = study / "results"
    rows = [r for r in readcsv(ROOT / "replay.csv") if r["study"] == tr]
    expected = {
        p.name
        for p in results.iterdir()
        if p.is_file() and not p.name.startswith(tag + "_")
    }
    assert expected == {r["file"] for r in rows}
    for r in rows:
        p = results / r["file"]
        assert (
            r["original_sha256"] == r["replay_sha256"] == sha(p)
            and r["match"] == "True"
        ), p
    for r in readcsv(ROOT / "render_replay.csv"):
        if r["study"] == tr:
            assert sha(study / r["file"]) == r["sha256"] and r["match"] == "True", r[
                "file"
            ]
    figures = readcsv(results / (tag + "_figures.csv"))
    ids = {r["figure"] for r in figures}
    assert len(ids) == len(figures)
    claims = readcsv(results / (tag + "_claims.csv"))
    assert len(claims) == len({a["ID"] for a in claims})
    for a in claims:
        assert (
            all(a.values()) and a["figure"] in ids and (results / a["table"]).is_file()
        )
    for f in figures:
        d = study / "figures" / f["figure"]
        meta = json.loads((d / "metadata.json").read_text())
        assert meta["dpi"] >= 300 and meta["caption"] == f["caption"]
        for file, digest in meta["files"].items():
            assert sha(d / file) == digest, file
        for file, digest in meta["inputs"].items():
            assert sha(results / (file + ".csv")) == digest, file
        points = readcsv(d / "points.csv")
        assert len(points) == int(f["points"]) and set(
            s["panel"] for s in points
        ) == set("ABCD")
        assert (d / (f["figure"] + ".pdf")).read_bytes().startswith(b"%PDF")
    reports = list((study / "report").glob("*.pdf"))
    assert len(reports) == 2
    if rerender:
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp)
            for src in [study / "report/src", study / "derivations"]:
                for path in src.glob("*.tex"):
                    shutil.copyfile(path, target / path.name)
            shutil.copytree(study / "figures", target / "figures")
            for name, title in [
                ("findings", "FINDINGS_REPORT"),
                ("technical", "TECHNICAL_APPENDIX"),
            ]:
                for _ in range(2):
                    subprocess.run(
                        [
                            "pdflatex",
                            "-no-shell-escape",
                            "-halt-on-error",
                            "-interaction=batchmode",
                            name + ".tex",
                        ],
                        cwd=target,
                        env={
                            **os.environ,
                            "SOURCE_DATE_EPOCH": "1797638400",
                            "FORCE_SOURCE_DATE": "1",
                        },
                        check=True,
                        stdout=subprocess.DEVNULL,
                    )
                compiled = target / (name + ".pdf")
                original = (
                    study
                    / "report"
                    / (("PHYSICS" if tag == "PHYS" else tag) + "_" + title + ".pdf")
                )

                def extract(file):
                    return subprocess.check_output(["pdftotext", str(file), "-"])

                assert extract(compiled) == extract(original), name
                print(original.name, "offline recomposition text matches")
    print(
        tr,
        len(rows),
        "numerical files,",
        len(claims),
        "claims,",
        len(figures),
        "figures and two reports checked",
    )


if __name__ == "__main__":
    for t, s in [("mathematics", "MATH"), ("physics", "PHYS")]:
        check(t, s, "--rebuild" in sys.argv)
