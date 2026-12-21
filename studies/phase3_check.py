"""Offline audit of the Phase 3 evidence package. Call with --replay in the research checkout."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from collections import Counter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
KINDS = {"mathematics": ("MATH", 24, 19), "physics": ("PHYS", 26, 17)}
STATUS = {
    "PROVED",
    "NUMERICALLY SUPPORTED",
    "EXPERIMENTALLY SUPPORTED",
    "CONDITIONAL",
    "EXPLORATORY",
    "CONTRADICTED",
    "UNRESOLVED",
}
RECEIPT = HERE / "phase3_manifest.csv"


def check(test, why):
    if not test:
        raise ValueError(why)


def rows(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def kind(rel):
    if rel.startswith("results/") and "-P3_" not in rel:
        return "numeric"
    if (
        rel.startswith("figures/")
        and rel != "figures/use.csv"
        or rel.endswith("_figures.csv")
        or rel.endswith(".pdf")
    ):
        return "render"
    return "support"


def manifest(d):
    base = HERE / d / "phase3"
    for f in sorted(base.rglob("*")):
        rel = f.relative_to(base).as_posix()
        if (
            not f.is_file()
            or "__pycache__" in f.parts
            or any(p.startswith(".") for p in Path(rel).parts)
        ):
            continue
        check(not f.is_symlink(), rel)
        yield dict(
            study=d, path=rel, kind=kind(rel), size=str(f.stat().st_size), sha256=sha(f)
        )


def portable(d):
    k, count, app = KINDS[d]
    base = HERE / d / "phase3"
    tag = k + "-P3"
    res = base / "results"
    src = base / "report/src"
    bib = (src / "library.bib").read_text()
    keys = re.findall(r"@\w+\{(\w+),", bib)
    lit = rows(base / "literature/novelty.csv")
    check(
        len(set(keys)) == len(keys) and set(keys) == {r["bibkey"] for r in lit},
        d + " bibliography crosswalk",
    )
    check(
        all(r["primary_link"] in bib and all(r.values()) for r in lit),
        d + " primary links",
    )
    text = "\n".join(
        f.read_text()
        for f in [
            src / "research.tex",
            src / "technical.tex",
            base / "derivations/proofs.tex",
        ]
    )
    sections = set(re.findall(r"\\topic\{(A\d+[a-z]?) /", text))
    figs = {r["figure"]: r for r in rows(res / (tag + "_figures.csv"))}
    check(
        len(figs) == 5
        and set(figs) == {r["figure"] for r in rows(base / "figures/use.csv")},
        d + " figure list",
    )
    check(
        Counter(re.findall(r"\\fig\{(.*?)\}", text)) == Counter(figs.keys()),
        d + " TeX figure references",
    )
    total = 0
    for id, row in figs.items():
        g = base / "figures" / id
        meta = json.loads((g / "metadata.json").read_text())
        check(
            meta["caption"] == row["caption"]
            and row["caption"] in (g / "README.md").read_text(),
            id + " caption",
        )
        check(
            meta["dpi"] >= 300
            and set(meta["files"]) == {id + ".pdf", id + ".png", "points.csv"},
            id + " formats",
        )
        for path, h in meta["files"].items():
            check(sha(g / path) == h, id + " " + path)
        check(set(row["sources"].split()) == set(meta["inputs"]), id + " sources")
        for n, h in meta["inputs"].items():
            check(sha(res / (n + ".csv")) == h, id + " " + n)
        coords = rows(g / "points.csv")
        check(
            {p["panel"] for p in coords}
            == set("ABCDEF" if id == "PHYS-P3-F01" else "ABCD"),
            id + " panels",
        )
        check(
            len(coords) == int(row["points"])
            and all(
                all(p.values()) and all(math.isfinite(float(p[c])) for c in ("x", "y"))
                for p in coords
            ),
            id + " points",
        )
        total += len(coords)
    claims = rows(res / (tag + "_claims.csv"))
    check(len({r["id"] for r in claims}) == len(claims) == 23, d + " claim count")
    for r in claims:
        check(
            r["status"] in STATUS
            and r["claim"]
            and r["scope_or_limit"]
            and r["assumptions"],
            r["id"],
        )
        check(
            (base / r["evidence"]).is_file()
            and (not r["figure"] or r["figure"] in figs),
            r["id"] + " evidence",
        )
        check(
            set(re.findall(r"A\d+[a-z]?", r["appendix"])) <= sections,
            r["id"] + " appendix",
        )
    for f in base.rglob("*.md"):
        for link in re.findall(r"\]\(([^)]+)\)", f.read_text()):
            if not link.startswith(("https://", "http://", "#")):
                check((f.parent / link.split("#")[0]).exists(), str(f) + " " + link)
    doc = list((base / "report").glob("*.pdf"))
    check(len(doc) == 2, d + " PDF count")
    for f in doc:
        raw = subprocess.check_output(["pdftotext", str(f), "-"]).decode().strip()
        pages = raw.split("\f")
        check(
            "??" not in raw
            and "\ufffd" not in raw
            and all(len(p) > 350 for p in pages),
            f.name + " text",
        )
        check(len(pages) == (app if "APPENDIX" in f.name else 8), f.name + " pages")
        fonts = subprocess.check_output(["pdffonts", str(f)]).decode().splitlines()[2:]
        check(
            fonts
            and all(
                "Type 3 " not in ln
                and re.search(r"\s+yes\s+(?:yes|no)\s+(?:yes|no)\s+\d+\s+\d+\s*$", ln)
                for ln in fonts
            ),
            f.name + " fonts",
        )
    check(
        len([r for r in manifest(d) if r["kind"] == "numeric"]) == count,
        d + " numerical count",
    )
    if d == "mathematics":
        t = rows(res / "summary.csv")
        check(
            sum(int(r["systems"]) for r in t) == 4860
            and sum(float(r["open_pairs"]) for r in t) == 107,
            "matched comparison totals",
        )
        check(
            [
                sum(
                    int(r["unique"])
                    for r in t
                    if r["group"] in ("graph", "path") and r["mode"] == m
                )
                for m in "ABCDEF"
            ]
            == [189, 287, 384, 389, 388, 338],
            "joint counts",
        )
        check(
            all(
                float(r["lower"]) > 0 and float(r["violation"]) < 1e-8
                for r in rows(res / "conic_check.csv")
            ),
            "cone checks",
        )
        exact = json.loads((res / "exact.json").read_text())
        check(
            exact["fixed"] == "1/512"
            and exact["winner"] == "-3/40000"
            and exact["protected"] == "-83/13824",
            "exact values",
        )
        check(
            rows(res / "residual.csv")[0]["fraction"] == "1/160",
            "hidden derivative radius",
        )
        check(
            Counter(r["tag"] for r in rows(res / "spin.csv"))
            == {"protected": 12, "reversal": 72, "open": 2},
            "spin",
        )
    else:
        t = rows(res / "reversal.csv")
        z = rows(res / "crossings.csv")
        c = [
            float(r["delta"])
            for r in t
            if r["case"] == "native"
            and r["k"] == "4"
            and float(r["sigma"]) in (0, 5, 20, 50)
        ]
        check(
            len(t) == 415
            and len(z) == 25
            and [round(x, 5) for x in c] == [31.45672, 26.97982, 4.45056, -4.06925],
            "reversal",
        )
        check(
            all(
                float(r["left"]) <= float(r["critical"]) <= float(r["right"]) for r in z
            ),
            "resolution brackets",
        )
        a = [
            r
            for r in rows(res / "diameter.csv")
            if float(r["tol"]) == 1e-6 and float(r["sigma"]) == 0
        ]
        check(
            [round(float(r["diameter"]), 3) for r in a]
            == [15.689, 14.605, 15.689, 9.582, 13.058, 1.912],
            "observation sets",
        )
        check(
            all(
                float(r["uniform"]) < float(r["tol"]) for r in rows(res / "uniform.csv")
            ),
            "uniform budgets",
        )
        check(
            max(abs(float(r["error_mK"])) for r in rows(res / "resolution_checks.csv"))
            < 0.0026,
            "root checks",
        )
        check(
            max(
                abs(float(r["error_mK"]))
                for r in rows(res / "independent_extremes.csv")
            )
            < 5.01e-8,
            "extremizers",
        )
    print(
        d,
        len(claims),
        "claims,",
        len(keys),
        "references,",
        len(figs),
        "figures,",
        total,
        "points,",
        app + 8,
        "pages",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--replay",
        action="store_true",
        help="compare local independent calculations and rendered results",
    )
    p.add_argument(
        "--seal",
        action="store_true",
        help="maintainer only, create the manifest after a complete replay",
    )
    p.add_argument("--study", choices=KINDS)
    a = p.parse_args()
    check(not a.seal or (a.replay and not a.study), "seal requires full replay")
    records = []
    for d in [a.study] if a.study else KINDS:
        portable(d)
        rec = list(manifest(d))
        if a.replay:
            subprocess.run(
                ["sha256sum", "--quiet", "-c", "phase3/configs/inputs.sha256"],
                cwd=HERE / d,
                check=True,
            )
            for r in rec:
                if r["kind"] in {"numeric", "render"}:
                    other = ROOT / "runs/phase3/replay" / d / r["path"]
                    check(
                        sha(other) == r["sha256"], "reproduction mismatch " + str(other)
                    )
        records.extend(rec)
    if a.seal:
        with RECEIPT.open("x", newline="") as fd:
            w = csv.DictWriter(fd, fieldnames=list(records[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(records)
    expected = [r for r in rows(RECEIPT) if not a.study or r["study"] == a.study]
    check(records == expected, "manifest, inventory or digest mismatch")
    print(
        "Verified",
        dict(Counter(r["kind"] for r in records)),
        "including replay" if a.replay else "offline",
    )


if __name__ == "__main__":
    main()
