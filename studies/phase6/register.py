"""Single-paper ownership and a lineage map for the earliest study IDs."""

from pathlib import Path
import os, sys, re
from indexing import write, read, pages

here = Path(__file__).resolve().parent
subjects = [("PRB", "physics", "PHYS"), ("PRE", "mathematics", "MATH")]


def ownership(owner, code, asset, claim):
    if owner == "PRB":
        if (
            code == "PHYS-P6-C18"
            or code.startswith("PHYS-P4-")
            or "pressure" in claim.lower()
        ):
            return "Domenikos pressure paths also support PRE. Crossing errors and pressure calibration belong to PRB."
        if code == "PHYS-P6-C19":
            return "Shared caution, physical calibration is a PRB requirement."
        return (
            "PRB alone. PRE may identify the spectrum as the shared motivating example."
        )
    if code in [
        "MATH-P6-C17",
        "MATH-P6-C18",
        "MATH-P6-C20",
        "MATH-P6-C21",
        "MATH-P6-C22",
        "MATH-P6-C23",
        "MATH-P6-F02",
        "MATH-P6-F03",
    ] or code.startswith("MATH-P4-"):
        return "Domenikos pressure paths also support PRB. PRE owns fixed trace feasibility. Refer to PRB for the crossing test."
    return "PRE alone. Common-rule constraints do not identify a physical detector or a helium entropy law."


def generate(dest):
    coverage = []
    foundation = []
    for journal, discipline, stem in subjects:
        b = here.parent / discipline / "phase6"
        c = read(b / "results" / (stem + "-P6_claims.csv"))
        fig = read(b / "results" / (stem + "-P6_figures_tables.csv"))
        tags = {k + str(i) for k, i, *_ in pages(b)}
        for r in c + fig:
            claim = "claim" in r
            title = r.get("claim", r.get("title"))
            t = "claim" if claim else r["type"]
            addr = r["location"]
            assert set(addr.split()) <= tags
            source = (
                discipline
                + "/phase6/results/"
                + stem
                + "-P6_"
                + ("claims" if claim else "figures_tables")
                + ".csv"
            )
            link = discipline + "/" + r["source"] if t == "figure" else source
            assert (here.parent / link).is_file()
            coverage.append(
                dict(
                    id=r["id"],
                    owner=journal,
                    type=t,
                    subject=title,
                    placement=r["placement"],
                    location=addr,
                    reason=r["reason"],
                    source=link,
                    evidence=source,
                    scope=r["limitations"] if claim else r["notes"],
                    overlap=ownership(journal, r["id"], t, title),
                )
            )
        spec = (
            [1, 1, 1, 1, 11, 11, 12, 12, 14, 12, 12, 11, 17, 1, 12, 1, 17]
            if stem == "PHYS"
            else [1, 2, 4, 7, 8, 10, 9, 12, 13, 23, 2, 9]
        )
        old = read(b.parent / "results" / (stem + "_claims.csv"))
        assert len(old) == len(spec)
        for i, r in enumerate(old):
            assert r["ID"] == stem + f"-T{i + 1:02d}"
            match = c[spec[i] - 1]
            scope = {
                "MATH-T06": "Use the centered rule if endpoint balance binds after refinement",
                "MATH-T12": "The two leading terms are also jointly sharp",
                "PHYS-T12": "The fixed-measure comparison and finite exact-data theorem now have separate roles",
                "PHYS-T07": "Retain only on its original locked geometry",
                "PHYS-T08": "Retain the adverse smooth results",
                "MATH-T10": "Keep reported failures distinct from new conditional path results",
            }.get(
                r["ID"],
                "Closest current topic. Original assumptions and decision survive only in their stated domain.",
            )
            foundation.append(
                dict(
                    id=r["ID"],
                    owner=journal,
                    statement=r["statement"],
                    status=r["status"],
                    current_topic=match["id"],
                    placement="research archive",
                    note=scope,
                )
            )
    assert len(coverage) == len({v["id"] for v in coverage}) == 128
    assert len(foundation) == 29
    dest.mkdir(parents=True, exist_ok=True)
    write(dest / "CONTRIBUTION_MAP.csv", coverage)
    write(dest / "FOUNDATIONS.csv", foundation)
    gallery = [
        "# Figure directory",
        "",
        "The page codes refer to physical pages of the research report (R) or appendix (A). Each data file records plotted values. New panels also give a machine-readable caption and input list. Older figures retain their original study context.",
        "",
        "[Joint index](README.md) · [Placement decisions](CONTRIBUTION_MAP.csv) · [Rebuild instructions](VERIFICATION.md)",
        "",
    ]
    for journal, discipline, stem in subjects:
        gallery.extend(
            [
                "## " + journal,
                "",
                "| Figure | Placement | Page | Assets |",
                "|---|---|---|---|",
            ]
        )
        for r in coverage:
            if r["owner"] != journal or r["type"] != "figure":
                continue
            name = r["id"]
            p = "../" + Path(r["source"]).parent.as_posix() + "/"
            code = (
                "plates.py"
                if "P5-" in name
                else "figures6.py"
                if "P6-" in name
                else "plots.py"
            )
            q = "../" + Path(r["source"]).parents[2].as_posix() + "/src/" + code
            label = r["subject"].replace("|", " / ")
            gallery.append(
                f"| [{name}]({p}{name}.pdf) · {label} | {r['placement']} | {r['location']} | [PNG]({p}{name}.png) · [Data]({p}points.csv) · [Caption]({p}metadata.json) · [Code]({q}) |"
            )
        gallery.append("")
    (dest / "FIGURES.md").write_text("\n".join(gallery))
    print(
        "Crosswalk",
        len(coverage),
        "unique primary entries and",
        len(foundation),
        "Phase 2 references",
    )


if __name__ == "__main__":
    generate(Path(os.environ.get("INDEX6", here)))
