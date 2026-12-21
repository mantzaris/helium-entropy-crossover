"""Reusable helpers for historical IDs, explicit placement and table locations."""

from pathlib import Path
import csv, json, re, os, subprocess


def write(p, rows):
    with p.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read(p):
    with p.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def pages(base):
    paths = {
        p.name: p
        for d in ("report/src", "derivations")
        for p in (base / d).glob("*.tex")
    }

    def expand(text):
        def repl(m):
            nm = m.group(1)
            if not nm.endswith(".tex"):
                nm += ".tex"
            if nm in ["common.tex", "numbers.tex"] or nm not in paths:
                return ""
            return "\n" + expand(paths[nm].read_text()) + "\n"

        return re.sub(r"\\input\{([^}]+)\}", repl, text)

    for k, label in [("research", "R"), ("technical", "A")]:
        txt = expand(paths[k + ".tex"].read_text())
        for j, sec in enumerate(txt.split(r"\topic{")[1:]):
            title = sec.split("\n", 1)[0]
            tag = title.split(" /")[0].strip()
            yield label, j + 1, tag, title.split("}{", 1)[-1].rstrip("}"), sec


def index(base, prefix, main_fig, arch_fig=(), main_tabs=()):
    out = []
    seen = set()
    for label, p, tag, title, sec in pages(base):
        slot = label + str(p)
        for fig in re.findall(r"\\fig\{([^}]+)\}", sec):
            k = int(re.search(r"-P(\d+)-", fig)[1])
            folder = base.parent / ("phase" + str(k)) / "figures" / fig
            meta = json.loads((folder / "metadata.json").read_text())
            mode = (
                "main text"
                if fig in main_fig
                else "research archive"
                if fig in arch_fig
                else "appendix"
                if label == "R"
                else "supplement"
            )
            out.append(
                dict(
                    id=fig,
                    type="figure",
                    location=slot,
                    section=tag,
                    title=meta.get("title", title),
                    source=str(folder.relative_to(base.parent)) + "/points.csv",
                    code=meta.get(
                        "script",
                        "Phase "
                        + str(k)
                        + " figure generator, see its reproduction instructions",
                    ),
                    placement=mode,
                    reason={
                        "main text": "Direct test of a principal claim",
                        "appendix": "Mechanism, competing models or robustness",
                        "supplement": "Reproduction and comparison with earlier experiments",
                        "research archive": "Context only",
                    }[mode],
                    notes=meta.get("caption", "See integrated report caption"),
                )
            )
            seen.add(fig)
        for j, t in enumerate(
            re.findall(
                r"\\begin\{tabular(?:\*|x)?\}(.+?)\\end\{tabular(?:\*|x)?\}", sec, re.S
            ),
            1,
        ):
            head = (
                t.split(r"\toprule")[-1]
                .strip()
                .split(r"\\")[0]
                .replace("\n", " ")
                .strip()
            )
            nm = prefix + "-T-" + slot + "-" + str(j)
            out.append(
                dict(
                    id=nm,
                    type="table",
                    location=slot,
                    section=tag,
                    title=title,
                    source="report/src and derivations, " + tag,
                    code="build.py (inline LaTeX table)",
                    placement="main text"
                    if slot in main_tabs
                    else "appendix"
                    if label == "R"
                    else "supplement",
                    reason="Compact decision comparison"
                    if slot in main_tabs
                    else "Tabulated derivation, diagnostic or numerical context",
                    notes=head[:210],
                )
            )
    allids = {p.name for p in (base / "figures").glob("*") if p.is_dir()}
    assert allids <= seen
    return out


def store(base, pfx, ledger, mapping, table):
    out = Path(os.environ.get("INDEX6", base / "results"))
    out.mkdir(parents=True, exist_ok=True)
    for rows, tag in [
        (ledger, "claims"),
        (mapping, "history"),
        (table, "figures_tables"),
    ]:
        assert len(set(r["id"] for r in rows)) == len(rows)
        write(out / (pfx + "_" + tag + ".csv"), rows)
        print(pfx, tag, len(rows))
