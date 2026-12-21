"""Generate or check every active figure and inline table against the release tree."""

import argparse
import csv
import hashlib
import io
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
JOURNALS = ("PRE", "PRB", "PhysicaA", "JLTP", "Cryogenics")
# Prefixes expand to actual relative paths. A row may depend on multiple files.
PREFIXES = {
    "m": "mathematics/phase6/results",
    "f": "phase10/prb/results/fixed",
    "p": "phase10/prb/results/p5",
    "i": "phase10/prb/results/independent",
    "q": "physics/phase4/results",
    "a": "phase9/physica_a/results",
    "A": "phase10/physica_a/results",
    "j": "phase9/normal_density/results",
    "J": "phase10/normal_density/results",
    "c": "phase9/cryogenics/results",
    "C": "phase10/cryogenics/results",
    "n": "phase11/results",
}
TABLE = {
    "PRE": dict(
        joint="m/joint_example",
        spin="m/spin_intervals m/spin_proof.json",
        direct="m/fine_pairs",
        block="m/residual_curve m/exact_review.json",
        anchor="m/anchors",
        regimes="m/prior_counts",
        bounds="m/spin_intervals m/spin_proof.json",
        selection="m/selection m/next_pairs",
        extra="m/path_checks",
        radii="m/sensitivity m/conflicts",
    ),
    "PRB": dict(
        sources="f/source_tests f/replay_upper",
        calibration="f/certified_bounds f/contact.json f/replay_upper",
        roots="f/window_shifts f/cusp_check f/replay_windows",
        dual="f/contact.json i/refined_quadratic",
        atoms="f/contact.json f/contact_rows",
        cover="f/failed_triples i/triples.json",
        enclosure="p/tube",
        offsets="p/contrast_design",
        residuals="p/thermal_observations",
        triple="f/source_crosswalk f/source_tests i/triples.json",
        paths="f/source_tests i/triples.json",
        benchmarks="p/benchmark_calibration p/shifts p/interval_checks f/limits",
        replication="f/joint_rows f/limits p/root_checks",
        selection="q/tracking q/score_states",
        markers="q/forward_roots q/windows q/fine_forward",
        forecast="f/pressure f/folds",
    ),
    "PhysicaA": dict(
        peaks="a/native",
        checks="A/certificate A/inputs a/ramps",
        slope="a/slope",
        transfer="A/forecast A/by_order a/forecast",
        held="A/summary A/by_atm A/predictions",
    ),
    "JLTP": dict(
        thermal="j/replay",
        extra="J/bands J/cells J/scan",
        restr="j/restrictions j/response",
    ),
    "Cryogenics": dict(
        windows="c/operating c/budget",
        budget="C/budget C/headroom",
        methods="c/replay",
        paths="c/paths c/impact",
        design="c/lipschitz",
        slopes="C/slopes",
        folds="C/protocols",
        range="C/by_pulse C/locations C/minimax",
        grid="n/pulses n/settings n/geometry",
    ),
}
FIG = {
    "PhysicaA": dict(
        migration="a/loss a/native a/switches A/certificate",
        pressure="a/switches A/by_order A/by_atm A/predictions A/summary",
        reversal="a/resolution a/opposite.txt a/frozen a/blur",
        diagnostics="a/edges a/ramps a/controls A/inputs",
    ),
    "JLTP": dict(
        dispersion="j/restrictions j/shell_moments j/replay",
        response="j/response j/shell_moments",
        crossings="J/cells J/levels J/bands J/scan",
        anchors="j/restrictions j/anchor_bound",
        branches="j/triple j/sharpness",
    ),
    "Cryogenics": dict(
        liquid="c/operating c/replay",
        pulse="c/calibration c/offsets c/budget",
        design="C/design_points C/protocols C/operating C/by_pulse",
        transfer="c/calibration c/anchors",
        operating="C/sweep C/edges",
        sensitivity="n/settings n/pulses",
    ),
}


def data(spec):
    paths = []
    for part in spec.split():
        prefix, name = part.split("/")
        paths.append(
            "studies/" + PREFIXES[prefix] + "/" + name + ("" if "." in name else ".csv")
        )
    return paths


def figure_inputs(journal, name):
    if journal in FIG:
        files = data(FIG[journal][name])
        if name == "sensitivity":
            return files + ["studies/phase11/operating_map.py"]
        phase = 10 if name in ("design", "operating", "pressure", "crossings") else 9
        topic = {
            "PhysicaA": "physica_a",
            "JLTP": "normal_density",
            "Cryogenics": "cryogenics",
        }[journal]
        parent = f"studies/phase{phase}/{topic}"
        script = {
            "design": "pulse",
            "operating": "pulse",
            "pressure": "compare",
            "crossings": "partition",
        }.get(name, "figures")
        return files + [f"{parent}/src/{script}.py", f"{parent}/figures/{name}.pdf"]
    phase = name.split("-")[1][1:]
    topic = "physics" if journal == "PRB" else "mathematics"
    folder = (
        "phase10/prb"
        if topic == "physics" and phase in ("5", "6")
        else f"{topic}/phase{phase}"
    )
    base = f"studies/{folder}/figures/{name}/"
    return [base + "points.csv", base + name + ".pdf"]


def write_csv(rows):
    s = io.StringIO()
    csv.writer(s, lineterminator="\n").writerows(rows)
    return s.getvalue().encode()


def matrix(block):
    body = (
        block.split(r"\begin{tabular}", 1)[1]
        .split(r"\end{tabular}", 1)[0]
        .split("\n", 1)[1]
    )
    body = re.sub(
        r"\\(?:toprule|midrule|bottomrule|hline|addlinespace)(?![a-z])", "", body
    )
    result = []
    for line in re.split(r"\\\\(?:\[[^]]+\])?", body):
        if not line.strip():
            continue
        cells = []
        for part in re.split(r"(?<!\\)&", line):
            s = " ".join(part.split())
            multi = re.fullmatch(r"\\multicolumn\{(\d+)\}\{[^}]*\}\{(.*)\}", s)
            if multi:
                cells.extend([multi[2]] + [""] * (int(multi[1]) - 1))
            else:
                cells.append(s.replace("$", "").replace(r"\%", "%"))
        result.append(cells)
    assert len(result) > 1 and len({len(r) for r in result}) == 1, result
    return write_csv(result)


def files():
    header = [
        "paper",
        "document",
        "display",
        "label",
        "source",
        "line",
        "inputs",
        "output",
        "preview",
        "check",
        "block_sha256",
        "output_sha256",
        "input_sha256",
    ]
    index = [header]
    md = [
        "# Figure and table index",
        "",
        "Each row links to the exact TeX line, display file or cell export, and the supporting results. The column headings and numerical precision follow the manuscripts. CSV exports retain mathematical notation, signed values and final rounding. A spanning heading occupies its first column. Read the linked caption for units and assumptions.",
        "",
        "Run **python studies/phase11/displays.py** from the repository root to regenerate the index in memory and compare every row, file digest and cell. The [machine-readable map](displays.csv) includes commands and SHA-256 digests. [Quick checks](../../RAFAEL_START_HERE.md) add proof tests and typeset every display. For externally sourced plots, see [input locations, units and checksums](SOURCES.md). The data links include derived checks. PDF equality checks can run independently of those external sources. For PRB, use the [corrected SI study](../phase10/prb/REPORT.md) for all saturation-dependent quantities. Earlier versions document the history.",
        "",
    ]
    compiled = {}
    for journal in JOURNALS:
        base = "papers/" + journal
        md.extend(
            [
                f"## {journal}",
                "",
                f"[Article](../../{base}/main.pdf) · [Supplement](../../{base}/supplement.pdf) · [Evidence and assumptions](../../{base}/review/evidence.csv)",
                "",
                "| Display | TeX | Output | Data and checks |",
                "|---|---|---|---|",
            ]
        )
        tables, figures = set(), set()
        for doc in ("main", "supplement"):
            source = f"{base}/{doc}.tex"
            tex = (ROOT / source).read_text()
            preview = f"{base}/{doc}.pdf"
            assert (ROOT / preview).is_file()
            count = {"Figure": 0, "Table": 0}
            pattern = r"^\\begin\{(figure|table)\*?\}.*?\\end\{\1\*?\}|^\\fig\{([^}]+)\}[^\n]+"
            for match in re.finditer(pattern, tex, re.MULTILINE | re.DOTALL):
                block = match[0]
                line = tex.count("\n", 0, match.start()) + 1
                kind = "Table" if match[1] == "table" else "Figure"
                count[kind] += 1
                display = (
                    kind + " " + ("S" if doc == "supplement" else "") + str(count[kind])
                )
                label = re.search(r"\{((?:tab|fig):[^}]+)\}", block)
                assert label, (source, line)
                if kind == "Table":
                    key = label[1].split(":")[1]
                    tables.add(key)
                    evidence = data(TABLE[journal][key])
                    output = f"studies/phase11/tables/{journal}-{doc}-{key}.csv"
                    payload = compiled[output] = matrix(block)
                else:
                    name = match[2] or re.search(r"\{figures/([^}]+)\.pdf\}", block)[1]
                    output = f"{base}/figures/{name}.pdf"
                    figures.add(output)
                    evidence = figure_inputs(journal, name)
                    payload = (ROOT / output).read_bytes()
                    for f in evidence:
                        if f.endswith(".pdf"):
                            assert (ROOT / f).read_bytes() == payload, (f, output)
                inputs = []
                for f in evidence:
                    assert (ROOT / f).is_file(), f
                    inputs.append(hashlib.sha256((ROOT / f).read_bytes()).hexdigest())
                index.append(
                    [
                        journal,
                        doc,
                        display,
                        label[1],
                        source,
                        line,
                        "|".join(evidence),
                        output,
                        preview,
                        "python studies/phase11/displays.py",
                        hashlib.sha256(block.encode()).hexdigest(),
                        hashlib.sha256(payload).hexdigest(),
                        "|".join(inputs),
                    ]
                )
                links = " · ".join(
                    f"[{Path(f).name}](../../{f})"
                    for f in evidence
                    if not f.endswith(".pdf")
                )
                md.append(
                    f"| {display} | [{label[1]}](../../{source}#L{line}) | [{Path(output).suffix[1:].upper()}](../../{output}) | {links} |"
                )
            assert count["Table"] == tex.count(r"\begin{tabular}"), source
            assert count["Figure"] == len(
                re.findall(r"^\\(?:fig\{|includegraphics)", tex, re.MULTILINE)
            ), source
        assert tables == set(TABLE[journal])
        assert figures == {
            str(p.relative_to(ROOT)) for p in (ROOT / base / "figures").glob("*.pdf")
        }
        md.append("")
    compiled["studies/phase11/displays.csv"] = write_csv(index)
    compiled["studies/phase11/RESULTS.md"] = "\n".join(md).encode()
    print(
        len(index) - 1,
        "displays,",
        len(compiled) - 2,
        "tables,",
        len(index) - len(compiled) + 1,
        "figures",
        flush=True,
    )
    return compiled


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--write",
        action="store_true",
        help="refresh derived map after reviewing changes",
    )
    args = p.parse_args()
    for name, value in files().items():
        path = ROOT / name
        if args.write:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(value)
        else:
            assert path.read_bytes() == value, (
                f"Review change in {name} before refreshing the map"
            )
