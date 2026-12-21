"""Offline integrity checks, optional fresh table and rendering comparisons.
The first receipt may only be written once, after all checks succeed.
"""

import argparse, csv, hashlib, subprocess, json, math, io, re
from pathlib import Path
from collections import Counter

S = Path(__file__).resolve().parent
LOCK = S / "phase4_manifest.csv"
INDEPENDENT = "a2e4a9cd7c582f4df881f925dd13a8a51cfeb17ff150f930ba26e090cc654b8a"
P3 = "d7b5fd948d65a1e1724110dbf1bb7c4dbbf3fb5cca96831a6aed8995017adffe"
K = {"mathematics": ("MATH", "MATH", 27, 33), "physics": ("PHYS", "PHYSICS", 24, 34)}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rows(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def outcome(z):
    return z in ("True", "1")


def read(k, n):
    return rows(S / k / "phase4/results" / (n + ".csv"))


def inputs():
    a = S / "phase4_independent.sha256"
    check(sha(a) == INDEPENDENT, "Pre-comparison receipt changed")
    for line in a.read_text().splitlines():
        h, n = line.split("  ")
        check(sha(S / n) == h, n)
    c = S / "phase3_manifest.csv"
    check(sha(c) == P3, "Phase 3 manifest")
    for d in rows(c):
        if d["path"].startswith(("figures/", "results/", "literature/")):
            q = S / d["study"] / "phase3" / d["path"]
            check(sha(q) == d["sha256"], q)


def structure(study):
    tag, pre, n, ct = K[study]
    base = S / study / "phase4"
    r = base / "results"
    f = base / "figures"
    figs = rows(r / (tag + "-P4_figures.csv"))
    claims = rows(r / (tag + "-P4_claims.csv"))
    old = rows(base.parent / "phase3/results" / (tag + "-P3_claims.csv"))
    check(
        claims[: len(old)] == old
        and len(claims) == ct
        and len({z["id"] for z in claims}) == ct,
        "Claim ledger",
    )
    for x in claims[len(old) :]:
        check(
            (base / x["evidence"]).is_file()
            and all(
                x[t]
                for t in [
                    "claim",
                    "assumptions",
                    "scope_or_limit",
                    "appendix",
                    "status",
                ]
            ),
            x,
        )
    ids = {z["figure"] for z in figs}
    check(
        len(ids) == 3 and ids == {z["figure"] for z in rows(f / "use.csv")},
        "Placement table",
    )
    total = 0
    for z in figs:
        id = z["figure"]
        d = f / id
        meta = json.loads((d / "metadata.json").read_text())
        check(meta["dpi"] >= 300 and z["caption"] == meta["caption"], id)
        for name, h in meta["inputs"].items():
            check(sha(r / (name + ".csv")) == h, name)
        for name, h in meta["files"].items():
            check(sha(d / name) == h, name)
        pts = rows(d / "points.csv")
        check(
            len(pts) == int(z["points"]) and {a["panel"] for a in pts} == set("ABCD"),
            id,
        )
        for a in pts:
            check(
                a["x_label"]
                and a["y_label"]
                and all(math.isfinite(float(a[i])) for i in ("x", "y") if a[i]),
                id,
            )
        total += len(pts)
    alltext = ""
    for k, pages in [("RESEARCH_REPORT", 9), ("TECHNICAL_APPENDIX", n)]:
        q = base / "report" / (pre + "_UPDATED_" + k + ".pdf")
        text = subprocess.check_output(["pdftotext", str(q), "-"]).decode()
        p = text.strip().split("\f")
        check(
            len(p) == pages
            and min(map(len, p)) > 350
            and "??" not in text
            and "PHASE 4" in text,
            q,
        )
        alltext += text
        font = subprocess.check_output(["pdffonts", str(q)]).decode()
        check(
            "Type 3 " not in font and all("yes" in z for z in font.splitlines()[2:]),
            "font embedding",
        )
    for key in ids | {tag + "-P3-F0" + str(i) for i in range(1, 6)}:
        check(key in alltext, key)
    check("George-Rafael" in alltext and "A22" in alltext, study)
    print(study, ct, "claims,", total, "new plot rows,", 9 + n, "pages")


def science():
    m = lambda x: read("mathematics", x)
    p = lambda x: read("physics", x)
    a = [z for z in p("paired") if z["P"] != "250" and z["grid"] == "reported"]
    b = [z for z in a if outcome(z["selected"])]
    check(
        (
            len(a),
            len(b),
            sum(outcome(z["inside"]) for z in b),
            len({(z["P"], z["peak"]) for z in b}),
        )
        == (101, 61, 5, 46),
        "Peaks",
    )
    check(
        len(p("target_grid")) == 4422 and len(p("histogram_checks")) == 684, "Grid size"
    )
    check(
        len(p("windows")) == 220
        and max(abs(float(z["diff_mK"])) for z in p("windows")) < 0.01,
        "Windows",
    )
    check(
        len(p("forward_roots")) == 3
        and min(float(z["offset_mK"]) for z in p("forward_roots")) > 36,
        "Forward lag",
    )
    check(
        len(p("comparisons")) == 95
        and all(
            z["byte_replay"] == "1" for z in p("comparisons") if z["source"] == "review"
        ),
        "Comparison log",
    )
    sel = lambda z: z["P"] != "250" and z["selected"] == "1" and z["mask"] == "raw"
    check(sum(z["order"] == "peak" for z in m("majorization") if sel(z)) == 45, "Order")
    bb = [z for z in m("bounds") if sel(z)]
    for box, counts in [("default", [41, 40, 37, 34]), ("wide", [31, 26, 20, 11])]:
        for factor, count in zip([1, 1.25, 1.5, 2], counts):
            check(
                sum(
                    outcome(z["protected"])
                    for z in bb
                    if z["box"] == box and float(z["mult"]) == factor
                )
                == count,
                (box, factor),
            )
        a = [z for z in m("two_sided") if z["box"] == box and float(z["slack"]) < 1e-8]
        check(
            len(a) == 61
            and sum(outcome(z["both"]) for z in a) == 61 - counts[0]
            and all(outcome(z["both"]) ^ outcome(z["protected"]) for z in a),
            box,
        )
    check(
        len(m("decomposition")) == 581 and len(m("earlier_scores")) == 1464,
        "Decomposition",
    )
    check(
        len(m("refit_contrasts")) == 24
        and sum(int(x["validated"]) for x in m("refit_contrasts")) == 1078,
        "Substitutes",
    )
    check(
        all(
            float(x["lower"]) > 0
            for x in m("actual_forward_order")
            if outcome(x["selected"])
        ),
        "Fine forward comparisons",
    )


def category(path):
    s = path.as_posix()
    if s.endswith(("inputs.json",)) or (
        "/results/" in s and not s.endswith(("_claims.csv", "_figures.csv"))
    ):
        return "numeric"
    if (
        s.endswith(("_figures.csv", ".pdf"))
        or "/figures/" in s
        and path.name != "use.csv"
    ):
        return "render"
    return "support"


def inventory():
    allfiles = [f for f in S.glob("phase4_*") if f.is_file() and f != LOCK] + [
        S / "PHASE4_FINAL_ASSESSMENT.md"
    ]
    for k in K:
        allfiles.extend(
            p
            for p in (S / k / "phase4").rglob("*")
            if p.is_file()
            and "__pycache__" not in p.parts
            and ".pytest_cache" not in p.parts
        )
    io1 = io.StringIO()
    writer = csv.writer(io1, lineterminator="\n")
    writer.writerow(["path", "kind", "bytes", "sha256"])
    for f in sorted(allfiles):
        path = f.relative_to(S)
        check(
            not f.is_symlink()
            and f.suffix
            in (
                ".md",
                ".csv",
                ".tex",
                ".bib",
                ".py",
                ".pdf",
                ".png",
                ".json",
                ".sha256",
            ),
            f,
        )
        writer.writerow([path, category(path), f.stat().st_size, sha(f)])
    return io1.getvalue()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--numeric", type=Path, help="fresh output containing the two study directories"
    )
    ap.add_argument("--render", type=Path, help="independent gallery and report output")
    ap.add_argument("--seal", action="store_true", help="create the first receipt only")
    ap.add_argument(
        "--preflight",
        action="store_true",
        help="check inputs without creating a receipt",
    )
    args = ap.parse_args()
    if args.seal:
        check(
            not LOCK.exists() and args.numeric and args.render and not args.preflight,
            "Immutable receipt or missing replays",
        )
    inputs()
    for k in K:
        structure(k)
    science()
    record = inventory()
    items = list(csv.DictReader(io.StringIO(record)))
    for kind, where in [("numeric", args.numeric), ("render", args.render)]:
        group = [i for i in items if i["kind"] == kind]
        check(len(group) == (58 if kind == "numeric" else 38), (kind, len(group)))
        if where:
            for i in group:
                check(sha(where / i["path"]) == i["sha256"], i["path"])
            print(kind, "replay verified", len(group))
    if args.seal:
        with LOCK.open("x") as f:
            f.write(record)
    if LOCK.exists():
        check(LOCK.read_text() == record, "Phase 4 manifest differs")
    else:
        check(args.preflight, "Missing receipt")
    print(
        "Checked",
        dict(Counter(i["kind"] for i in items)),
        "prior seal, figures, claims, four PDFs and key numerical decisions",
    )


if __name__ == "__main__":
    main()
