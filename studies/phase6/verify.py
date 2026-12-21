"""Read-only package verification. --rebuild also works on a clean portable export."""

from pathlib import Path
from indexing import read, pages
import hashlib, sys, os, subprocess, tempfile, re, json, struct, argparse

here = Path(__file__).resolve().parent
root = here.parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checksha(base, manifest, exact=False):
    path = base / manifest
    found = set()
    for l in path.read_text().splitlines():
        h, k = l.split("  ", 1)
        p = base / k
        if (
            k in found
            or not p.resolve().is_relative_to(base)
            or p.is_symlink()
            or digest(p) != h
        ):
            raise ValueError(k)
        found.add(k)
    if exact:
        assert found == set(
            str(p.relative_to(base))
            for p in base.rglob("*")
            if p.is_file()
            and p != path
            and not {"__pycache__", ".pytest_cache"} & set(p.parts)
        )
    print(manifest, len(found), "verified")


def linkcheck(base):
    for f in base.rglob("*.md"):
        for dst in re.findall(r"\]\(([^)]+)\)", f.read_text()):
            if dst.startswith(("https://", "http://", "#", "mailto:")):
                continue
            assert (f.parent / dst.split("#")[0]).exists(), (f, dst)


def pop(*args):
    return subprocess.check_output(args, text=True)


def verify(code, rebuild):
    base = here.parent / ("physics" if code == "PRB" else "mathematics") / "phase6"
    stem = "PHYS-P6" if code == "PRB" else "MATH-P6"
    checksha(base, "MANIFEST.sha256", True)
    checksha(base, "configs/pre_audit.sha256")
    linkcheck(base)
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONPATH=str(base / "src") + os.pathsep + str(here),
        MPLBACKEND="Agg",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
    )

    def run(*args):
        subprocess.run([sys.executable, "-B", *args], env=env, check=True, cwd=root)

    ledger = read(base / "results" / (stem + "_claims.csv"))
    hist = read(base / "results" / (stem + "_history.csv"))
    index = read(base / "results" / (stem + "_figures_tables.csv"))
    ids = {r["id"] for r in ledger}
    assert len(ids) == len(ledger) and all(r["integrated"] in ids for r in hist)
    assert all(all(v.strip() for v in r.values()) for r in ledger)
    assert all(
        r["placement"]
        in ["main text", "appendix", "supplement", "research archive", "excluded"]
        for r in ledger + hist + index
    )
    assert len(set(r["id"] for r in hist)) == len(hist)
    count = 0
    for r in index:
        if r["type"] != "figure":
            continue
        count += 1
        folder = (base.parent / r["source"]).parent
        assert (folder / "points.csv").exists()
        key = r["id"]
        meta = json.loads((folder / "metadata.json").read_text())
        if "-P6-" in key:
            assert (
                meta["points"] == len(read(folder / "points.csv"))
                and meta["figure"] == key
            )
            w, h = struct.unpack(">II", (folder / (key + ".png")).read_bytes()[16:24])
            assert w > 3000 and h > 900
        assert "Pages:           1\n" in pop("pdfinfo", str(folder / (key + ".pdf")))
    print(
        len(ledger),
        "integrated claims,",
        len(hist),
        "historical IDs,",
        count,
        "figures and",
        len(index) - count,
        "tables",
    )
    source = list(pages(base))
    for k, title in [("R", "RESEARCH_REPORT"), ("A", "TECHNICAL_APPENDIX")]:
        pdf = base / "report" / (code + "_" + title + ".pdf")
        text = pop("pdftotext", "-layout", str(pdf), "-").rstrip().split("\f")
        dest = pop("pdfinfo", "-dests", str(pdf))
        assert all(len(v) > 320 and "??" not in v and "\ufffd" not in v for v in text)
        for label, j, tag, _, _ in source:
            if label != k:
                continue
            assert j <= len(text)
            assert any(
                l.lstrip().split(" ", 1)[0] == str(j) and '"sec' + tag in l
                for l in dest.splitlines()
            ), (j, tag)
        for r in index:
            addr = r["location"]
            if addr[0] == k:
                j = int(addr[1:])
                assert 0 < j <= len(text)
                if r["type"] == "figure":
                    assert r["id"] in text[j - 1], (r["id"], j)
        print(
            pdf.name,
            len(text),
            "pages,",
            len(pop("pdfinfo", "-url", str(pdf)).splitlines()) - 1,
            "URL annotations",
        )
    with tempfile.TemporaryDirectory() as temp:
        t = Path(temp)
        env.update(
            INDEX6=str(t / "results"),
            ART6=str(t),
            TEX6=str(t / "build"),
            MPLCONFIGDIR=str(t / "mpl"),
        )
        run(str(base / "src/catalog6.py"))
        run("-m", "pytest", "-q", "-p", "no:cacheprovider", str(base / "tests"))
        if rebuild:
            run(str(here / "build.py"), code)
        for group in ["results", "figures", "report"] if rebuild else ["results"]:
            for p in (t / group).rglob("*"):
                if p.is_file():
                    assert digest(p) == digest(base / p.relative_to(t)), p
    print(
        code,
        "portable verification passed",
        "including rebuilt publications" if rebuild else "",
    )


def joint(rebuild):
    from register import generate
    from crosscheck import cross
    from legacy import bases, derived, legacy
    from collections import Counter

    with tempfile.TemporaryDirectory() as tmp:
        generate(Path(tmp))
        for n in ("CONTRIBUTION_MAP.csv", "FOUNDATIONS.csv", "FIGURES.md"):
            assert (here / n).read_bytes() == (Path(tmp) / n).read_bytes()
    links = read(here / "CONTRIBUTION_MAP.csv")
    assert Counter(v["type"] for v in links) == dict(figure=30, table=56, claim=42)
    linkcheck(here)
    cross()
    assert sum(len(derived(b)) for b, k in bases()) == 66
    if (root / "SHA256SUMS").exists() and (root / "OPEN_ME.md").exists():
        checksha(root, "SHA256SUMS", True)
        for text in [root / "OPEN_ME.md"]:
            for key in re.findall(r"\]\(([^)]+)\)", text.read_text()):
                if not key.startswith("https://"):
                    assert (root / key).is_file()
    if rebuild:
        legacy()
    print("Common links, historical inputs and contribution map verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=["PRB", "PRE", "both"])
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()
    for code in ["PRB", "PRE"] if args.study == "both" else [args.study]:
        verify(code, args.rebuild)

    if args.study == "both":
        joint(args.rebuild)
