"""Compare independently regenerated numerical evidence with the investigator set."""

from common import *


def replay():
    rows = []
    for tr, prefix in [("mathematics", "MATH"), ("physics", "PHYS")]:
        src = ROOT / "studies" / tr / "results"
        dest = ROOT / "runs/plan2" / ("replay_" + tr[:4]) / "results"
        for f in sorted(src.iterdir()):
            if f.name.startswith(prefix + "_"):
                continue
            g = dest / f.name
            assert g.is_file(), g.name
            rows.append(
                dict(
                    study=tr,
                    file=f.name,
                    bytes=f.stat().st_size,
                    original_sha256=digest(f),
                    replay_sha256=digest(g),
                    match=digest(f) == digest(g),
                )
            )
    s = pd.DataFrame(rows)
    print(s.groupby("study").match.agg(["size", "sum"]))
    assert s.match.all()
    csv(ROOT / "studies/replay.csv", rows)
    if "--reports" in sys.argv:
        receipt = []
        for tr in ["mathematics", "physics"]:
            src = ROOT / "studies" / tr
            dest = ROOT / "runs/plan2" / ("replay_" + tr[:4])
            for f in sorted(dest.rglob("*")):
                if not f.is_file():
                    continue
                rel = f.relative_to(dest)
                assert digest(f) == digest(src / rel), rel
                if rel.parts[0] == "results" and not rel.name.startswith(
                    ("MATH_", "PHYS_")
                ):
                    continue
                receipt.append(
                    dict(study=tr, file=str(rel), sha256=digest(f), match=True)
                )
        assert (
            sum(
                r["file"].startswith("report/") and r["file"].endswith(".pdf")
                for r in receipt
            )
            == 4
        )
        csv(ROOT / "studies/render_replay.csv", receipt)
        print(len(receipt), "report and gallery files reproduced byte for byte")


if __name__ == "__main__":
    replay()
