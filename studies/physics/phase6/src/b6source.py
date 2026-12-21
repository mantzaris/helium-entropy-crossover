"""Source audit: Poppler raw record order, no imports from the earlier parser."""

import csv, json, os, re, subprocess, hashlib
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[2]
P5 = BASE.parent / "phase5"
OUT = Path(os.environ.get("B6_OUT", BASE / "results"))
CONF = json.loads((BASE / "configs/design.json").read_text())
DB = Path(os.environ.get("P5_DB", ROOT / "runs/phase5/sources/db"))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    with Path(p).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def save(name, items):
    OUT.mkdir(exist_ok=True, parents=True)
    with (OUT / (name + ".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(items[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(items)


def dump(name, obj):
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / (name + ".json")).write_text(
        json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )


def pdf(p, start, end, style="-raw"):
    return subprocess.check_output(
        ["pdftotext", style, "-f", str(start), "-l", str(end), str(p), "-"], text=True
    )


def correction(t, alpha):
    # Reconstruct the pressure derivative and the isochoric thermal pressure.
    with localcontext() as c:
        c.prec = 48
        t = D(t)
        l = D("59.83") / D("8.314510")
        p = (D("12.244") + D("2.5") * t.ln() - l / t).exp()
        slope = (D("2.5") + l / t) * p / t
        return (
            D("0.000027578")
            * t
            * alpha
            * (slope + D("145.14") * D("238.3") ** 2 * alpha)
        )


def extract(path=DB):
    if sha(path) != CONF["db"]:
        raise ValueError("wrong reprint digest")
    sec = pdf(path, 21, 21, "-layout")
    for g, k, v in zip(["Greywall", "Wiebes", "Phillips"], [2, 3, 4], [1, 2, 1]):
        assert re.search(rf"{g}\s+{k}\s+Calorimeter\s+[^\n]*?\s{{4,}}{v}\s", sec)
    body = pdf(path, 23, 23)
    assert "T90" in body and "J/mol" in body and "1238" in body
    # Each raw text line covers two columns. First 47 lines are physical
    # columns 1-2, the next 47 are 3-4. Check each slot, including those outside.
    lines = [
        l.split()
        for l in body.splitlines()
        if l.count("E") == 2 and l[:2] in ("0.", "1.")
    ]
    assert len(lines) == 94
    records = []
    for n, l in enumerate(lines):
        assert len(l) == 12
        for j in range(2):
            a, b, c, d, e, k = l[6 * j : 6 * j + 6]
            T = a + b + c
            if not D(".35") <= D(T) <= D(".85"):
                continue
            tail, exp = e.split("E")
            assert len(tail) == 2 and exp in ["201", "202", "203"]
            mant = d + tail
            value = D(mant).scaleb(-int(exp[1:]))
            records.append(
                (T, value, int(k), 1 + 2 * (n // 47) + j, 1 + n % 47, int(exp[1:]))
            )
    records.sort()
    assert (
        len(records) == 66 and records[0][3:5] == (2, 5) and records[-1][3:5] == (3, 23)
    )
    assert [sum(r[-1] == k for r in records) for k in [1, 2, 3]] == [4, 37, 25]
    # Independent interpolation from the printed table, checked in physical units.
    text = pdf(path, 7, 10, "-layout").split("TABLE 1.2. Recommended")[-1]
    expansion = {
        D(a[0]): D(a[5]) / 1000
        for a in (l.split() for l in text.splitlines())
        if len(a) >= 6
        and re.fullmatch(r"0\.[0-9]{2}", a[0])
        and a[1].startswith("1.057")
    }
    ref = read(P5 / "results/thermal_observations.csv")
    assert len(ref) == len(records)
    data = []
    for i, ((T, y, k, col, row, x), v) in enumerate(zip(records, ref)):
        t = D(T)
        a = (t * 20 // 1) / 20
        alpha = expansion[a] + (t - a) * 20 * (expansion[a + D(".05")] - expansion[a])
        calc = correction(T, alpha) / y
        h = D(v["path_ppm"]) * D("1e-6")
        assert abs(t - D(v["T"])) < D("1e-15") and k == int(v["key"])
        width = CONF["source_width_pct"][k - 2]
        assert D(v["printed_pct"]) == width and abs(calc - h) < D("1e-15")
        tag = hashlib.sha256(f"{i}|{col}|{row}|{k}|{T}|{y}".encode()).hexdigest()
        data.append(
            dict(
                i=i,
                T=T,
                Y=str(y),
                source=k,
                col=col,
                line=row,
                exp=-x,
                pct=width,
                h=str(h),
                diff=str(calc - h),
                hash=tag,
            )
        )
    return data


if __name__ == "__main__":
    d = extract()
    save("source_crosswalk", [{k: v for k, v in r.items() if k != "Y"} for r in d])
    print(len(d), max(abs(D(r["diff"])) for r in d))
