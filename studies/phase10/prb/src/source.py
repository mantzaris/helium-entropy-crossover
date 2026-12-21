"""Second extraction by physical columns, with a separate high-precision path."""

from pathlib import Path
from decimal import Decimal as D, localcontext, ROUND_HALF_EVEN
from collections import Counter
from hashlib import sha256
import re, json, subprocess

DB = Path("runs/phase5/sources/db")
OLD = Path("studies/physics/phase6/results")


def page(n):
    return subprocess.check_output(
        ["pdftotext", "-layout", "-f", str(n), "-l", str(n), DB, "-"], text=True
    )


def pressure(t):
    L = D("59.83") / D("8.314510")
    return D("0.1") * t * t * t.sqrt() * (D("12.244") - L / t).exp()


def prime(t):
    return pressure(t) * (D("2.5") + D("59.83") / (D("8.314510") * t)) / t


def path(t, alpha, y):
    return (
        t
        * D(".000027578")
        * alpha
        * (D("145.14") * D("238.3") ** 2 * alpha + prime(t))
        / y
    )


def extract():
    assert (
        sha256(DB.read_bytes()).hexdigest()
        == "c3e03d88b803d36628587638be98e0f3af1e6613b15f81e04eedcc17f3d5442e"
    )
    g = re.findall(
        r"^(Greywall|Wiebes|Phillips)\s+(\d)\s+Calorimeter\s+.*?\s{5,}(\d)\b",
        page(21),
        re.M,
    )
    widths = {int(k): int(v) for _, k, v in g}
    assert widths == {2: 1, 3: 2, 4: 1}
    lines = [l.split() for l in page(23).splitlines() if l.count("E") == 4]
    assert len(lines) == 47
    alpha = dict()
    for j in range(7, 11):
        for a, b in re.findall(
            r"^\s*(0\.\d\d)\s+1\.057\s+\d+\s+1\.45\d\s+\d+E21\s+(\d+\.\d+)",
            page(j),
            re.M,
        ):
            alpha[D(a)] = D(b) / 1000
    assert alpha[D(".35")] == D(".000042") and alpha[D(".85")] == D(".000348")
    data = []
    for col in [2, 3]:
        for line, x in enumerate(lines, 1):
            i = 6 * (col - 1)
            T = "".join(x[i : i + 3])
            t = D(T)
            if not D(".35") <= t <= D(".85"):
                continue
            exp = -int(x[i + 4].split("E2")[1])
            y = D(x[i + 3] + x[i + 4][:2]).scaleb(exp)
            k = int(x[i + 5])
            l = int(t * 20) / D(20)
            z = alpha[l] + 20 * (t - l) * (alpha[l + D(".05")] - alpha[l])
            with localcontext() as ctx:
                ctx.prec = 50
                h = path(t, z, y).quantize(D("1e-24"), rounding=ROUND_HALF_EVEN)
            tag = sha256(f"{len(data)}|{col}|{line}|{k}|{T}|{y}".encode()).hexdigest()
            data.append(
                dict(
                    i=len(data),
                    T=T,
                    Y=str(y),
                    source=k,
                    col=col,
                    line=line,
                    exp=exp,
                    pct=widths[k],
                    h=str(h),
                    hash=tag,
                    alpha=str(z),
                )
            )
    assert len(data) == 66 and Counter(r["source"] for r in data) == {
        2: 28,
        3: 10,
        4: 28,
    }
    return data


def compare(data, old, folder):
    from b6source import save, dump

    tab = re.findall(r"\b(0\.[678]\d\d)\s+(\d\.\d+)E([12])(\d\d)\b", page(53), re.M)
    ref = {D(a): D(b).scaleb(int(d) * (1 if c == "1" else -1)) for a, b, c, d in tab}
    with localcontext() as ctx:
        ctx.prec = 80
        rows = []
        for t, ans in sorted(ref.items()):
            if not D(".65") <= t <= D(".85"):
                continue
            diff = abs(pressure(t) / ans - 1)
            assert diff < D(".00028")
            rows.append(dict(T=t, Pa=pressure(t), relative=diff, dp_dT=prime(t)))
        assert len(rows) == 5
        save("pressure_si", rows)
        checks = []
        for r, s in zip(data, old, strict=True):
            assert all(
                r[x] == s[x] for x in "i T Y pct source hash line col exp".split()
            )
            t, y, a = map(D, [r["T"], r["Y"], r["alpha"]])
            d = D("1e-20")
            fd = (pressure(t + d) - pressure(t - d)) / (2 * d)
            assert abs(fd / prime(t) - 1) < D("1e-35")
            h = path(t, a, y)
            orig = h + 9 * prime(t) * t * D(".000027578") * a / y
            assert abs(orig - D(s["h"])) < D("1e-15") and h > 0
            assert abs(h - D(r["h"])) <= D("5e-25")
            checks.append(
                dict(
                    i=r["i"],
                    old_ppm=D(s["h"]) * D("1e6"),
                    new_ppm=h * D("1e6"),
                    change_ppm=(h - D(s["h"])) * D("1e6"),
                    rounding=h - D(r["h"]),
                    relative_derivative_error=abs(fd / prime(t) - 1),
                )
            )
        save("path_changes", checks)
        dump(
            "convention",
            dict(
                prec=50,
                decimals=24,
                rounding="half even",
                sha256=sha256(
                    json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
                ).hexdigest(),
                max24=str(max(abs(r["rounding"]) for r in checks)),
                delta_upper_widths_by_rounding={
                    str(n): str(
                        max(
                            abs(D(r["h"]) - D(r["h"]).quantize(D(1).scaleb(-n)))
                            * 100
                            / r["pct"]
                            for r in data
                        )
                    )
                    for n in [12, 15, 18, 21]
                },
            ),
        )
