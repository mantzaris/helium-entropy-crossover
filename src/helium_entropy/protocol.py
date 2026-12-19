"""Immutable pressure forecasts, auditable evidence classes and decision table."""

from .sources import *
from .mechanisms import predict, params
from .decisions import maximum, classify, verdict, EPS
from .comparison import physics_models, transfer
from .batch import MAIN, launch
from .trajectory import path_dir, read
import subprocess, datetime

PROTO = RES / "protocol"
MARK = ["dom", "L2", "number", "normal"]


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def jsonfile(f, obj):
    f = Path(f)
    f.parent.mkdir(exist_ok=True, parents=True)
    f.write_text(json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n")


def peaks(d):
    out = []
    for keys, group in d.groupby(["P", "width", "change", "win", "feature", "phase"]):
        g = group.sort_values("t")
        assert g.t.tolist() == list(TEMPS)
        for s in ["score", "target", "J", "observed", "baseline", "pre"]:
            for lo, hi in [(45, 105), (35, 120)]:
                a = g[g.t.between(lo, hi)]
                rec = maximum(a["T"].to_numpy(), a[s].to_numpy())
                out.append(
                    dict(zip(["P", "width", "change", "win", "feature", "phase"], keys))
                    | dict(series=s, lo=lo, hi=hi, **rec)
                )
    return pd.DataFrame(out)


def model_choice():
    a = pd.read_csv(RES / "development_models.csv")
    a = a[a.method != "midpoint"]
    g = (
        a.groupby(["P", "method", "feature"])
        .agg(
            n=("valid", "sum"),
            tv=("raw_tv", "median"),
            response=("absrel", "median"),
            rank=("rank", "median"),
        )
        .reset_index()
    )
    b = (
        g.groupby(["method", "feature"])
        .agg(
            n=("n", "min"),
            tv=("tv", "median"),
            response=("response", "median"),
            rank=("rank", "median"),
        )
        .reset_index()
    )
    b = b.sort_values(["tv", "response", "rank"])
    write(PROTO / "models.csv", b)
    return b[b.n >= 82].iloc[0][["method", "feature"]].tolist()


def locked_files():
    return [
        Path("requirements.lock"),
        Path("configs/reserved.toml"),
        Path("docs/protocol.md"),
        Path("data/manifest.csv"),
        RES / "development_markers.csv",
        RES / "development_models.csv",
        RES / "reference_paths.csv",
        PROTO / "predictions.csv",
        PROTO / "models.csv",
        PROTO / "eligibility.csv",
    ] + [
        p
        for p in sorted(Path("src/helium_entropy").glob("*"))
        if p.suffix in (".py", ".cpp")
        and p.stem
        not in ("explore", "visuals", "cli", "reporting", "external", "extensions")
    ]


def frozen():
    # Hash portable float64 scientific payloads, excluding elapsed times.
    from .physics import state

    result = {}
    for key in MAIN:
        dest = path_dir(*key)
        lib = read(dest / "library.pkl")
        track = read(dest / "final.pkl")["chosen"]
        h = hashlib.sha256()
        for x in [lib.projection, lib.scale, lib.seed, lib.top] + [
            o["b"] if o else np.full(7, np.nan) for o in track
        ]:
            h.update(np.asarray(x, dtype="<f8").tobytes())
        result[dest.name] = h.hexdigest()
        h = hashlib.sha256()
        for t in range(10, 211, 10):
            z = state(250, t, key[1])
            for x in (z.p, z.D):
                h.update(np.asarray(x, dtype="<f8").tobytes())
        result["training_" + dest.name] = h.hexdigest()
    return result


def lock(out):
    if (PROTO / "locked_protocol.json").exists():
        raise FileExistsError("frozen record exists")
    if subprocess.check_output(
        ["git", "status", "--porcelain", "--", "src", "configs", "docs/protocol.md"]
    ):
        raise ValueError("commit scientific code first")
    PROTO.mkdir(exist_ok=True)
    a = pd.read_csv(RES / "development_markers.csv")
    pk = peaks(pd.read_csv(RES / "reference_paths.csv"))
    b = pk.query("width==4 and series=='score' and lo==45 and change=='base'").iloc[0]
    assert b.resolved
    native = a[a.width == 4].sort_values("P").set_index("P")
    shift = a.pivot(index="P", columns="width", values="dom")
    forecasts = []
    for P in TEST:
        row = dict(
            P=P,
            constant=b.peak,
            stability=0,
            tracking=np.interp(P, shift.index, shift[16] - shift[2]),
        )
        for col in MARK:
            value = np.interp(P, native.index, native[col])
            row[col] = value
            row["pred_" + col] = value + b.peak - native.loc[250, col]
        forecasts.append(row)
    write(PROTO / "predictions.csv", forecasts)
    write(
        PROTO / "eligibility.csv",
        [
            dict(
                P=P,
                prior_use="audit and project logs clear",
                split="reserved",
                planned=258,
            )
            for P in TEST
        ],
    )
    chosen = model_choice()
    data = dict(
        version=1,
        utc=now(),
        revision=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], text=True
        ).strip(),
        viewer=DIGEST,
        reference=REV,
        pressure_centiatm=TEST,
        widths=[2, 4, 16],
        temperature=[35, 120],
        search=[45, 105],
        seed=20261218,
        strongest=chosen,
        frozen=frozen(),
        ref_peak=b.peak,
        hashes={str(p): sha(p) for p in locked_files()},
    )
    f = PROTO / "locked_protocol.json"
    jsonfile(f, data)
    jsonfile(out, data)
    (PROTO / "checksum.sha256").write_text(sha(f) + "  locked_protocol.json\n")
    print(sha(f), chosen)


def verify(file):
    d = json.loads(Path(file).read_text())
    if sha(file) != (PROTO / "checksum.sha256").read_text().split()[0] or sha(
        PROTO / "locked_protocol.json"
    ) != sha(file):
        raise ValueError("protocol checksum")
    if any(sha(p) != v for p, v in d["hashes"].items()) or sha(VIEW) != d["viewer"]:
        raise ValueError("scientific inputs changed")
    if frozen() != d["frozen"]:
        raise ValueError("generator or anchor arrays changed")
    return d


def match(group, method, feature):
    a = group[(group.method == method) & (group.feature == feature)]
    if len(a) != 86 or a.t.duplicated().any():
        raise ValueError("coverage or key error")
    return a[a.valid].set_index("t").sort_index()


def coverage(a, b):
    pair = a.index.intersection(b.index)
    x = a.loc[pair]
    y = b.loc[pair]
    tv = x.raw_tv.median()
    ref = y.raw_tv.median()
    gain = 1 - tv / ref if ref > 0 else np.nan
    response = x.absrel.median()
    base = y.absrel.median()
    d = (x.raw_tv - y.raw_tv).sum()
    m = 86 - len(x)
    return dict(
        paired=len(x),
        n_transfer=len(a),
        n_baseline=len(b),
        tv=tv,
        ref=ref,
        relative_gain=gain,
        response=response,
        base_response=base,
        paired_low=(d - m) / 86,
        paired_high=(d + m) / 86,
        advantage=len(x) >= 82 and gain >= 0.1 - EPS and response < base,
    )


def decide(file):
    d = verify(file)
    a = pd.concat(
        [pd.read_csv(RES / f"{s}_markers.csv") for s in ("development", "reserved")]
    )
    write(
        RES / "states.csv",
        pd.concat(
            [pd.read_csv(RES / f"{s}_states.csv") for s in ("development", "reserved")]
        ),
    )
    b = pd.concat(
        [pd.read_csv(RES / f"{s}_paths.csv") for s in ("reference", "reserved")]
    )
    pk = peaks(b)
    write(RES / "peaks.csv", pk)
    a = a.set_index(["P", "width"])
    pk = pk.query("change=='base' and lo==45 and series=='score'").set_index(
        ["P", "width"]
    )
    f = pd.read_csv(PROTO / "predictions.csv").set_index("P")
    m = pd.concat(
        [
            pd.read_csv(RES / f"{s}_{name}.csv")
            for s in ["development", "reserved"]
            for name in ["models", "conditional"]
        ]
    )
    assert not m.duplicated(["P", "method", "feature", "t"]).any()
    # Store one compact complete panel and keep split-specific tables for verification.
    write(
        RES / "models.csv",
        m[
            [
                "P",
                "t",
                "method",
                "feature",
                "valid",
                "raw_tv",
                "tv_pct",
                "absrel",
                "rel",
                "rho_recon",
                "binning",
                "reconstruction",
                "resid",
            ]
        ],
    )
    out = []
    for P in TEST:
        row = dict(P=P, atm=P / 100)
        for w in (2, 4, 16):
            px = pk.loc[(P, w), :]
            row[f"A{w}"] = px.peak if px.resolved else np.nan
            row[f"flag{w}"] = px.reason
            row[f"D{w}"] = a.loc[(P, w), "dom"]
        A = row["A16"] - row["A2"]
        D = row["D16"] - row["D2"]
        B, tr, st = classify(A, D)
        row.update(
            dA=A,
            dD=D,
            B=B,
            tracks=tr,
            stable=st,
            tracking_error=abs(A - D),
            width_forecast=f.loc[P, "tracking"],
        )
        for col in MARK + ["constant"]:
            actual = a.loc[(P, 4), col] if col != "constant" else d["ref_peak"]
            shift = actual - a.loc[(250, 4), col] if col != "constant" else 0
            row[col] = actual
            row["err_" + col] = abs(row["A4"] - d["ref_peak"] - shift)
            row["forecast_" + col] = abs(
                row["A4"] - f.loc[P, "pred_" + col if col != "constant" else "constant"]
            )
        g = m[m.P == P]
        u = match(g, "transferred", "F7")
        row.update(coverage(u, match(g, "Shannon", "F7")))
        row.update(
            {
                "simple_" + k: v
                for k, v in coverage(u, match(g, *d["strongest"])).items()
            }
        )
        out.append(row)
    df = pd.DataFrame(out)
    write(RES / "mechanisms.csv", df)
    Y, lo, hi = verdict(df.dA, df.dD)
    errors = df[["err_" + x for x in MARK + ["constant"]]]
    ranks = errors.median().sort_values()
    winner = ranks.index[0]
    leading = (
        not errors.isna().any().any()
        and winner != "err_constant"
        and ranks.iloc[1] - ranks.iloc[0] >= 0.01 - EPS
        and all(
            (errors[winner] < errors[x]).sum() >= 4
            for x in set([ranks.index[1], "err_constant"])
        )
    )
    rows = [
        dict(
            question="width",
            decision=Y,
            tracking=df.tracks.sum(),
            stable=df.stable.sum(),
            lower=lo,
            upper=hi,
            eligible=df.dA.count(),
            rule="4 of 5 and conservative median tracking error <= 0.02 K",
        ),
        dict(
            question="pressure",
            decision=winner[4:] if leading else "unresolved",
            eligible=df.A4.count(),
            rule="median margin 0.01 K and 4 paired wins",
        ),
        dict(
            question="conditional",
            decision="supported" if df.advantage.sum() >= 4 else "not supported",
            eligible=sum(df.paired >= 82),
            wins=df.advantage.sum(),
            rule=">=10% lower median TV and improved response in 4/5",
        ),
    ]
    write(RES / "decisions.csv", rows)
    print(
        df[
            [
                "P",
                "A2",
                "A4",
                "A16",
                "dA",
                "dD",
                "B",
                "paired",
                "tv",
                "ref",
                "response",
                "base_response",
            ]
        ].to_string(index=False),
        rows,
    )


def evaluate(file):
    verify(file)
    path = PROTO / "spectrum_forecasts.csv"
    if not path.exists():
        rows = [
            dict(P=P, width=w, **predict(params(*curve(P, 35, "prediction")), w))
            for P in TEST
            for w in [2, 4, 16]
        ]
        write(path, rows)
        jsonfile(
            PROTO / "spectrum_receipt.json",
            dict(
                utc=now(),
                sha256=sha(path),
                source="only 0.35 K reserved dispersion",
                lock=sha(file),
            ),
        )
    if sha(path) != json.loads((PROTO / "spectrum_receipt.json").read_text())["sha256"]:
        raise ValueError("forecast digest")
    keys = [(P, w, "base", 16, "F7", 0.0) for w in (2, 4, 16) for P in TEST]
    launch(keys, "reserved", "reserved")
    physics_models("reserved")
    transfer("reserved")
    decide(file)
