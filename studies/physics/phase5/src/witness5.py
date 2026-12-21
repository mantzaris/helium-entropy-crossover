"""Verify realized constraints for every winning local pair, and certify selected pairs."""

from optimize5 import *
from diagnose5 import benchmarks, check_series
from thermal5 import dense
from independent import root


def won():
    return pd.read_csv(WORK / "continuous_best.csv").sort_values("id")


def solver_data():
    return json.loads((WORK / "continuous_parameters.json").read_text())


def realize(family, ab):
    z, B = classes()[family]
    return tuple(z + np.array(ab) @ B.T)


def examples():
    ans = benchmarks()
    for tag, row in json.loads((WORK / "selected.json").read_text()).items():
        ans[tag] = (*realize(row["family"], row["coeff"]), row["family"])
    return ans


def candidate(arg):
    row, A = arg
    name = row["family"]
    q = data()[0]
    p, m = realize(name, A)
    score = assess(name, np.array(A), direct=True)
    d = {}
    for sigma in SIG:
        f = [root(q, z, sigma, n=10)["root"] for z in (p, m)]
        d["d" + str(sigma)] = 1000 * (f[0] - f[1])
    d["R"] = margin(d["d0"], d["d50"])
    k = row["objective"].replace("S", "d")
    obj = abs(d[k]) if k != "R" else d[k]
    return dict(
        id=row["id"],
        family=name,
        Elim=row["Elim"],
        Clim=row["Clim"],
        budget=row["budget"],
        objective=row["objective"],
        value=obj,
        score_error=obj - row["score"],
        E=score[0],
        C=score[1],
        ppm=score[2],
        valid=bool(np.all(score <= [row["Elim"], row["Clim"], row["budget"]])),
        **d,
    )


def selected(row):
    # Only one ppm results are promoted, with a strictly interior thermal margin.
    q = data()[0]
    A = np.array(solver_data()[str(row["id"])])
    name = row["family"]
    label = name + ("_turn" if row["objective"] == "R" else "_one")
    if name == "smooth" and row["Elim"] == 3.5:
        label = "narrow_" + label
    if name == "native" and row["Elim"] == 7.0:
        label = "edge_" + label
    logs = []
    for factor, move in [
        (1.0, 0),
        (0.98, 0),
        (0.98, 0.0001),
        (0.95, 0),
        (0.9, 0),
        (0.8, 0),
        (0.6, 0),
        (0.4, 0),
        (0.2, 0),
    ]:
        ab = A.mean(0) + factor * (A - A.mean(0))
        if move:
            fit = initialize(name, (row["Elim"], row["Clim"]), 1, "S0", "best_fit")
            ab = (1 - move) * ab + move * fit
        p, m = realize(name, ab)
        d = dense(q, p, m)
        ec = assess(name, ab, True)
        accepted = bool(
            d["upper_ppm"] <= row["budget"]
            and np.all(ec <= [row["Elim"], row["Clim"], row["budget"]])
        )
        logs.append(
            dict(
                pair=label,
                id=row["id"],
                factor=factor,
                inward=move,
                E=ec[0],
                C=ec[1],
                mesh_ppm=ec[2],
                **d,
                accepted=accepted,
            )
        )
        if accepted:
            return (
                label,
                dict(
                    family=name,
                    id=row["id"],
                    factor=factor,
                    inward=move,
                    coeff=ab.tolist(),
                ),
                logs,
            )
    return label, None, logs


def main():
    winners = won()
    coef = solver_data()
    tic = time.monotonic()
    with Pool(int(os.getenv("P5_WORKERS", "3"))) as pool:
        ans = []
        for j, v in enumerate(
            pool.imap(
                candidate, [(r, coef[str(r["id"])]) for r in winners.to_dict("records")]
            )
        ):
            ans.append(v)
            if (j + 1) % 10 == 0:
                print("direct", j + 1, round(time.monotonic() - tic, 1), flush=True)
        d = save("continuous_verified", ans)
        print(
            "largest discrepancy",
            abs(d.score_error).max(),
            "failed checks",
            len(d) - d.valid.sum(),
            flush=True,
        )
        final = d[(d.budget == 1) & d.objective.isin(["R", "S0"]) & d.valid]
        kept = {}
        record = []
        for label, par, log in pool.imap(selected, final.to_dict("records")):
            record += log
            if par is not None:
                kept[label] = par
    dump("selected", kept)
    print(
        save("interval_checks", record)[
            ["pair", "factor", "mesh_ppm", "upper_ppm", "accepted"]
        ].to_string(index=False),
        flush=True,
    )
    check_series({k: v for k, v in examples().items() if k in kept}, "selected")


if __name__ == "__main__":
    main()
