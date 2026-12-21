"""Exhaustive distinct pairs. All profiles use simultaneous calibration intervals."""

from fit5 import *
from scipy.spatial.distance import pdist
import time
from multiprocessing import Pool


@lru_cache(None)
def catalogue():
    a = json.loads((P3 / "dictionary.json").read_text())
    A = np.stack([row["coeff"] for row in a])
    assert A.shape == (145, 11) and max(abs(A).sum(1)) < 1 + 1e-9
    return A, a


def root_task(job):
    from independent import root

    tag, j = job
    q = data()[0]
    e, B = families()[tag]
    a = catalogue()[0][j]
    z = e + B @ a
    amp, slope = physical(q, e, z)
    assert amp < 0.00900001 and slope < 0.700001
    cv = heat(q, z, TS, 7)
    row = dict(family=tag, index=j, step=amp, slope=slope)
    if tag == "native":
        row["max_cv_error"] = np.max(abs(cv / catalogue()[1][j]["cv"] - 1))
    for sigma in SIG:
        r = root(q, z, sigma, n=10)
        row["T" + str(sigma)] = r["root"]
        row["lo" + str(sigma)] = r["fl"]
        row["hi" + str(sigma)] = r["fr"]
        if tag == "native":
            row["error" + str(sigma)] = 1e3 * (
                r["root"] - catalogue()[1][j]["t" + str(sigma)]
            )
    return row


def calculate():
    begin = time.monotonic()
    jobs = [(tag, j) for tag in families() for j in range(145)]
    with Pool(int(os.getenv("P5_WORKERS", "3"))) as pool:
        rows = []
        for k, row in enumerate(pool.imap(root_task, jobs), 1):
            rows.append(row)
            if k % 25 == 0:
                print(k, "of", len(jobs), time.monotonic() - begin, flush=True)
    d = save("catalogue_roots", rows)
    print("old errors", abs(d.filter(regex="^error|max_cv_error")).max(), flush=True)
    return d


def margin(d0, d50):
    return np.maximum(np.minimum(d0, -d50), np.minimum(-d0, d50))


def per_pair(tag, r, c, roots, cv, mode):
    l, h = np.triu_indices(len(r), 1)
    gap = 1e3 * (roots[l] - roots[h])
    assert np.isfinite(gap).all()
    pairs = dict(
        family=tag,
        model=mode,
        left=l,
        right=h,
        ppm=1e6 * np.expm1(pdist(np.log(cv), metric="chebyshev")),
        R=margin(gap[:, 0], gap[:, -1]),
    )
    for j, k in enumerate(SIG):
        pairs["d" + str(k)] = gap[:, j]
    v = metrics(r, c, mode="common" if mode == "separate" else mode)
    if mode == "separate":
        f = {k: np.maximum(v[k][l], v[k][h]) for k in ("E", "C")}
        for key in ["shift_E", "shift_C", "cost_E", "cost_C"]:
            f[key] = np.where(v[key[-1]][l] >= v[key[-1]][h], v[key][l], v[key][h])
    else:
        f = metrics(r, c, l, h, mode)
    pairs.update(f)
    return pd.DataFrame(pairs), pd.DataFrame(v)


def envelope(df, v):
    # Cache identical eligibility masks to avoid scanning the grid repeatedly.
    E, C, cv = [df[k].values for k in ("E", "C", "ppm")]
    score = np.array([abs(df["d" + str(k)].values) for k in SIG] + [df.R.values])
    rows = []
    _, unique = np.unique(catalogue()[0], axis=0, return_index=True)
    kept = np.isin(df.left, unique) & np.isin(df.right, unique)
    A, B = CFG["grid_E"], CFG["grid_C"]
    levels = [(a, np.inf) for a in A] + [(np.inf, b) for b in B]
    levels += [(a, b) for a in A for b in B] + [(np.inf, np.inf)]
    cache = {}
    for a, b in levels:
        elig = (E <= a) & (C <= b)
        single = int(((v.E <= a) & (v.C <= b)).sum())
        for budget in [np.inf, 1, 10, 100]:
            ok = elig & (cv <= budget)
            key = np.packbits(ok).tobytes()
            if key not in cache:
                keep = np.flatnonzero(ok)
                row = dict(
                    pairs=len(keep),
                    reversals=int((ok & (score[-1] > 0.01)).sum()),
                    distinct_pairs=int(np.sum(kept & ok)),
                    distinct_reversals=int(np.sum(kept & ok & (score[-1] > 0.01))),
                )
                if len(keep):
                    for name, g in zip(["S0", "S5", "S20", "S50", "R"], score):
                        ix = keep[np.argmax(g[keep])]
                        row[name] = g[ix]
                        row[name + "_id"] = ix
                cache[key] = row
            rows.append(
                dict(
                    family=df.family.iloc[0],
                    model=df.model.iloc[0],
                    E_limit=a,
                    C_limit=b,
                    ppm_limit=budget,
                    spectra=single,
                    distinct_spectra=int(
                        np.sum(((v.E <= a) & (v.C <= b)).values[unique])
                    ),
                    **cache[key],
                )
            )
    return rows


def frontier(df):
    rows = []
    for budget in [np.inf, 1, 10, 100]:
        for obj in ["1", "5", "10", "20", "reversal"]:
            hit = df.R > 0.01 if obj == "reversal" else abs(df.d0) >= float(obj)
            sub = df[(df.ppm <= budget) & hit].sort_values(["E", "C"], kind="stable")
            group = dict(
                family=df.family.iloc[0],
                model=df.model.iloc[0],
                budget=budget,
                target=obj,
                qualifying=len(sub),
            )
            if sub.empty:
                rows.append(group)
            else:
                best = np.inf
                for k, row in sub.iterrows():
                    if row.C < best:
                        best = row.C
                        rows.append(
                            dict(
                                **group,
                                id=k,
                                **row[
                                    ["left", "right", "E", "C", "ppm", "d0", "d50", "R"]
                                ].to_dict(),
                            )
                        )
    return rows


def analyze(roots):
    q = data()[0]
    A, items = catalogue()
    indices = np.unique(A, axis=0, return_index=True)[1]
    assert len(indices) == 141
    save(
        "catalogue_ids",
        [
            dict(
                index=i,
                label=item["label"],
                first_identical=int(np.flatnonzero(np.all(A == A[i], axis=1))[0]),
                **{"a" + str(k): x for k, x in enumerate(A[i])},
            )
            for i, item in enumerate(items)
        ],
    )
    envelopes = []
    fronts = []
    summaries = []
    for label, (e, B) in families().items():
        T = roots[roots.family == label][["T" + str(k) for k in SIG]].to_numpy()
        Y = e + A @ B.T
        r, c = map(np.stack, zip(*(residuals(q, y, 6) for y in Y)))
        cv = np.stack([heat(q, y, TS, 6) for y in Y])
        for mode in ["fixed", "locked", "common", "separate"]:
            p, v = per_pair(label, r, c, T, cv, mode)
            v["family"] = label
            v["model"] = mode
            v["index"] = np.arange(len(v))
            summaries.extend(v.to_dict("records"))
            envelopes.extend(envelope(p, v))
            fronts.extend(frontier(p))
            if mode == "common":
                save("pairs_" + label, p)
    save("catalogue_fit", summaries)
    d = save("allowances", envelopes)
    save("pareto", fronts)
    print(
        d[
            (d.model == "common")
            & (d.E_limit == d.C_limit)
            & (d.ppm_limit == np.inf)
            & (d.pairs > 0)
        ][["family", "E_limit", "spectra", "pairs", "S0", "S5", "S20", "S50", "R"]]
        .round(6)
        .to_string(index=False)
    )


if __name__ == "__main__":
    analyze(calculate())
