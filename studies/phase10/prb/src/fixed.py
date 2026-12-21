"""Rebuild fixed-pair and continuum evidence with a new source of path fractions."""

import sys, os, json, shutil
from pathlib import Path
import numpy as np
from source import extract, compare, OLD

root = Path.cwd()
out = Path(sys.argv[1]).resolve()
out.mkdir(exist_ok=False, parents=True)
dest = out / "results"
dest.mkdir()
os.environ.update(
    B6_OUT=str(dest),
    ART6=str(out),
    P5_WORK=str(out / "p5check"),
    PHASE3_OUT=str(out / "p3"),
    MPLCONFIGDIR=str(out / "mpl"),
)
sys.path[:0] = [
    str(root / x)
    for x in [
        "studies/physics/phase6/src",
        "studies/physics/phase5/src",
        "studies/physics/phase3/src",
        "studies/phase6",
        "studies/physics/src",
        "studies",
        "src",
        "scripts",
    ]
]
import b6source as b
import lab

old = b.extract()
data = extract()
compare(data, old, out)


def new(path=b.DB):
    assert Path(path).resolve() == b.DB.resolve()
    return [
        {k: v for k, v in r.items() if k != "alpha"}
        | dict(diff=str(float(r["h"]) - float(s["h"])))
        for r, s in zip(data, old, strict=True)
    ]


b.extract = new
t, y, u, ks = lab.adopted()
np.testing.assert_allclose(t, [float(r["T"]) for r in data], rtol=0, atol=1e-15)


def si(t0):
    np.testing.assert_array_equal(t, t0)
    return y * np.array([float(r["h"]) for r in data])


lab.saturation = si
import heat6, contact6, certificate

heat6.run()
contact6.run()
certificate.verify(dest, b.DB)
contact6.check(dest, b.DB)
pack = json.loads((dest / "certificate.json").read_text())
prior = json.loads((OLD / "replay_atoms.json").read_text())
rows = []
for m, oldm in zip(pack["witnesses"], prior, strict=True):
    upper, _ = certificate.primal(data, oldm)
    rows.append(
        dict(
            model=m["name"],
            old_at_old=oldm["upper"],
            old_at_new=upper,
            audit_rebounded=m["upper"],
        )
    )
b.save("replay_upper", rows)
b.save(
    "replay_rows",
    [r | dict(model="replay_" + r["model"]) for r in b.read(dest / "atom_checks.csv")],
)
import windows6, physical6, spot6

windows6.run()
physical6.run()
spot6.run()
for name in [
    "window_shifts",
    "heat_profile",
    "flanks",
    "caps",
    "pressure",
    "zero_bracket",
]:
    assert (dest / (name + ".csv")).read_bytes() == (
        OLD / (name + ".csv")
    ).read_bytes(), name
for name in ["gaussian_context", "replay_windows"]:
    shutil.copyfile(OLD / (name + ".csv"), dest / (name + ".csv"))
import figures6

figures6.root = out
figures6.overview()
figures6.sources()
figures6.bounds()
figures6.kernels()
