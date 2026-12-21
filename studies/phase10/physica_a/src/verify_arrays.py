"""Standalone certificate verifier. Supply a directory of authorized p*.npy inputs."""

import csv, sys, hashlib
from pathlib import Path
import numpy as np
from certify import proof


def verify(root):
    records = Path(__file__).resolve().parents[1] / "results"
    with (records / "inputs.csv").open() as h:
        entries = list(csv.DictReader(h))
    with (records / "certificate.csv").open() as h:
        rows = list(csv.reader(h))[1:]
    assert len(entries) == 22 and len(rows) == 1690
    switches = 0
    seen = set()
    for a in entries:
        src = root / Path(a["path"]).name
        assert (
            src not in seen
            and hashlib.sha256(src.read_bytes()).hexdigest() == a["sha256"]
        )
        seen.add(src)
        p = np.load(src, allow_pickle=False)[25:111]
        assert p.shape == (86, 1930) and p.dtype == np.float64 and np.isfinite(p).all()
        assert p.min() >= 0 and np.all(p.sum(1) > 0)
        assert hashlib.sha256(p.tobytes()).hexdigest() == a["slice_sha256"]
        iso = proof(p, float(a["atm"]))
        assert [list(map(str, r)) for r in iso] == rows[: len(iso)]
        assert iso[0][1] == 1 and iso[-1][2] == "inf"
        assert len(iso) == int(a["cells"])
        n = sum(q[3] != q[4] for q in iso)
        assert n == int(a["switches"])
        switches += n
        rows = rows[len(iso) :]
        print(src.name, len(iso), n, flush=True)
    assert switches == 323 and not rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    verify(Path(sys.argv[1]))
