"""Phase 6 PRE inputs and deterministic output helpers."""

import sys, os, json, csv, hashlib
from pathlib import Path
from fractions import Fraction as Q

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[2]
P4 = BASE.parent / "phase4"
P3 = BASE.parent / "phase3"
PHYS = ROOT / "studies/physics/phase4"
SRC = ROOT / "plan2/ExtraExperiments/Helium-4_pressure_update/pressure"
ARC = ROOT / ".external/rafael-helium"
DATA = Path(os.environ.get("P4_SCRATCH", ROOT / "runs/phase4/private"))
OUT = Path(os.environ.get("M6_OUT", BASE / "results"))
CONF = json.loads((BASE / "configs/design.json").read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    with p.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def save(k, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / (k + ".csv")).open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def dump(k, obj):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / (k + ".json")).write_text(
        json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )


def up(a, b):
    return -((-a) // b)


def floor(q, n=10**15):
    return (q.numerator * n // q.denominator) / n


def ceil(q, n=10**15):
    return up(q.numerator * n, q.denominator) / n
