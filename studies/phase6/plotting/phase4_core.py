"""Minimal Phase 4 plotting interface. Exposes no private loaders."""

from pathlib import Path
import os, hashlib
import numpy as np
import pandas as pd

S = Path(__file__).resolve().parents[2]
FAMILIES = ["bspline", "chebyshev", "rbf"]


def read(f):
    return pd.read_csv(f, float_precision="round_trip")


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
