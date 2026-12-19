from helium_entropy.protocol import coverage, peaks
from helium_entropy.decisions import classify, verdict
import numpy as np
import pandas as pd


def test_thresholds_and_coverage():
    a = pd.DataFrame({"raw_tv": [0.09] * 86, "absrel": [0.01] * 86})
    b = pd.DataFrame({"raw_tv": [0.10] * 86, "absrel": [0.02] * 86})
    assert coverage(a[:82], b)["advantage"]
    assert not coverage(a[:81], b)["advantage"]
    assert not coverage(a, b * 0)["advantage"]
    assert classify(-0.02, -0.03)[1]
    assert (
        verdict([np.nan, 0.02, 0.02, 0.02, np.nan], [0.03] * 5)[0]
        == "mixed or unresolved"
    )


def test_one_missing():
    t = np.arange(35, 121)
    vals = -((t - 72.0) ** 2)
    vals[19] = np.nan
    a = pd.DataFrame(
        dict(
            t=t,
            T=t / 100,
            P=250,
            width=4,
            change="base",
            win=16,
            feature="F7",
            phase=0,
            **{
                k: vals for k in ["score", "target", "baseline", "J", "pre", "observed"]
            },
        )
    )
    assert not peaks(a).resolved.any()
