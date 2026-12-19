import time
from helium_entropy.learned import *
from helium_entropy.sources import *
from helium_entropy.library import learn, state, Library


def probe(w=4, t=70):
    l = learn(w)
    s = Shape(l)
    z = state(250, t, w)
    a = Fit(z, s)
    start = time.monotonic()
    r = a.evaluate(l.seed)
    print(
        w,
        t,
        "initial",
        None if r is None else (r["q"], r["kkt"]),
        time.monotonic() - start,
        flush=True,
    )
    start = time.monotonic()
    x = a.optimize()
    print(
        w,
        t,
        "fit",
        None if x is None else (x["q"], x["kkt"], x["resid"], x["log"], x["score"]),
        a.evals,
        time.monotonic() - start,
        flush=True,
    )


if __name__ == "__main__":
    for w, t in [(4, 70), (2, 35), (16, 120), (4, 50), (4, 105)]:
        probe(w, t)
