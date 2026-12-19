"""Repeat the four pilot failures with a second initialization on the same moments."""

from helium_entropy.comparison import loadlib
from helium_entropy.physics import state
from helium_entropy.forward import encode
from helium_entropy.learned import Shape, Decoder
from helium_entropy.sources import RES, write
import pandas as pd, numpy as np


def run():
    lib, track = loadlib()
    s = Shape(lib)
    rows = []
    for t in [50, 70, 80, 100]:
        z = state(250, t)
        ix, f, _, _ = encode(z)
        p = z.p[ix]
        p = p / p.sum()
        for n in [10000, 100000, 1000000]:
            a = pd.read_csv(f"runs/noise/{t}-{n}.csv")
            for row in a[~a.valid].itertuples():
                rng = np.random.default_rng(
                    np.random.SeedSequence([20261218, 8, t, n, row.rep])
                )
                phat = rng.multinomial(n, p) / n
                m = phat @ f
                k = 35 if row.method == "fixed70" else t - 35
                b = track[k]["b"]
                out = dict(
                    method=row.method,
                    t=t,
                    events=n,
                    rep=row.rep,
                    zero_tail=m[-1] == 0,
                    zero_roton=m[3] == 0,
                    success=False,
                )
                try:
                    dec = Decoder(f, m)
                    sol = dec.solve(s, b)
                    if sol is not None:
                        r, w, theta = sol
                        kkt = max(
                            abs(
                                (lib.phi([0], 1) - lib.phi(r, 1)) @ b
                                - np.clip(dec.Q @ theta, 0, s.H[-1] @ b)
                            )
                        )
                        err = max(abs(r @ f - m))
                        if err < 1e-8 and kkt < 1e-7 and abs(r.sum() - 1) < 1e-10:
                            out.update(
                                success=True,
                                truth=abs(r - p).sum() / 2,
                                noisy=abs(r - phat).sum() / 2,
                                kkt=kkt,
                                resid=err,
                            )
                except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                    pass
                # An exactly zero nonnegative tail moment forces all E>15 masses to zero.
                # This is a moment-implied face, never inferred from empty individual cells.
                out["face_ok"] = False
                if m[-1] == 0:
                    allowed = f[:, -1] == 0
                    try:
                        dec = Decoder(f[allowed, :-1], m[:-1])
                        sol = dec.solve(s, b)
                        if sol is not None:
                            q, w, theta = sol
                            kkt = max(
                                abs(
                                    (lib.phi([0], 1) - lib.phi(q, 1)) @ b
                                    - np.clip(dec.Q @ theta, 0, s.H[-1] @ b)
                                )
                            )
                            r = np.zeros_like(p)
                            r[allowed] = q
                            err = max(abs(r @ f - m))
                            if err < 1e-8 and kkt < 1e-7 and abs(r.sum() - 1) < 1e-10:
                                out.update(
                                    face_ok=True,
                                    face_tv=abs(r - p).sum() / 2,
                                    face_kkt=kkt,
                                    face_resid=err,
                                )
                    except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                        pass
                rows.append(out)
    write(RES / "noise_retry.csv", rows)
    print(pd.DataFrame(rows).groupby(["t", "method"]).success.agg(["sum", "size"]))


if __name__ == "__main__":
    run()
