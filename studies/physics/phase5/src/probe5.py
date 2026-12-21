"""Finite-pair minimax and fixed-pair contrasts under a finite momentum aperture."""

from robust5 import *
from scipy.special import ndtr


def probes(q, B, k, spread):
    # Convolution of the energy difference between predictions in a translated
    # Gaussian q aperture. Predict a centered energy, not event intensities.
    # Exact integral against the basis interpolated on each q interval.
    if not spread:
        return np.stack([np.interp(k, q, b) for b in B.T], axis=1)
    u = (q[None, :] - k[:, None]) / spread
    prob = ndtr(u[:, 1:]) - ndtr(u[:, :-1])
    g = np.exp(-(u**2) / 2) / np.sqrt(2 * np.pi)
    dt = (g[:, :-1] - g[:, 1:] - u[:, :-1] * prob) * spread / np.diff(q)
    return (prob @ B[:-1] + dt @ np.diff(B, axis=0)) / prob.sum(1)[:, None]


def worst(diff, score, precision):
    left = abs(diff) <= precision + 1e-9
    return np.max(np.where(left, score[:, None], 0), axis=0, initial=0)


def design():
    q = data()[0]
    grid = np.arange(150, 2207, 2) / 1000
    coarse = np.arange(0, 2.301, 0.01)
    full = examples()
    full["robust"] = (*blend(), "shell")
    rows = []
    rec = []
    curve = []
    calib = []
    A = catalogue()[0]
    unique = np.unique(A, axis=0, return_index=True)[1]
    for label in ["native", "smooth"]:
        e, B = classes()[label]
        pairs = pd.read_csv(WORK / ("pairs_" + label + ".csv"))
        pairs = pairs[pairs.left.isin(unique) & pairs.right.isin(unique)]
        for wid in CFG["blur_q_Ainv"]:
            P = 1000 * probes(q, B, grid, wid)
            # Maintain the old coarse grid for the direct comparison.
            for lims in (
                [(8.0, 5.0), (7.0, 5.0)]
                if label == "native"
                else [(4.0, 6.0), (3.5, 5.5)]
            ):
                for tol in [1, 10, 100]:
                    sel = pairs[
                        (pairs.ppm <= tol) & (pairs.E <= lims[0]) & (pairs.C <= lims[1])
                    ]
                    L, R = sel.left.values, sel.right.values
                    da = A[L] - A[R]
                    for obj in ["sharp", "blur", "reversal"]:
                        score = (
                            np.maximum(0, sel.R.values)
                            if obj == "reversal"
                            else abs(sel["d0" if obj == "sharp" else "d50"].values)
                        )
                        idx = np.argsort(-score, kind="stable")
                        if not len(idx):
                            rows.append(
                                dict(
                                    family=label,
                                    Elim=lims[0],
                                    Clim=lims[1],
                                    ppm=tol,
                                    objective=obj,
                                    rms_q=wid,
                                    eligible=0,
                                )
                            )
                            continue
                        a = da[idx]
                        # Scan in descending order of score, stopping independently at
                        # the first unresolved pair for each precision and probe.
                        answers = np.full((len(CFG["probes_mK"]), len(grid)), np.nan)
                        for i in range(0, len(a), 64):
                            keep = np.flatnonzero(np.isnan(answers).any(0))
                            if not len(keep):
                                break
                            diff = abs(a[i : i + 64] @ P[keep].T)
                            for j, prec in enumerate(CFG["probes_mK"]):
                                ok = diff <= prec + 1e-9
                                valid = ok.any(0) & np.isnan(answers[j, keep])
                                answers[j, keep[valid]] = score[
                                    idx[i + ok[:, valid].argmax(0)]
                                ]
                        answers = np.nan_to_num(answers)
                        for prec, rem in zip(CFG["probes_mK"], answers):
                            ix = np.argmin(rem)
                            row = dict(
                                family=label,
                                Elim=lims[0],
                                Clim=lims[1],
                                ppm=tol,
                                objective=obj,
                                rms_q=wid,
                                eligible=len(idx),
                                pair_tolerance_mK=prec,
                                initial=score.max(),
                                optimum_q=grid[ix],
                                remaining=rem[ix],
                                ties=int(np.sum(rem == rem[ix])),
                                at_gap=rem[np.argmin(abs(grid - 1.918))],
                            )
                            rows.append(row)
                            if (
                                label == "native"
                                and lims[0] == 8
                                and tol == 1
                                and obj == "sharp"
                                and wid in [0, 0.01]
                                and prec in [0.2, 1, 3, 10]
                            ):
                                curve.extend(
                                    dict(q=k, width=wid, precision=prec, remaining=d)
                                    for k, d in zip(grid, rem)
                                )
                            if (
                                label == "native"
                                and lims[0] == 8
                                and not wid
                                and prec == 0.2
                                and obj == "sharp"
                            ):
                                old = worst(
                                    da @ probes(q, B, coarse, 0).T * 1e3, score, 0.2
                                )
                                calib.append(
                                    dict(
                                        budget=tol,
                                        minimum=min(old),
                                        first=coarse[np.argmin(old)],
                                        ties=np.sum(old == min(old)),
                                    )
                                )
    save("probe_scan", rows)
    save("probe_curves", curve)
    save("coarse_replay", calib)
    offsets = []
    for name, (p, m, cl) in full.items():
        for wid in CFG["blur_q_Ainv"]:
            v = probes(q, (p - m)[:, None], grid, wid).ravel() * 1e3
            idx = np.argmax(abs(v))
            # A symmetric mean of flank energies less the gap is invariant
            # to a common additive change of energy origin.
            center = np.argmin(abs(grid - 1.918))
            s = np.arange(1, 101)
            contrast = 0.5 * (v[center - s] + v[center + s]) - v[center]
            j = abs(contrast).argmax()
            rec.append(
                dict(
                    pair=name,
                    rms_q=wid,
                    q=grid[idx],
                    signal_mK=v[idx],
                    ueV=v[idx] / (1000 * MU),
                    gap_mK=v[center],
                    distance_Ainv=s[j] * 0.002,
                    contrast_mK=contrast[j],
                    contrast_ueV=contrast[j] / (1000 * MU),
                )
            )
            if name in [
                "D1",
                "uniform",
                "original",
                "native_one",
                "shell_one",
                "shell_turn",
                "robust",
            ] and wid in [0, 0.01]:
                offsets.extend(
                    dict(pair=name, q=k, rms_q=wid, energy_delta_mK=a)
                    for k, a in zip(grid, v)
                    if 1.75 <= k <= 2.10
                )
    save("probe_contrast", rec)
    save("flanks", offsets)


if __name__ == "__main__":
    design()
