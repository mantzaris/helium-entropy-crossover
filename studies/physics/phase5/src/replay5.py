"""Replay only the explicitly reviewed physics entry point in an empty directory."""

from lab import *
import io, sys, zipfile


def replay(archive, dest):
    assert (
        sha(archive)
        == "105fc2120ab8f24cd4a072600b9a15f2c921f2d31c82ca35f89067ab3997311b"
    )
    dest = Path(dest).resolve()
    dest.mkdir(exist_ok=False, parents=True)
    subprocess.run(
        ["sha256sum", "--quiet", "-c", "configs/pre_audit.sha256"], cwd=HERE, check=True
    )
    with zipfile.ZipFile(archive) as z:

        def get(name):
            return z.read("Helium_phase4_author_audit/" + name)

        script = dest / "check_dispersion.py"
        script.write_bytes(get(script.name))
        subprocess.run(
            [sys.executable, "-B", str(script)],
            cwd=ROOT,
            check=True,
            env=dict(os.environ, TMPDIR=str(dest), PYTHONPATH=""),
        )
        rec = []
        for name in ["dispersion_diagnostics.csv", "dispersion_distance.csv"]:
            expected = get(name)
            calc = (dest / name).read_bytes()
            rec.append(
                dict(
                    file=name,
                    archive_hash=hashlib.sha256(expected).hexdigest(),
                    replay_hash=hashlib.sha256(calc).hexdigest(),
                    equal=expected == calc,
                )
            )
            pd.testing.assert_frame_equal(
                pd.read_csv(io.BytesIO(expected)),
                pd.read_csv(dest / name),
                rtol=1e-8,
                atol=1e-8,
            )
        d = pd.read_csv(dest / "dispersion_distance.csv")
        v = (
            pd.read_csv(HERE / "results/independent_pairs.csv")
            .iloc[1:5]
            .reset_index(drop=True)
        )
        h = pd.read_csv(HERE / "results/independent_fit.csv")
        a = pd.read_csv(dest / "dispersion_diagnostics.csv")
        for j, side in enumerate(["reference", "minus", "plus"]):
            row = (
                h[h.pair == "base"].iloc[0]
                if j == 0
                else h[(h.pair == "original") & (h.side == side)].iloc[0]
            )
            assert np.allclose(
                a.loc[
                    j,
                    [
                        "max_scaled_residual",
                        "rms_scaled_residual",
                        "max_change_from_reference",
                        "at_q",
                    ],
                ].to_numpy(float),
                [row.Emax, row.Erms, row.change_inf, row.qmax],
                rtol=0,
                atol=2e-10,
            )
        diffs = []
        for old, new in [
            ("pair_scaled_L2", "D"),
            ("pair_scaled_max", "distance_inf"),
            ("max_Cv_difference_ppm", "abs_ppm"),
            ("shift_at_0_mK", "d0"),
            ("shift_at_50_mK", "d50"),
        ]:
            diffs.append(dict(field=old, max_abs=max(abs(d[old] - v[new]))))
        print(save("audit_replay", rec))
        f = save("audit_numeric", diffs)
        print(f)
        assert f.max_abs.max() < 1e-6


if __name__ == "__main__":
    replay(*sys.argv[1:])
