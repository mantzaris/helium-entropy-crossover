"""Sampling, atom and independent radial-integral tests."""

from pathlib import Path
import sys
import numpy as np

base = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(base / "src"), str(base.parents[1])]
from phase4_core import maxima, brackets, signedpair, data, height, W, N
from histogram import integrate, partition
from windows import cells, Band


def test_sampling_endpoints_and_gaps():
    assert list(maxima([25, 30, 35, 40, 45, 50], [0, 3, 1, 3, 1, 0], 5)) == [1, 3]
    assert len(maxima([25, 30, 40], [1, 2, 1], 5)) == 0
    assert len(maxima([25, 30, 35], [1, 2, np.nan], 5)) == 0
    assert len(maxima([25, 30, 35], [1, 2, 2], 5)) == 0
    b = brackets([25, 30, 35, 40], [0, 1, 0.5, 1.5], 5)
    assert len(b) == 2 and b[0]["root"] == 0.3 and b[1]["root"] == 0.375
    for t in [25, 30]:
        z = signedpair(t, b[0], 5)
        assert z["inside"] and z["within"]
    assert not brackets([25, 35], [0.5, 1.5], 5)
    assert not brackets([25, 30, 35], [0.5, np.nan, 1.5], 5)


def test_edges_and_flat_atom():
    v = np.zeros(N)
    v[[447, 448, 639, 640]] = [0.2, 0.3, 0.1, 0.4]
    np.testing.assert_allclose(height(v), [0.2 / W, 0.3 / W, 1.5])
    q = np.array([1.0, 2.0])
    e = np.array([8.0, 8.0])
    m = 7 / 3 / np.expm1(8)
    for side, reference in ((1, [m, 0]), (-1, [0, m])):
        np.testing.assert_allclose(
            cells(q, e, [8 - W, 8], W, side=side)(1), reference, rtol=1e-13
        )
    p, _ = integrate(partition(q, e), 1)
    assert np.flatnonzero(p).tolist() == [512]
    assert abs(p.sum() / (1e30 / (2 * np.pi**2) * m) - 1) < 1e-13
    assert abs(Band(q, e, (7, 10), W, None).best(1)[0] - m) < 1e-14


def test_radial_integral_and_reverse_chord():
    q = np.arange(121) / 40
    v, _ = integrate(partition(q, 10 * q), 0.5)
    assert abs(v.sum() / (1e30 / np.pi**2 * 1.202056903159594 * 0.05**3) - 1) < 1e-13
    y = np.array([7.0, 7.5, 7.25])
    q = np.array([1.0, 1.2, 1.5])
    p, _ = integrate(partition(q, y), 0.8)
    np.testing.assert_allclose(
        p[448:480] * 2 * np.pi**2 / 1e30,
        cells(q, y, np.arange(448, 480) * W, W)(0.8),
        rtol=1e-12,
    )


def test_shared_pressures_and_roots():
    d = data(base, "windows")
    assert len(d) == 220 and d.root.notna().all() and d.diff_mK.abs().max() < 0.01
    assert data(base, "phase2_roots").error_mK.abs().max() < 0.01
    assert data(base, "near_ties").delta_mK.abs().max() < 0.01
    z = data(base, "target_brackets")
    assert (z["count"] == 1).all()
    assert (z.rlo < 1).all() and (z.rhi >= 1).all()


def test_masks_and_sensitivity():
    z = data(base, "score_states").query("P!=250")
    assert len(z) == 1449 and (z.accepted == z.relative.notna()).all()
    f = data(base, "fine_forward")
    assert (f.accepted == f.forward_ratio.notna()).all()
    assert f.quality_error.abs().max() < 1e-9 and f.cap_excess.max() < 1e-8
    assert (data(base, "forward_roots").offset_mK > 0).all()
    p = data(base, "paired").query("grid=='reported' and P!=250")
    assert len(p) == 101 and p.selected.sum() == 61
    assert data(base, "histogram_checks").N_rel.abs().max() < 1e-9


def test_diagnostic_coverage_and_shared_grid():
    d = data(base, "reference_audit")
    assert len(d) == 3 and (d.common == 192).all()
    assert (
        d.stored_discrepancy.abs().max() < 1e-12
        and d.raw_discrepancy.abs().max() < 1e-12
    )
    c = data(base, "control_diagnostics").query("control=='all'")
    assert len(c) == 4 and c.entropy_error.abs().max() == 0
    assert c.native_TV_percent_error.abs().max() == 0
