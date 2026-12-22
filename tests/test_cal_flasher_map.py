"""Unit tests of the CAL-FL-02/03 map comparison (synthetic photons, no ff-1m)."""

import numpy as np
import pytest

from obdeect_validation import gates
from obdeect_validation.adapters import cal_flasher as cf

MARGIN = 0.005
TIME_MARGIN = 0.05


def _disc(n, radius, rng):
    r = np.sqrt(rng.uniform(0, radius**2, n))
    phi = rng.uniform(0, 2 * np.pi, n)
    return r * np.cos(phi), r * np.sin(phi)


def test_identical_maps_pass_and_no_bins_fail():
    rng = np.random.default_rng(3)
    # 8e6 photons (the innermost ring has the smallest area): the per-ring standard error (independent Poisson errors of both maps) must be well
    # below the 0.5 % margin, otherwise the G-EQ rule correctly reports the bins as underpowered.
    x, y = _disc(8000000, 1.0, rng)
    w = np.ones_like(x)
    t = rng.normal(0.0, 1.0, x.size)
    edges = np.linspace(0.0, 1.0, 6)
    native = {"x": x, "y": y, "w": w}
    ref = {"x": x.copy(), "y": y.copy(), "w": w.copy(), "t": t.copy()}
    ok = np.ones(x.size, dtype=bool)
    metrics, details = cf.map_comparison(native, ref, t, ok, ok, edges)
    assert metrics["radial_bins"] == 5
    assert metrics["radial_worst_difference"] == 0.0
    # The innermost ring (~2.6e5 photons per map) is underpowered at 0.5 %: no ring may FAIL.
    verdicts = [
        gates.equivalence(d, e, MARGIN)["verdict"]
        for d, e in zip(
            details["relative_difference"], details["relative_difference_se"]
        )
    ]
    assert "FAIL" not in verdicts
    assert verdicts[-1] == "PASS"
    assert metrics["time_worst_difference_ns"] == 0.0
    assert len(details["relative_difference"]) == 5


def test_density_bias_is_detected():
    rng = np.random.default_rng(4)
    n = 8000000
    x, y = _disc(n, 1.0, rng)
    edges = np.linspace(0.0, 1.0, 6)
    keep = (
        rng.uniform(size=n) < 0.8
    )  # a 20 % loss of photons in every ring: a 20 % density bias
    native = {"x": x[keep], "y": y[keep], "w": np.ones(keep.sum())}
    ref = {"x": x, "y": y, "w": np.ones(n), "t": np.zeros(n)}
    ok_n = np.ones(keep.sum(), dtype=bool)
    ok_r = np.ones(n, dtype=bool)
    metrics, _ = cf.map_comparison(native, ref, np.zeros(keep.sum()), ok_n, ok_r, edges)
    # Innermost ring (r < 0.2 m, ~2.6e5 photons, se 0.28 %) is underpowered for a 0.5 % margin (se > 0.125 %);
    # the other four rings are powered and show the 20 % bias. The worst verdict is one of those rings
    # (FAIL ranks before UNDERPOWERED), so the underpowered ring cannot hide the bias.
    assert metrics["radial_worst_difference"] == pytest.approx(-0.2, abs=0.02)
    assert (
        gates.equivalence(
            metrics["radial_worst_difference"],
            metrics["radial_worst_difference_se"],
            MARGIN,
        )["verdict"]
        == "FAIL"
    )


def test_time_offset_is_detected():
    rng = np.random.default_rng(5)
    x, y = _disc(8000000, 1.0, rng)
    edges = np.linspace(0.0, 1.0, 6)
    t_native = rng.normal(0.0, 1.0, x.size)
    native = {"x": x, "y": y, "w": np.ones_like(x)}
    ref = {"x": x, "y": y, "w": np.ones_like(x), "t": t_native - 0.5}  # 0.5 ns offset
    ok = np.ones(x.size, dtype=bool)
    metrics, details = cf.map_comparison(native, ref, t_native, ok, ok, edges)
    assert metrics["time_worst_difference_ns"] == pytest.approx(0.5, abs=0.05)
    assert (
        gates.equivalence(
            metrics["time_worst_difference_ns"],
            metrics["time_worst_difference_se_ns"],
            TIME_MARGIN,
        )["verdict"]
        == "FAIL"
    )
    assert np.allclose(np.array(details["time_difference_ns"]), 0.5, atol=0.05)
