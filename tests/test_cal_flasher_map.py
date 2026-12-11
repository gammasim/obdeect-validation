"""Unit tests of the CAL-FL-02/03 map comparison (synthetic photons, no ff-1m)."""

import numpy as np

from obdeect_validation.adapters import cal_flasher as cf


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
    assert metrics["radial_bins_outside_margin"] == 0
    assert metrics["time_bins_outside_margin_0p05ns"] == 0
    assert metrics["radial_max_abs_difference"] == 0.0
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
    # the other four rings are powered and show the 20 % bias.
    assert metrics["radial_bins_underpowered"] == 1
    assert metrics["radial_bins_outside_margin"] == 4


def test_time_offset_is_detected():
    rng = np.random.default_rng(5)
    x, y = _disc(8000000, 1.0, rng)
    edges = np.linspace(0.0, 1.0, 6)
    t_native = rng.normal(0.0, 1.0, x.size)
    native = {"x": x, "y": y, "w": np.ones_like(x)}
    ref = {"x": x, "y": y, "w": np.ones_like(x), "t": t_native - 0.5}  # 0.5 ns offset
    ok = np.ones(x.size, dtype=bool)
    metrics, details = cf.map_comparison(native, ref, t_native, ok, ok, edges)
    assert metrics["time_bins_underpowered"] == 0
    assert metrics["time_bins_outside_margin_0p05ns"] == 5
    assert np.allclose(np.array(details["time_difference_ns"]), 0.5, atol=0.05)
