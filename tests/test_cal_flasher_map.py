"""Unit tests of the CAL-FL-02/03 map comparison (synthetic photons, no ff-1m)."""

import numpy as np
import pytest

from obdeect_validation import gates
from obdeect_validation.adapters import cal_flasher as cf

EDGES = np.linspace(0.0, 1.0, 6)


def _disc(n, seed):
    rng = np.random.default_rng(seed)
    r = np.sqrt(rng.uniform(0, 1.0, n))
    phi = rng.uniform(0, 2 * np.pi, n)
    return r * np.cos(phi), r * np.sin(phi), rng


def _chunks(x, y, t, parts=1):
    """Photon chunks of one side, unit weights, every photon in the time comparison."""
    columns = {
        "x": x,
        "y": y,
        "t": t,
        "w": np.ones_like(x),
        "ok": np.ones(x.size, bool),
    }
    split = {k: np.array_split(v, parts) for k, v in columns.items()}
    return [{k: v[i] for k, v in split.items()} for i in range(parts)]


def _verdict(metrics, key, se_key, margin):
    return gates.equivalence(metrics[key], metrics[se_key], margin)["verdict"]


def test_identical_maps_pass_and_no_bins_fail():
    # 8e6 photons: the per-ring standard error (independent Poisson errors of both maps) must be
    # well below the 0.5 % margin, otherwise G-EQ correctly reports the bins as underpowered.
    x, y, rng = _disc(8000000, 3)
    t = rng.normal(0.0, 1.0, x.size)
    native = _chunks(x, y, t)
    metrics, details = cf.map_comparison(native, _chunks(x, y, t, parts=3), EDGES)
    assert metrics["radial_bins"] == 5
    assert metrics["radial_worst_difference"] == 0.0
    assert metrics["native_photons"] == metrics["reference_photons"] == x.size
    # The innermost ring (~2.6e5 photons per map) is underpowered at 0.5 %: no ring may FAIL.
    verdicts = [
        gates.equivalence(d, e, 0.005)["verdict"]
        for d, e in zip(
            details["relative_difference"], details["relative_difference_se"]
        )
    ]
    assert "FAIL" not in verdicts
    assert verdicts[-1] == "PASS"
    assert metrics["time_worst_difference_ns"] == 0.0
    assert len(details["relative_difference"]) == 5


def test_density_bias_is_detected():
    x, y, rng = _disc(8000000, 4)
    keep = rng.uniform(size=x.size) < 0.8  # a 20 % density bias in every ring
    t = np.zeros(x.size)
    metrics, _ = cf.map_comparison(
        _chunks(x[keep], y[keep], t[keep]), _chunks(x, y, t), EDGES
    )
    # The underpowered innermost ring cannot hide the bias: FAIL ranks before UNDERPOWERED.
    assert metrics["radial_worst_difference"] == pytest.approx(-0.2, abs=0.02)
    assert (
        _verdict(
            metrics, "radial_worst_difference", "radial_worst_difference_se", 0.005
        )
        == "FAIL"
    )


def test_time_offset_is_detected():
    x, y, rng = _disc(8000000, 5)
    t = rng.normal(0.0, 1.0, x.size)
    metrics, details = cf.map_comparison(
        _chunks(x, y, t), _chunks(x, y, t - 0.5), EDGES
    )
    assert metrics["time_worst_difference_ns"] == pytest.approx(0.5, abs=0.05)
    assert (
        _verdict(
            metrics, "time_worst_difference_ns", "time_worst_difference_se_ns", 0.05
        )
        == "FAIL"
    )
    assert np.allclose(np.array(details["time_difference_ns"]), 0.5, atol=0.05)
