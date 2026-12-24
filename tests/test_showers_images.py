"""Unit tests of the S5 image analysis (showers): synthetic Gaussian images and rings."""

import math

import numpy as np
import pytest

from obdeect_validation import gates
from obdeect_validation.adapters import shower_images as si


def grid(n=40, pitch=0.1):
    """Square pixel grid centred on the origin (positions in degrees)."""
    axis = (np.arange(n) - (n - 1) / 2.0) * pitch
    xx, yy = np.meshgrid(axis, axis)
    return xx.ravel(), yy.ravel()


def gaussian_image(x, y, cx, cy, sigma_l, sigma_w, angle, amplitude=1000.0):
    """Expected pe of a 2-D Gaussian with major sigma along angle (rad)."""
    dx, dy = x - cx, y - cy
    u = dx * math.cos(angle) + dy * math.sin(angle)
    v = -dx * math.sin(angle) + dy * math.cos(angle)
    return amplitude * np.exp(-0.5 * ((u / sigma_l) ** 2 + (v / sigma_w) ** 2))


def test_hillas_recovers_gaussian_moments():
    x, y = grid(140, 0.02)  # grid must cover the Gaussian (edge at +-1.4)
    pe = gaussian_image(x, y, 0.5, 0.3, 0.2, 0.1, 0.0)
    result = si.hillas(x, y, pe)
    # Sum of a pixelised Gaussian: size = 2 pi A sl sw / pitch^2.
    expected_size = 2 * math.pi * 1000.0 * 0.2 * 0.1 / 0.02**2
    assert result["size"] == pytest.approx(expected_size, rel=2e-3)
    assert result["cog_x"] == pytest.approx(0.5, abs=1e-3)
    assert result["cog_y"] == pytest.approx(0.3, abs=1e-3)
    assert result["length"] == pytest.approx(0.2, rel=2e-2)
    assert result["width"] == pytest.approx(0.1, rel=2e-2)
    assert result["distance"] == pytest.approx(math.hypot(0.5, 0.3), abs=1e-3)
    assert abs(result["skewness"]) < 0.05


def test_hillas_axis_orientation_and_length_for_rotated_image():
    x, y = grid(140, 0.02)
    angle = math.radians(30.0)
    pe = gaussian_image(x, y, 0.6, 0.2, 0.25, 0.08, angle)
    result = si.hillas(x, y, pe)
    assert result["length"] == pytest.approx(0.25, rel=2e-2)
    assert result["width"] == pytest.approx(0.08, rel=2e-2)


def test_time_gradient_recovered_from_linear_arrival_times():
    x, y = grid(60, 0.02)
    pe = gaussian_image(x, y, 0.4, 0.0, 0.2, 0.1, 0.0)
    # Arrival time rises along the major axis (away from the centre) with slope 5 ns/deg.
    t = 5.0 * (x - 0.4) + 10.0
    result = si.hillas(x, y, pe, t)
    assert result["time_gradient"] == pytest.approx(5.0, rel=1e-3)


def test_hillas_none_for_too_few_pixels():
    assert si.hillas([0.0, 1.0], [0.0, 0.0], [5.0, 5.0]) is None


def test_tailcut_keeps_core_and_boundary_touching_core_only():
    x, y = grid(10, 1.0)
    adjacent = si.neighbour_matrix(x, y)
    pe = np.zeros(x.size)
    centre = int(np.argmin(np.hypot(x, y)))
    pe[centre] = 20.0  # core
    neighbour = np.flatnonzero(adjacent[centre])[0]
    pe[neighbour] = 5.0  # boundary, touches core
    far = int(np.argmax(np.hypot(x, y)))
    pe[far] = 5.0  # boundary, does not touch a core pixel
    mask = si.tailcut(pe, adjacent, picture=8.0, boundary=4.0)
    assert mask[centre] and mask[neighbour]
    assert not mask[far]


def test_neighbour_matrix_square_grid_has_four_neighbours():
    x, y = grid(5, 1.0)
    adjacent = si.neighbour_matrix(x, y, factor=1.2)  # diagonals (1.41) excluded
    assert set(adjacent.sum(axis=1)) == {2, 3, 4}
    centre = int(np.argmin(np.hypot(x, y)))
    assert adjacent[centre].sum() == 4


def test_image_parameters_cleaning_improves_length_on_noisy_image():
    x, y = grid(40, 0.1)
    adjacent = si.neighbour_matrix(x, y)
    clean = gaussian_image(x, y, 0.0, 0.0, 0.6, 0.3, 0.0, amplitude=500.0)
    rng = np.random.default_rng(3)
    noisy = clean + rng.normal(0.0, 0.05, x.size)
    noisy = np.clip(noisy, 0.0, None)
    result = si.image_parameters(noisy, None, x, y, adjacent, 8.0, 4.0)
    assert result is not None
    assert result["length"] == pytest.approx(0.6, rel=0.1)
    assert result["width"] == pytest.approx(0.3, rel=0.1)


def test_paired_comparison_detects_one_percent_size_shift():
    rng = np.random.default_rng(7)
    ref, cand = [], []
    for _ in range(400):
        size = rng.lognormal(6.0, 0.3)
        base = {
            "size": size,
            "width": 0.1,
            "length": 0.2,
            "distance": 0.5,
            "skewness": 0.0,
            "time_gradient": 2.0,
        }
        ref.append(base)
        cand.append({**base, "size": size * 1.01})
    out = si.paired_comparison(ref, cand)
    assert out["size"]["value"] == pytest.approx(0.01, abs=1e-9)
    assert out["size"]["se"] == pytest.approx(0.0, abs=1e-12)
    assert out["_dist"]["rejected"] == []  # identical shapes except the size scaling


def test_paired_comparison_distribution_rejection_and_gate():
    rng = np.random.default_rng(11)
    ref, cand = [], []
    for _ in range(300):
        width = rng.normal(0.1, 0.01)
        length = rng.normal(0.2, 0.02)
        ref.append(
            {
                "size": 100.0,
                "width": width,
                "length": length,
                "distance": 0.5,
                "skewness": 0.0,
                "time_gradient": 2.0,
            }
        )
        cand.append(
            {
                "size": 100.0,
                "width": width * 1.3,
                "length": length,
                "distance": 0.5,
                "skewness": 0.0,
                "time_gradient": 2.0,
            }
        )
    out = si.paired_comparison(ref, cand)
    assert "width" in out["_dist"]["rejected"]
    verdict = gates.equivalence(out["width"]["value"], out["width"]["se"], margin=0.01)
    assert verdict["verdict"] == "FAIL"
    # The case gates the smallest Holm-adjusted p-value (range, min alpha): it must be below alpha.
    assert out["_dist"]["holm_min_p"] <= si.DIST_ALPHA


def test_paired_comparison_records_ad_pvalue_and_floor():
    rng = np.random.default_rng(12)
    ref, cand = [], []
    for _ in range(300):
        width = rng.normal(0.1, 0.01)
        row = {
            "size": 100.0,
            "width": width,
            "length": 0.2,
            "distance": 0.5,
            "skewness": 0.0,
            "time_gradient": 2.0,
        }
        ref.append(row)
        cand.append({**row, "width": width * 1.3})
    out = si.paired_comparison(ref, cand)
    assert out["width"]["ad_p"] == pytest.approx(0.001)
    assert out["width"]["ad_p_floored"] is True
    assert "ks_p" not in out["width"]


def test_time_gradient_is_compared_as_absolute_difference():
    assert "time_gradient" in si.ABSOLUTE_PARAMETERS
    assert "time_gradient" not in si.RELATIVE_PARAMETERS
    rng = np.random.default_rng(3)
    base = rng.normal(0.0, 1.2, 300)  # zero-centred, some values near zero
    base[:30] = rng.normal(0.0, 1e-4, 30)
    rows_ref = [
        {
            "size": 100.0,
            "width": 0.05,
            "length": 0.1,
            "distance": 1.0,
            "skewness": 0.0,
            "time_gradient": float(g),
        }
        for g in base
    ]
    rows_cand = [
        {**row, "time_gradient": row["time_gradient"] + 0.05} for row in rows_ref
    ]
    result = si.paired_comparison(rows_ref, rows_cand)
    assert result["time_gradient"]["value"] == pytest.approx(0.05, abs=1e-9)
    assert result["time_gradient"]["se"] < 1e-9
    assert np.isfinite(result["time_gradient"]["value"])
