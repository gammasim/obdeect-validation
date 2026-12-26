"""Pure functions of the SST adapters."""

import math

import numpy as np
import pytest

from obdeect_validation.adapters import sst_bookkeeping as sb
from obdeect_validation.adapters import sst_camera as sc
from obdeect_validation.adapters import sst_design as sd


def test_secondary_rim_uses_reversed_coefficients():
    assert sd.secondary_rim_z_cm([300.0, 0.001], 200.0) == pytest.approx(300.0 - 10.0)


def test_fully_covered_radius_stops_at_missing_corner_module():
    pixels, module = [], []
    centres = (-10.0, 0.0, 10.0)
    for k, (mx, my) in enumerate((x, y) for x in centres for y in centres):
        if (mx, my) == (10.0, 10.0):
            continue
        for dx in (-4.0, 4.0):
            for dy in (-4.0, 4.0):
                pixels.append((mx + dx, my + dy))
                module.append(k)
    # pixel size 1: module outline half width 4.5, the hole starts at the neighbours' outlines
    assert sd.fully_covered_radius(pixels, module, 1.0) == pytest.approx(
        math.hypot(4.5, 4.5)
    )


def test_pulse_time_and_spread():
    samples = np.zeros((3, 2, 40))
    for event, shift in enumerate((0, 1, 2)):
        samples[event, :, 20 + shift] = 10.0
    times = sc.pulse_times(samples, slice(0, 7))
    assert times[:, 0] == pytest.approx([19.5, 20.5, 21.5])
    assert sc.time_spread(times) == pytest.approx([0.0, 0.0])


def test_half_point():
    assert sc.half_point(
        np.array([10.0, 20.0]), np.array([0.25, 0.75])
    ) == pytest.approx(math.sqrt(200.0))
    with pytest.raises(ValueError, match="bracket"):
        sc.half_point(np.array([10.0, 20.0]), np.array([0.6, 0.9]))


def test_uv_efficiency(tmp_path):
    table = tmp_path / "qe.dat"
    table.write_text("# nm qe\n260 0.2\n300 0.4\n")
    out = sb.uv_efficiency(table, tmp_path / "uv.dat", 290.0)
    rows = np.loadtxt(out)
    assert np.all(rows[rows[:, 0] > 290.0, 1] == 0.0)
    assert np.interp(290.0, rows[:, 0], rows[:, 1]) == pytest.approx(0.35)


def test_rate_ratio():
    ratio, se = sc.rate_ratio(100, 100, 1000)
    assert ratio == pytest.approx(1.0)
    assert se == pytest.approx(0.14, rel=0.1)
    with pytest.raises(ValueError, match="no rate"):
        sc.rate_ratio(0, 5, 10)
