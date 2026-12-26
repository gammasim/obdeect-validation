"""Pure functions of the adapters of the camera, trigger and LST shower plan rows."""

import math

import numpy as np
import pytest

from obdeect_validation.adapters import camera_pixel_tests as pixel
from obdeect_validation.adapters import camera_time_offsets as offsets
from obdeect_validation.adapters import shower_array_trigger as array
from obdeect_validation.adapters import shower_chain_params as params
from obdeect_validation.adapters import shower_muon_ring as muon
from obdeect_validation.adapters import trigger_group_turnon as turnon


def test_expected_samples_quantises_to_the_centre_of_the_phase_bin():
    values = offsets.expected_samples(
        np.array([0.05]), 0.0, 3, 4.0, [0.0, 12.0], [0.0, 1.0]
    )
    quantised = 0.5 * 4.0 / offsets.PHASES
    expected = (
        offsets.PEDESTAL
        + offsets.AMPLITUDE * (np.array([4.0, 8.0, 12.0]) - quantised) / 12.0
    )
    assert values[0] == pytest.approx(expected)


def test_analytic_offsets_are_zero_without_spread():
    parameters = {
        "pm_transit_time": {"value": [20.0, 9.7, 300.0, 1100.0]},
        "pm_gain_index": {"value": 4.0},
        "transit_time_compensate_step": {"value": 0.0},
    }
    assert offsets.analytic_offsets(parameters, 100, 1) == pytest.approx(0.0)


def test_peak_times_finds_the_peak_of_the_template():
    shape_x = np.arange(0.0, 41.0)
    shape_y = np.exp(-0.5 * ((shape_x - 20.0) / 4.0) ** 2)
    fit_offsets, templates = pixel.pulse_templates(shape_x, shape_y, 4.0)
    trace = np.interp(np.arange(20) * 4.0 - 33.0 + 20.0, shape_x, shape_y)
    sample, fit = pixel.peak_times(trace[None, :], fit_offsets, templates, 4.0)
    assert sample[0] == pytest.approx(32.0)
    assert fit[0] == pytest.approx(33.0, abs=0.05)


def test_half_point_interpolates_and_needs_a_bracket():
    assert turnon.half_point([1.0, 2.0, 3.0], [0.0, 0.25, 0.75]) == pytest.approx(2.5)
    with pytest.raises(ValueError, match="bracket"):
        turnon.half_point([1.0, 2.0], [0.6, 0.9])


def test_nominal_pixels_zeroes_run_level_variations_only():
    variations = {"qe_relative_sigma": 0.1, "pedestal_sigma": [1.0, 2.0], "other": 3.0}
    turnon.nominal_pixels(variations)
    assert variations == {
        "qe_relative_sigma": 0.0,
        "pedestal_sigma": [0.0, 0.0],
        "other": 3.0,
    }


@pytest.mark.parametrize(("kind", "size"), [("analog_sum", 4), ("majority", 3)])
def test_flashed_pixels_of_the_central_group(kind, size):
    # a compact rhombus at the centre and an outer group
    x = [0.0, 1.0, 0.5, 1.5, 20.0, 21.0]
    y = [0.0, 0.0, math.sqrt(3) / 2, math.sqrt(3) / 2, 0.0, 0.0]
    model = {
        "pixel_size": 1.0,
        "pixels": {"x": x, "y": y, "enabled": [1] * 6},
        "trigger": {
            "kind": kind,
            "groups": [
                {"pixels": [4, 5], "required": [1, 0]},
                {"pixels": [0, 1, 2, 3], "required": [0, 1, 0, 0]},
            ],
        },
    }
    members = turnon.flashed_pixels(model)
    assert len(members) == size
    assert set(members) <= {0, 1, 2, 3}


def test_impact_distance_is_perpendicular_to_the_axis():
    assert array.impact_distance_m((1000, 0), (0, 0), 0.0, 0.0) == pytest.approx(10.0)
    zenith = math.radians(60.0)
    assert array.impact_distance_m((1000, 0), (0, 0), zenith, 0.0) == pytest.approx(5.0)


def test_binned_rows_pair_the_trigger_flags():
    rows = array.binned_rows(
        [50.0, 50.0, 200.0, 200.0],
        [True, False, True, True],
        [True, True, True, True],
        [1, 2, 3, 4],
        (30.0, 100.0, 300.0),
    )
    assert [row["value"] for row in rows] == [0.5, 0.0]
    assert rows[0]["reference_fraction"] == 0.5


def test_scale_low_gain_keeps_the_pedestal_and_the_high_gain():
    adc = np.full((2, 1, 10), 100.0)
    adc[:, 0, 9] = 200.0
    events = {"1": {"telescope_events": {1: {"adc_samples": adc}}}}
    params.scale_low_gain(events, 1.5)
    scaled = events["1"]["telescope_events"][1]["adc_samples"]
    assert scaled[1, 0, 9] == pytest.approx(250.0)
    assert scaled[1, 0, 0] == pytest.approx(100.0)
    assert scaled[0, 0, 9] == pytest.approx(200.0)


def test_muon_chord_length():
    assert muon.chord_length(0.3, 0.0, 11.5) == pytest.approx(11.5)
    assert muon.chord_length(0.0, 5.0, 11.5) == pytest.approx(6.5)
    assert muon.chord_length(math.pi, 5.0, 11.5) == pytest.approx(16.5)
    # outside the dish: only directions across it
    assert muon.chord_length(0.0, 12.0, 11.5) == pytest.approx(0.0)
    assert muon.chord_length(math.pi, 12.0, 11.5) == pytest.approx(23.0)


def test_muon_circle_fit_and_ring_quantities():
    grid = np.arange(-2.0, 2.0, 0.05)
    x, y = (a.ravel() for a in np.meshgrid(grid, grid))
    pe = 100.0 * np.exp(-0.5 * ((np.hypot(x - 0.2, y + 0.1) - 1.0) / 0.08) ** 2)
    cx, cy, radius = muon.fit_circle(x, y, pe)
    assert (cx, cy, radius) == pytest.approx((0.2, -0.1, 1.0), abs=0.02)
    arcs, width = muon.ring_quantities(x, y, pe, (cx, cy, radius))
    assert arcs.std() / arcs.mean() < 0.05
    assert width == pytest.approx(0.08, abs=0.01)
