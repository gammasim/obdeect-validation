"""Pulsed-laser port of the old laser-beam geometry (laser_pulse.py): FoV crossing, pulse energy."""

import math

import numpy as np
import pytest

from obdeect_validation.adapters import laser_pulse as lp

PLANCK = 6.62607015e-34
C = 299792458.0


def brute_force_crossing(origin, beam, axis, half_deg, step=0.01, s_max=5000.0):
    """Entry and exit by sampling the cone (independent of the quadratic)."""
    tan = math.tan(math.radians(half_deg))
    inside = []
    for i in range(int(s_max / step) + 1):
        s = i * step
        p = np.asarray(origin, float) + s * beam
        ax = float(p @ axis)
        perp = math.sqrt(max(float(p @ p) - ax * ax, 0.0))
        if ax > 0 and perp <= tan * ax:
            inside.append(s)
    return inside[0], inside[-1]


def test_laser_beam_fov_crossing_matches_sampling():
    pulse = lp.pulse_for_fov((1000.0, 0.0, 0.0), 60.0, 180.0)
    enter, exit_ = brute_force_crossing(
        (1000.0, 0.0, 0.0), np.asarray(pulse["beam"]), lp.unit_vector(30.0, 0.0), 7.5
    )
    assert pulse["s_enter_m"] == pytest.approx(enter, abs=0.011)
    assert pulse["s_exit_m"] == pytest.approx(exit_, abs=0.011)
    # Old reference values (1000 per m x FoV length; entry at z = 400.1 m above the observation level).
    assert pulse["path_length_m"] == pytest.approx(131.6524976, abs=1e-6)
    assert pulse["start_height_m"] == pytest.approx(400.0995775, abs=1e-6)


def test_pulse_energy_gives_the_photon_number():
    pulse = lp.pulse_for_fov((1000.0, 0.0, 0.0), 60.0, 180.0)
    assert pulse["photons"] == pytest.approx(1000.0 * pulse["path_length_m"], rel=1e-12)
    # E = N h c / lambda, and back again.
    assert pulse["pulse_energy_j"] == pytest.approx(
        pulse["photons"] * PLANCK * C / (355e-9), rel=1e-12
    )
    assert pulse["pulse_energy_j"] * 355e-9 / (PLANCK * C) == pytest.approx(
        pulse["photons"], rel=1e-12
    )


def test_scattered_geometry_is_downward_and_below_the_laser():
    pulse = lp.pulse_for_fov((-1000.0, 0.0, 3000.0), 108.5, 0.0)
    assert pulse["beam"][2] < 0.0
    assert 0.0 < pulse["start_height_m"] < 3000.0
    assert pulse["path_length_m"] == pytest.approx(693.5936608, abs=1e-6)


def test_beam_missing_the_field_of_view_is_rejected():
    # Horizontal beam at 1 km from the telescope, travelling sideways: the cone (30 +- 7.5 deg) is not hit.
    with pytest.raises(ValueError, match="does not cross"):
        lp.fov_crossing(
            (1000.0, 0.0, 0.0),
            np.array([0.0, 1.0, 0.0]),
            lp.unit_vector(30.0, 0.0),
            7.5,
        )


def test_laser_beam_uses_the_reference_position_on_the_observation_level():
    """The obdeect laser is the reference laser (z = 0): no 1 m height offset any more."""
    from obdeect_validation.adapters import source_comparison as sc

    assert sc.LASER["laser_position_m"] == (1000.0, 0.0, 0.0)
    assert "obdeect_laser_height_m" not in sc.LASER
    pulse = lp.pulse_for_fov(
        sc.LASER["laser_position_m"], sc.LASER["beam_zenith_deg"], 180.0
    )
    assert pulse["beam"][2] > 0.0  # upward: valid for a laser at the observation level
    assert pulse["start_height_m"] == pytest.approx(400.0995775, abs=1e-6)
