"""Analytic checks for the synthetic satellite-laser reference geometry."""

import math

import numpy as np
import pytest

from obdeect_validation.adapters import satellite_laser as sl


def test_local_basis_is_orthonormal_and_right_handed():
    for latitude, longitude in ((0.0, 0.0), (35.0, -112.0), (-60.0, 179.9)):
        basis = sl._basis(latitude, longitude)
        np.testing.assert_allclose(basis.T @ basis, np.eye(3), atol=1e-14)
        assert np.linalg.det(basis) == pytest.approx(1.0, abs=1e-14)


def test_receiver_ecef_matches_equatorial_height_contract():
    position = sl._receiver_ecef()
    expected = (sl.EARTH_RADIUS_M + sl.RECEIVER_HEIGHT_M) * np.asarray(
        [
            math.cos(math.radians(sl.RECEIVER_LONGITUDE_DEG)),
            math.sin(math.radians(sl.RECEIVER_LONGITUDE_DEG)),
            0.0,
        ]
    )
    np.testing.assert_allclose(position, expected, atol=1e-9)


def test_polarized_phase_ratio_has_expected_rayleigh_limits():
    # q along incident beam: both phase functions are maximal and their ratio is one.
    q = np.asarray([-1.0, 0.0, 0.0])
    mu = -q[0]
    ratio = 2.0 * (1.0 - q[1] ** 2) / (1.0 + mu**2)
    assert ratio == pytest.approx(1.0)
    # At 90 degrees, q parallel to E gives a polarized null; perpendicular gives factor two.
    parallel = np.asarray([0.0, 1.0, 0.0])
    perpendicular = np.asarray([0.0, 0.0, 1.0])
    assert 2.0 * (1.0 - parallel[1] ** 2) == 0.0
    assert 2.0 * (1.0 - perpendicular[1] ** 2) == pytest.approx(2.0)
