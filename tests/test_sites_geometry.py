"""Unit tests of the site geometry helpers (synthetic inputs; pyproj where installed)."""

import math

import numpy as np
import pytest

from obdeect_validation.adapters import site_geometry as geo


def test_somigliana_gravity_values():
    assert geo.somigliana_gravity(0.0) == pytest.approx(9.7803267, abs=1e-6)
    assert geo.somigliana_gravity(90.0) == pytest.approx(
        9.8321849, abs=1e-5
    )  # truncated series


def test_closed_form_equals_integrated_gravity_to_quadrature_error():
    h = np.linspace(0.0, 100e3, 51)
    a = geo.geopotential_closed_form(h, -24.683429)
    b = geo.geopotential_integrated(h, -24.683429)
    assert (
        np.max(np.abs(a - b)) < 5.0
    )  # G-ANA 5 m; analytically identical, quadrature only


def test_geopotential_correction_grows_with_height():
    metrics = geo.geopotential_metrics(np.array([0.0, 10.0, 100.0]), 28.76)
    # geometric minus geopotential ~ h^2/R: about 1.6 km at 100 km
    assert 1000.0 < metrics["geometric_minus_geopotential_at_100km_m"] < 2000.0
    assert metrics["max_abs_A_minus_B_m"] < 5.0


def test_geopot_cc_fit_fails_above_10_km():
    z = np.array([5000.0, 100000.0])
    closed = geo.geopotential_closed_form(z, 28.76)
    fit = geo.geopot_cc_fit(z, 28.76)
    assert abs(fit[0] - closed[0]) < 10.0
    assert abs(fit[1] - closed[1]) > 1000.0


def test_compare_positions_max_distance_and_shape_check():
    model = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]
    config = [[0.0, 0.0, 0.0], [10.0, 0.006, 0.008]]
    assert geo.compare_positions(model, config) == pytest.approx(0.01, abs=1e-12)
    with pytest.raises(ValueError):
        geo.compare_positions(model, [[0.0, 0.0, 0.0]])


def test_utm_round_trip_for_south_reference_point():
    pytest.importorskip("pyproj")
    east, north = geo.utm_from_latlon(-24.683429, -70.316345, 32719)
    assert math.hypot(east - 366822.0, north - 7269466.0) < 100.0


def test_layout_documents_have_expected_epsg():
    assert geo.DOC_REFERENCE_POINTS["OBS-North"]["epsg"] == 32628
    assert geo.DOC_REFERENCE_POINTS["OBS-South"]["epsg"] == 32719
