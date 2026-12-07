"""Synthetic-input tests of the S1 import analysis functions (no simulation models needed)."""

import math

import numpy as np
import pytest

from obdeect_validation.adapters import import_checks as ic


def test_analytic_focus_offset_lst_prod5():
    # 1/(1/f - 1/12 km) - f for f = 28 m: 6.55 cm within 0.1 cm (LST.pdf, Prod5)
    assert ic.analytic_focus_offset(2800.0) == pytest.approx(6.55, abs=0.02)


def test_analytic_focus_offset_small_limit():
    # Exact: 1/(1/f - 1/L) - f = f^2 / (L - f)
    f, distance = 1600.0, 1.2e6
    assert ic.analytic_focus_offset(f, distance) == pytest.approx(
        f * f / (distance - f), rel=1e-9
    )


def test_hexagon_area_flat_to_flat():
    # Regular hexagon with flat-to-flat width s has area sqrt(3)/2 s^2
    assert ic.hexagon_area(1.51) == pytest.approx(math.sqrt(3) / 2 * 1.51**2)
    assert ic.hexagon_area(np.array([1.0, 2.0])).tolist() == pytest.approx(
        [math.sqrt(3) / 2, 2 * math.sqrt(3)]
    )


def test_match_nearest_identity_and_offset():
    reference = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 2.0]])
    candidate = np.array([[0.0, 0.1], [1.0, -0.1], [0.0, 2.0]])
    index, distance = ic.match_nearest(reference, candidate)
    assert index.tolist() == [0, 1, 2]
    assert distance == pytest.approx([0.1, 0.1, 0.0])


def test_polynomial_and_asphere_conventions_agree():
    # Model file (cm, value[i] multiplies r^(2i), value[0] is the vertex) vs compiled asphere
    # (m, vertex + c_i (r/scale)^(2i), scale 0.01 m) describe the same surface.
    values = [2.0, 6.0e-4, -7.0e-10, 5.0e-15]  # cm
    asphere = {
        "vertex_z_m": 0.02,
        "radial_scale_m": 0.01,
        "coefficients_m": [0.0, 6.0e-4 * 1e-2, -7.0e-10 * 1e-2, 5.0e-15 * 1e-2],
    }
    r_cm = np.linspace(0.0, 200.0, 50)
    file_cm = ic.polynomial_sag_cm(values, r_cm)
    compiled_cm = ic.asphere_sag_m(asphere, r_cm / 100.0) * 100.0
    # c_i in m with scale 0.01 m: c (r_m/0.01)^(2i) = c * (r_cm)^(2i) * 1e-2 * ... check numerically
    assert np.allclose(file_cm, compiled_cm, rtol=0, atol=1e-9)


def test_secondary_frame_rotation_is_reflection_about_vertex_plus_terms():
    # Importer: vertex kept, polynomial terms negated -> expected = 2 v - file sag
    values = [310.84, 0.00229358, 2.8273e-08]
    r_cm = np.linspace(0.0, 90.0, 20)
    file_sag = ic.polynomial_sag_cm(values, r_cm)
    rotated = 2.0 * values[0] - file_sag
    negated = [values[0]] + [-c for c in values[1:]]
    assert np.allclose(rotated, ic.polynomial_sag_cm(negated, r_cm))


def _ring(radius, count=48):
    angles = np.linspace(0, 2 * np.pi, count, endpoint=False)
    return radius * np.cos(angles), radius * np.sin(angles)


def test_fov_from_layout_uniform_ring():
    # Two rings: inner at 50 cm and outer at 100 cm with 5 cm pitch on the outer ring.
    x_out, y_out = _ring(100.0, count=64)
    x_in, y_in = _ring(50.0, count=32)
    x = np.concatenate([x_in, x_out])
    y = np.concatenate([y_in, y_out])
    f_eff = 1000.0
    result = ic.fov_from_layout(x, y, f_eff)
    assert result["edge_radius_cm"] == pytest.approx(100.0)
    assert result["fov_diameter_deg"] == pytest.approx(2 * math.degrees(math.atan(0.1)))
    assert result["outer_pixels"] == 64
    assert result["covered_radius_cm"] == pytest.approx(
        100.0 - 0.5 * result["pixel_pitch_cm"]
    )


def test_fov_fully_covered_smaller_than_edge():
    x, y = np.meshgrid(np.arange(-10, 11, 2.0), np.arange(-10, 11, 2.0))
    result = ic.fov_from_layout(x.ravel(), y.ravel(), 215.191)
    assert result["covered_radius_cm"] < result["edge_radius_cm"]
    assert result["fully_covered_deg"] < result["fov_diameter_deg"]


def test_species_site_from_name():
    assert ic._site("LSTN-01") == "North"
    assert ic._site("MSTS-02") == "South"
    assert ic._site("SSTS-01") == "South"
