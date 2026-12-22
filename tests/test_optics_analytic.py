"""Unit tests of the analytic optics checks (optics-analytic), with synthetic inputs.

The sim_telarray and obdeect checks run in the case commands; these tests cover the pure
reference functions and the parameter mapping of obdeect's importer.
"""

import math

import numpy as np
import pytest

from obdeect_validation.adapters import optics_analytic as oa


def test_transmission_constant_for_method_zero():
    theta = np.linspace(0.0, 0.1, 5)
    values = oa.simtel_transmission(theta, [0.969, 0.0, 0.0, 0.0, 0.0, 0.0])
    assert np.allclose(values, 0.969)


def test_transmission_formula_mst_8_0_0_point():
    # T = p0 / (1 + p2 (sin theta / r3)^p4)^p5 with r3 = 4.136 deg in radians.
    theta = math.radians(3.0)
    r3 = math.radians(4.136)
    expected = 0.898 / (1.0 + 0.016 * (math.sin(theta) / r3) ** 1.705) ** 1.0
    actual = float(
        oa.simtel_transmission(theta, [0.898, 1.0, 0.016, 4.136, 1.705, 0.0])
    )
    assert actual == pytest.approx(expected, rel=1e-12)


def test_transmission_zero_defaults_power_two_and_outer_one():
    # sim_config.c: t4 == 0 -> 2; sim_imaging.c: t5 == 0 -> exponent 1.
    theta = math.radians(2.0)
    scale = math.radians(5.0)
    expected = 0.9 / (1.0 + 0.1 * (math.sin(theta) / scale) ** 2)
    actual = float(oa.simtel_transmission(theta, [0.9, 1, 0.1, 5.0, 0.0, 0.0]))
    assert actual == pytest.approx(expected, rel=1e-12)


def test_transmission_zero_scale_takes_camera_half_angle():
    theta = math.radians(1.0)
    half_angle = 0.02
    expected = 0.9 / (1.0 + 0.1 * (math.sin(theta) / half_angle) ** 2)
    actual = float(
        oa.simtel_transmission(theta, [0.9, 1, 0.1, 0.0, 2.0, 0.0], half_angle)
    )
    assert actual == pytest.approx(expected, rel=1e-12)


def test_transmission_zero_amplitude_is_constant():
    assert float(oa.simtel_transmission(0.3, [0.8, 1, 0.0, 4.0, 2.0, 0.0])) == 0.8


def test_obdeect_compiled_mst_mapping():
    compiled = oa.obdeect_compiled_transmission([0.898, 1.0, 0.016, 4.136, 1.705, 0.0])
    assert compiled["on_axis"] == 0.898
    assert compiled["amplitude"] == 0.016
    assert compiled["angular_scale_rad"] == pytest.approx(
        math.radians(4.136), rel=1e-15
    )
    assert compiled["power"] == 1.705
    assert compiled["outer_power"] == 1.0  # zero outer power means 1


def test_documented_kernel_matches_sim_telarray_formula():
    values = [0.898, 1.0, 0.016, 4.136, 1.705, 0.0]
    theta = np.radians(np.arange(0.0, 5.0 + 1e-9, 0.1))
    compiled = oa.obdeect_compiled_transmission(values)
    candidate = oa.documented_obdeect_transmission(compiled, theta)
    reference = oa.simtel_transmission(theta, values)
    assert np.max(np.abs(candidate - reference)) < 1e-12


def test_bilinear_is_exact_for_a_linear_function():
    x = np.array([0.0, 1.0, 3.0])
    y = np.array([0.0, 2.0, 4.0])
    grid = 2.0 * x[:, None] - 0.5 * y[None, :] + 1.0
    px, py = np.array([0.4, 2.7]), np.array([1.1, 3.9])
    assert np.allclose(oa.bilinear(x, y, grid, px, py), 2.0 * px - 0.5 * py + 1.0)


def test_bilinear_clamps_at_the_edges():
    x = np.array([0.0, 1.0])
    y = np.array([0.0, 1.0])
    grid = np.array([[1.0, 2.0], [3.0, 4.0]])
    # x clamps to 1, y clamps to 0: grid[1, 0] = 3.
    assert float(oa.bilinear(x, y, grid, 5.0, -3.0)) == 3.0


ECSV_HEADER = [
    "# %ECSV 1.0",
    "# ---",
    "# datatype:",
    "# - {name: wavelength, datatype: float64}",
    "# - {name: incidence_angle, datatype: float64}",
    "# - {name: reflectivity, datatype: float64}",
    "# schema: astropy-2.0",
]


def test_envelope_old_is_on_axis_and_fixed_is_maximum_over_angle(tmp_path):
    path = tmp_path / "table.ecsv"
    rows = [*ECSV_HEADER, "wavelength incidence_angle reflectivity"]
    for wl in (300.0, 400.0):
        for th, r in ((0.0, 0.5), (30.0, 0.7), (60.0, 0.6)):
            rows.append(f"{wl} {th} {r + (wl - 300.0) / 1000.0}")
    path.write_text("\n".join(rows) + "\n")
    wl_ax, th_ax, grid = oa.read_ecsv_grid(path, "reflectivity")
    wl = np.array([300.0, 350.0, 400.0])
    old = oa.envelope_old(wl_ax, th_ax, grid, wl)
    fixed = oa.envelope_fixed(wl_ax, th_ax, grid, wl)
    assert np.allclose(old, [0.5, 0.55, 0.6])
    assert np.allclose(fixed, [0.7, 0.75, 0.8])


def test_alignment_reduces_to_rms_without_coefficients():
    sigma = oa.alignment_sigma_simtel([0.0, 28.0, 60.0], 0.0019, 28.0, 0.0, 0.0)
    assert np.allclose(sigma, 0.0019)


def test_alignment_sim_telarray_form_at_60_degrees():
    # rms a, cos coefficient c (value 3), sin coefficient b (value 4), reference 31 deg.
    a, t0, c, b = 0.005, 31.0, 0.0135, 0.012
    theta = 60.0
    expected = math.sqrt(
        a * a
        + b * b * (math.sin(math.radians(theta)) - math.sin(math.radians(t0))) ** 2
        + c * c * (math.cos(math.radians(theta)) - math.cos(math.radians(t0))) ** 2
    )
    assert float(oa.alignment_sigma_simtel(theta, a, t0, c, b)) == pytest.approx(
        expected, rel=1e-12
    )


def test_obdeect_alignment_width_matches_formula_mst_values():
    values = [0.005, 31.0, 0.0135, 0.012]
    width_h, _ = oa.obdeect_alignment_widths(
        values, ["deg", "deg", None, None], zenith_deg=0.0
    )
    expected = oa.alignment_sigma_simtel(0.0, *values) * oa.DEG
    assert width_h == pytest.approx(expected, rel=1e-9)


def test_d80_analytic_outgoing():
    # D80 = 2 sqrt(-2 ln 0.2) sigma L = 3.5882 sigma L.
    assert oa.d80_analytic_outgoing(1e-3, 1.0) == pytest.approx(3.5882e-3, rel=1e-4)


def test_read_ecsv_grid_rejects_irregular_tables(tmp_path):
    path = tmp_path / "bad.ecsv"
    path.write_text(
        "\n".join(ECSV_HEADER)
        + "\nwavelength incidence_angle reflectivity\n300 0 0.5\n300 30 0.6\n400 0 0.5\n"
    )
    with pytest.raises(ValueError):
        oa.read_ecsv_grid(path, "reflectivity")
