"""Unit tests of the optics-gaps analysis functions (synthetic data, no simulation models needed)."""

import math

import numpy as np
import pytest

from obdeect_validation.adapters import optics_details as od


def _gaussian_points(n=20000, sigma=1.0, seed=1):
    rng = np.random.default_rng(seed)
    return rng.normal(0.0, sigma, n), rng.normal(0.0, sigma, n)


def test_direction_is_unit_vector_and_on_axis_at_zero():
    assert od.direction(0.0, 0.0) == pytest.approx((0.0, 0.0, 1.0))
    v = od.direction(1.5, -0.7)
    assert math.sqrt(sum(c * c for c in v)) == pytest.approx(1.0)


def test_vogel_offsets_inside_radius_and_count():
    points = od.vogel_offsets(2.0, 31)
    assert len(points) == 31
    assert max(math.hypot(x, y) for x, y in points) < 2.0
    with pytest.raises(od.AdapterError):
        od.vogel_offsets(2.0, 0)


def test_cumulative_fraction_monotonic_and_bounded():
    x, y = _gaussian_points(sigma=0.5)
    radii = np.linspace(0.0, 3.0, 31)  # 6 sigma: all photons inside
    frac = od.cumulative_fraction(x, y, radii)
    assert np.all(np.diff(frac) >= 0)
    assert frac[0] == pytest.approx(0.0, abs=0.01)
    assert frac[-1] == pytest.approx(1.0)


def test_radius_about_gaussian_matches_analytic_d68():
    # For a 2-D Gaussian, the radius containing fraction f is sigma sqrt(-2 ln(1-f)).
    x, y = _gaussian_points(n=200000, sigma=1.0)
    expected = math.sqrt(-2.0 * math.log(1.0 - 0.68))
    got = od.radius_about(x, y, 0.68, (float(x.mean()), float(y.mean())))
    assert got == pytest.approx(expected, rel=0.02)


def test_optimised_centre_never_worse_than_centroid():
    rng = np.random.default_rng(3)
    # Two-component cloud: the centroid sits between the components, the optimum does not.
    x = np.concatenate([rng.normal(-1.0, 0.1, 3000), rng.normal(1.0, 0.1, 7000)])
    y = rng.normal(0.0, 0.1, 10000)
    centroid = (float(x.mean()), float(y.mean()))
    at_centroid = od.radius_about(x, y, 0.68, centroid)
    best, centre = od.optimised_centre_radius(x, y, 0.68)
    assert best <= at_centroid + 1e-12
    assert centre[0] > 0.5  # the optimum follows the dominant component


def test_optimised_centre_needs_photons():
    with pytest.raises(od.AdapterError):
        od.optimised_centre_radius(np.array([]), np.array([]), 0.68)


def test_time_summary_rms_and_mean():
    t = np.array([1.0, 2.0, 3.0, 4.0])
    s = od.time_summary(t)
    assert s["mean_ns"] == pytest.approx(2.5)
    assert s["rms_ns"] == pytest.approx(np.std(t))
    assert s["n"] == 4
    with pytest.raises(od.AdapterError):
        od.time_summary([1.0])


def test_angle_summary_ignores_nan():
    s = od.angle_summary([10.0, 20.0, float("nan")])
    assert s["mean_deg"] == pytest.approx(15.0)
    assert s["n"] == 2
    with pytest.raises(od.AdapterError):
        od.angle_summary([float("nan")])


def test_status_fractions_sum_to_one():
    names = ("detected", "blocked", "missed_primary")
    status = np.array([0, 0, 1, 2, 0, 1])
    f = od.status_fractions(status, names)
    assert f == pytest.approx(
        {"detected": 0.5, "blocked": 2 / 6, "missed_primary": 1 / 6}
    )
    assert sum(f.values()) == pytest.approx(1.0)


def test_reflectivity_mean_selects_wavelength_window():
    values = [[0.9], [0.8], [0.7], [0.6]]  # wavelengths 300, 310, 320, 330 nm
    assert od.reflectivity_mean(300.0, 10.0, values, 300.0, 310.0) == pytest.approx(
        0.85
    )
    assert od.reflectivity_mean(300.0, 10.0, values, 300.0, 330.0) == pytest.approx(
        0.75
    )
    with pytest.raises(od.AdapterError):
        od.reflectivity_mean(300.0, 10.0, values, 500.0, 600.0)


def test_reflectivity_mean_flags_measured_difference():
    # The record uses percentage points: a 0.9 table against 0.886 gives +1.4 pp.
    mean = od.reflectivity_mean(300.0, 1.0, [[0.9]] * 251, 300.0, 550.0)
    assert 100.0 * (mean - od.MEASURED_REFLECTIVITY["MLT"]) == pytest.approx(
        1.4, abs=1e-9
    )


def test_cherenkov_weight_and_total_efficiency():
    wl = np.array([300.0, 400.0, 500.0])
    w = od.cherenkov_weight(wl)
    assert w[0] > w[1] > w[2]
    eff = np.array([0.5, 0.5, 0.5])
    assert od.total_efficiency(wl, eff) == pytest.approx(0.5)
    eff2 = np.array([0.0, 1.0, 1.0])
    expected = float((w[1] + w[2]) / w.sum())
    assert od.total_efficiency(wl, eff2) == pytest.approx(expected)


def test_chain_efficiency_is_product():
    out = od.chain_efficiency([0.9, 0.5], [0.8, 1.0], [0.2, 0.4], [0.75, 0.5])
    assert out == pytest.approx([0.9 * 0.8 * 0.2 * 0.75, 0.5 * 1.0 * 0.4 * 0.5])


def test_read_imaging_list_skips_comments_and_misses():
    lines = [
        "# Telescope 1 header",
        "1 5 1.0 2.0 0 0 0 12.5 3 0 0 0 0 0",
        "1 -1 9.0 9.0 0 0 0 99.0 3 0 0 0 0 0",
        "",
        "1 7 -1.5 0.5 0 0 0 13.5 3 0 0 0 0 0",
    ]
    data = od.read_imaging_list(lines)
    assert data["pixel"].tolist() == [5, 7]
    assert data["time_ns"] == pytest.approx([12.5, 13.5])
    assert data["x_cm"] == pytest.approx([1.0, -1.5])


def test_arrival_comparison_cancels_time_origin():
    obd = {
        "0deg": {"rms_ns": 1.0, "mean_ns": 100.0},
        "1deg": {"rms_ns": 2.0, "mean_ns": 100.5},
    }
    sim = {
        "0deg": {"rms_ns": 1.0, "mean_ns": 90.0},
        "1deg": {"rms_ns": 2.0, "mean_ns": 90.5},
    }
    out = od.arrival_comparison(obd, sim)
    assert out["rms_rel_1deg"] == pytest.approx(0.0)
    assert out["delay_diff_1deg_ns"] == pytest.approx(0.0)
    with pytest.raises(od.AdapterError):
        od.arrival_comparison(obd, {"0deg": sim["0deg"]})


def test_single_facet_document_is_on_axis():
    facet = {
        "id": 0,
        "centre_m": [10.0, 2.0, 0.5],
        "normal": [0.1, 0.0, 0.99],
        "tangent": [1.0, 0.0, 0.0],
        "map_tangent": [0.0, 1.0, 0.0],
        "shape": "hexagon_flat_y",
        "diameter_m": 1.5,
        "radius_of_curvature_m": 20.0,
    }
    document = {
        "optics": {
            "primary": {
                "facets": [facet, dict(facet, id=1)],
                "vertex_z_m": -1.0,
                "reflectivity": {
                    "wavelength_min_nm": 200.0,
                    "wavelength_step_nm": 1.0,
                    "incidence_deg": [0.0],
                    "values": [[1.0]] * 600,
                },
                "scatter": {
                    "sigma1_rad": 0.0,
                    "fraction2": 0.0,
                    "sigma2_rad": 0.0,
                    "method": "outgoing_angles",
                },
            },
            "secondary": None,
            "secondary_blocks_incoming": False,
            "focal_surface": {"id": 1, "plane_z_m": 5.0},
            "obscurers": [{"id": 9, "name": "x"}],
            "telescope_transmission": {
                "on_axis": 1.0,
                "amplitude": 0.0,
                "angular_scale_rad": 1.0,
                "power": 2.0,
                "outer_power": 1.0,
            },
            "propagation_group_index": 1.0,
            "axes_offset_m": [1.0, 1.0, 1.0],
        },
        "sampling": {"disk_radius_m": 5.0, "disk_z_m": 0.0, "start_z_m": 30.0},
        "format": None,
        "provenance": {},
        "notes": [],
        "sha256": "",
    }
    single = od.single_facet_document(document, facet, plane_z_m=20.0)
    f = single["optics"]["primary"]["facets"]
    assert len(f) == 1
    assert f[0]["centre_m"] == [0.0, 0.0, 0.0]
    assert f[0]["normal"] == [0.0, 0.0, 1.0]
    assert single["optics"]["focal_surface"]["plane_z_m"] == 20.0
    assert single["optics"]["obscurers"] == []
    assert single["optics"]["axes_offset_m"] == [0.0, 0.0, 0.0]
    assert single["sampling"]["disk_radius_m"] >= 0.9


def test_aperture_area_hexagons_and_asphere():
    facets = {"optics": {"primary": {"facets": [{"diameter_m": 1.0}] * 2}}}
    assert od.aperture_area_m2(facets) == pytest.approx(2 * math.sqrt(3.0) / 2.0)
    asphere = {"optics": {"primary": {"asphere": {"outer_radius_m": 2.0}}}}
    assert od.aperture_area_m2(asphere) == pytest.approx(math.pi * 4.0)
    with pytest.raises(od.AdapterError):
        od.aperture_area_m2({"optics": {"primary": {}}})


def test_aperture_weight_scales_sampled_disc_to_aperture():
    out = {"weight": np.array([1.0, 0.0, 1.0, 1.0])}
    assert od.aperture_weight(out, 4, 10.0, 5.0) == pytest.approx(3.0 / 4.0 * 2.0)
    mask = np.array([1.0, 0.0, 0.0, 0.0])
    assert od.aperture_weight(out, 4, 10.0, 5.0, mask=mask) == pytest.approx(0.25 * 2.0)


def test_not_implemented_list_has_reasons():
    assert set(od.NOT_IMPLEMENTED) >= {"MST-OPT-07", "SST-OPT-09", "sim_telarray side"}
    assert all(isinstance(v, str) and v for v in od.NOT_IMPLEMENTED.values())
