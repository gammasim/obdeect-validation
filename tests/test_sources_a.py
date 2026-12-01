"""Pure helpers of the calibration-source adapter (source_camera)."""

import numpy as np
import pytest

from obdeect_validation.adapters import source_camera as sc


def _stream(n, seed, shift=0.0, tshift=0.0):
    rng = np.random.default_rng(seed)
    return {
        "cx": rng.normal(shift, 0.01, n),
        "cy": rng.normal(0.0, 0.01, n),
        "cz": -np.ones(n),
        "t": rng.normal(53.4 + tshift, 0.04, n),
        "z": np.full(n, 16.0),
        "w": np.ones(n),
        "wavelength": np.full(n, 400.0),
        "r": np.full(n, 10.0),
    }


def test_ks_snaps_round_off_zeros():
    d, p = sc._ks(np.zeros(100), np.full(100, 6.1e-17))
    assert d == 0.0
    assert p == pytest.approx(1.0)


def test_ks_detects_shape_difference():
    rng = np.random.default_rng(1)
    d, p = sc._ks(rng.normal(0, 1, 20000), rng.normal(0.2, 1, 20000))
    assert d > 0.05 and p < 1e-3


def test_emission_identical_streams_have_no_flags():
    a, b = _stream(5000, 1), _stream(5000, 2)
    m = sc.emission_metrics([2500.0, 2500.0], a, [2500.0, 2500.0], b, "none")
    assert m["photon_ratio_limit_exceeded"] == 0
    assert m["t_mean_limit_exceeded"] == 0
    assert m["event_count_delta"] == 0


def test_emission_flags_normalisation_and_timing():
    a, b = _stream(5000, 1), _stream(5000, 2, tshift=0.5)
    m = sc.emission_metrics([2600.0, 2600.0], a, [2500.0, 2500.0], b, "none")
    assert m["photon_ratio_limit_exceeded"] == 1
    assert m["t_mean_limit_exceeded"] == 1


def test_emission_single_event_uses_poisson_error():
    a, b = _stream(5000, 1), _stream(5000, 2)
    m = sc.emission_metrics([400000.0], a, [399959.0], b, "none")
    assert np.isfinite(m["photon_ratio_se"])
    assert m["photon_ratio_limit_exceeded"] == 0


def test_emission_excludes_reference_bunches_beyond_fiducial_radius():
    a, b = _stream(5000, 1), _stream(5000, 2)
    b["t"] = b["t"].copy()
    b["t"][:50] = -2.2e8
    b["r"] = b["r"].copy()
    b["r"][:50] = 2.0e4
    m = sc.emission_metrics([2500.0, 2500.0], a, [2500.0, 2500.0], b, "none")
    assert m["t_reference_outside_radius_fraction"] == pytest.approx(50 / 5000)
    assert abs(m["t_mean_reference"]) < 100
    assert m["t_mean_limit_exceeded"] == 0


def test_camera_identical_samples_pass():
    rng = np.random.default_rng(3)
    pe = {1: (rng.poisson(100, 500).astype(float), rng.poisson(5, 1855).astype(float))}
    m = sc.camera_metrics(pe, pe)
    assert m["pe_ratio"] == pytest.approx(1.0)
    assert m["pe_ratio_limit_exceeded"] == 0
    assert m["image_reduced_chi2"] == pytest.approx(0.0)
    assert m["image_chi2_limit_exceeded"] == 0


def test_camera_flags_gain_difference():
    rng = np.random.default_rng(4)
    a = {1: (rng.poisson(100, 800).astype(float), rng.poisson(5, 1855).astype(float))}
    b = {1: (rng.poisson(120, 800).astype(float), rng.poisson(5, 1855).astype(float))}
    m = sc.camera_metrics(a, b)
    assert m["pe_ratio"] == pytest.approx(1.2, rel=0.03)
    assert m["pe_ratio_limit_exceeded"] == 1


def test_camera_requires_common_telescope():
    with pytest.raises(ValueError):
        sc.camera_metrics({1: (np.ones(3), np.ones(4))}, {2: (np.ones(3), np.ones(4))})


def test_accepted_ratio_ignores_photons_outside_the_radius():
    # Native photons from z = 1000 m on axis land at r = 1000 m * |cx|; half land beyond 14 m.
    cx = np.r_[np.full(500, 0.010), np.full(500, 0.0150)]
    native = {
        "x": np.zeros(1000),
        "y": np.zeros(1000),
        "z": np.full(1000, 1000.0),
        "cx": cx,
        "cy": np.zeros(1000),
        "cz": -np.sqrt(1 - cx**2),
        "w": np.ones(1000),
    }
    reference = {"r": np.full(500, 1000.0), "w": np.ones(500)}
    ratio, se = sc.accepted_ratio(native, 1, reference, 1, 1400.0)
    assert ratio == pytest.approx(1.0)
    assert se > 0


def test_air_index_integral_flat_and_log_linear_profiles():
    flat = sc.index_integral_m([0.0, 1000.0, 2000.0], [2e-4, 2e-4, 2e-4], 0.0, 1000.0)
    assert flat == pytest.approx(0.2)
    # n-1 from 1e-4 to 1e-3 over 1000 m, log-linear: (y1 - y0) / k with k = ln(10) / 1000 m.
    loglin = sc.index_integral_m([0.0, 1000.0], [1e-4, 1e-3], 0.0, 1000.0)
    assert loglin == pytest.approx(9e-4 * 1000.0 / np.log(10.0), rel=1e-12)
    with pytest.raises(ValueError):
        sc.index_integral_m([0.0, 1000.0], [1e-4, 1e-3], 0.0, 1500.0)


def test_air_delay_scales_with_inverse_cosine_and_ignores_upward_photons():
    heights, nm1 = [0.0, 1000.0, 2000.0], [2e-4, 2e-4, 2e-4]
    cz = np.array([-1.0, -0.5, 0.5])
    delay = sc.air_delay_ns(np.full(3, 1000.0), cz, heights, nm1, 0.0)
    # 0.2 m of air at n-1 = 2e-4 takes 0.2 / c = 0.667 ns at vertical incidence; slanted paths
    # are longer by 1/|cz|.
    assert delay[0] == pytest.approx(0.2 / sc.C_M_NS)
    assert delay[1] == pytest.approx(2 * 0.2 / sc.C_M_NS)
    assert delay[2] == 0.0


def test_load_atmprof_reads_altitude_and_index_columns(tmp_path):
    table = tmp_path / "atmprof.dat"
    table.write_text(
        "# comment\n 0.000 0.1E-02 0.1E+04 0.27E-03\n 1.000 0.1E-02 0.9E+03 0.25E-03\n"
    )
    heights, nm1 = sc.load_atmprof(table)
    assert heights.tolist() == pytest.approx([0.0, 1000.0])
    assert nm1.tolist() == pytest.approx([2.7e-4, 2.5e-4])


def test_plotted_times_are_the_compared_arrival_times():
    # obdeect photons start at the flasher (t = 0, z = 16 m); the reference records arrival
    # times on the plane z = 0. The plot must show both at the arrival plane.
    native = _stream(1000, 3)
    native["t"] = np.zeros(1000)
    native["x"], native["y"] = np.zeros(1000), np.zeros(1000)
    reference = _stream(1000, 4)
    t_native, t_reference = sc.compared_times(
        native, reference, {"time_correction": "geometric"}
    )
    flight = 16.0 / sc.C_M_NS
    assert np.allclose(t_native, flight)
    assert abs(t_native.mean() - t_reference.mean()) < 0.5
    m = sc.emission_metrics([1000.0], native, [1000.0], reference, "geometric")
    assert m["t_mean_native"] == pytest.approx(np.mean(t_native))


def test_plane_path_sky_and_camera_frame_photons():
    """Sky photons above the plane (cz < 0) and camera-frame photons (cz > 0, z <= 0) reach it;
    photons moving away from the plane do not (docs/stream/format.md, camera frame convention)."""
    path, toward = sc.plane_path([16.0, -16.0, 0.0, 16.0], [-1.0, 1.0, 1.0, 1.0])
    assert toward.tolist() == [True, True, True, False]
    assert path[:3] == pytest.approx([16.0, 16.0, 0.0])
    assert path[3] == 0.0


def test_camera_frame_flasher_arrival_matches_sky_geometry():
    """A camera-frame photon at z = -16 m (cz > 0) arrives after the slant path 16 m / cz, as the
    sky photon at z = +16 m (cz < 0) with the same (cx, cy) does."""
    n = 1000
    rng = np.random.default_rng(3)
    cx, cy = rng.normal(0.0, 0.01, n), rng.normal(0.0, 0.01, n)
    cz = np.sqrt(1.0 - cx**2 - cy**2)
    zeros = np.zeros(n)
    camera = {
        "x": zeros,
        "y": zeros,
        "cx": cx,
        "cy": cy,
        "cz": cz,
        "z": np.full(n, -16.0),
        "t": zeros,
    }
    sky = {
        "x": zeros,
        "y": zeros,
        "cx": cx,
        "cy": cy,
        "cz": -cz,
        "z": np.full(n, 16.0),
        "t": zeros,
    }
    t_camera, ok_camera, _, _ = sc.emission_times(
        camera, {"r": np.zeros(n)}, "geometric"
    )
    t_sky, ok_sky, _, _ = sc.emission_times(sky, {"r": np.zeros(n)}, "geometric")
    assert t_camera == pytest.approx(t_sky)
    np.testing.assert_allclose(t_camera, 16.0 / (cz * sc.C_M_NS))
    assert ok_camera.all() and ok_sky.all()


def test_ks_gate_is_significance_only():
    # Fail below KS_P_LIMIT, pass above it, whatever the distance D (kept in the details).
    assert sc.KS_P_LIMIT == 1e-4
    assert sc._ks_flag(1e-5) == 1
    assert sc._ks_flag(1e-3) == 0
    assert sc._ks_flag(1.0) == 0


def test_ks_gate_flags_significant_small_shift():
    # Large samples: a shift of 0.02 sd gives D < 0.01 but is highly significant. The old gate
    # (D >= 0.01 AND p <= 1e-3) passed this; the significance gate must flag it.
    rng = np.random.default_rng(7)
    d, p = sc._ks(rng.normal(0.0, 1.0, 200000), rng.normal(0.02, 1.0, 200000))
    assert d < 0.01
    assert p < sc.KS_P_LIMIT
    assert sc._ks_flag(p) == 1
