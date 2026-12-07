"""Unit tests of the calibration-device analysis functions (synthetic inputs, no obdeect)."""

import math

import numpy as np
import pytest

from obdeect_validation import gates
from obdeect_validation.adapters import cal_methods as cm


def test_gauss_exp_round_trip_from_rise_and_fall():
    sigma, tau = cm.gauss_exp_from_rise_fall(0.4, 1.59)
    t_rise, t_fall = cm._edge_times(sigma, tau)
    assert t_rise[1] - t_rise[0] == pytest.approx(0.4, rel=1e-4)
    assert t_fall[0] - t_fall[1] == pytest.approx(1.59, rel=1e-4)
    assert 0 < sigma < tau


def test_emg_pdf_normalised_and_mean():
    sigma, tau = 0.3, 0.7
    t = np.linspace(-10, 10, 200001)
    pdf = cm.emg_pdf(t, -tau, sigma, tau)
    assert np.trapezoid(pdf, t) == pytest.approx(1.0, abs=1e-6)
    mean = np.trapezoid(t * pdf, t)
    assert mean == pytest.approx(
        0.0, abs=1e-5
    )  # obdeect convention: exponential mean removed


def test_filled_cone_and_gauss_cdfs():
    u0 = 1 - math.cos(math.radians(2.5))
    assert cm.filled_cone_u_cdf(u0 / 2, u0) == pytest.approx(0.5)
    sigma = math.radians(11.0)
    # Fraction of the solid-angle-weighted Gaussian inside one sigma: 1 - exp(-1/2) (within the
    # 5-sigma truncation, which changes it by ~1e-6).
    u1 = 1 - math.cos(sigma)
    # Solid-angle weighting (sin theta) moves the small-angle value 1 - exp(-1/2) by ~4e-3.
    assert cm.gauss_u_cdf(u1, sigma) == pytest.approx(1 - math.exp(-0.5), abs=1e-2)
    assert cm.gauss_u_cdf(0.0, sigma) == pytest.approx(0.0, abs=1e-9)
    assert cm.gauss_u_cdf(
        1 - math.cos(cm.gauss_theta_max(sigma)), sigma
    ) == pytest.approx(1.0)


def test_gauss2d_fit_recovers_sigma():
    rng = np.random.default_rng(1)
    edges = np.arange(-0.6, 0.6 + 1e-9, 0.02)
    xc = 0.5 * (edges[1:] + edges[:-1])
    xg, yg = np.meshgrid(xc, xc)
    truth = (1e4, 0.0, 0.0, 0.19, 0.0)
    expected = cm.gauss2d(truth, xg.ravel(), yg.ravel())
    counts = rng.poisson(expected).astype(float)
    fit = cm.gauss2d_fit(xg.ravel(), yg.ravel(), counts)
    assert fit["converged"]
    assert fit["sigma"] == pytest.approx(0.19, abs=5 * fit["sigma_error"] + 1e-4)
    assert 0.5 < fit["chi2_ndf"] < 1.6


def test_gauss2d_fit_rejects_empty_map():
    with pytest.raises(ValueError):
        cm.gauss2d_fit(np.zeros(20), np.zeros(20), np.zeros(20))


def test_hit_fraction_matches_cone_formula():
    assert cm.hit_fraction_isotropic_sphere(1000.0, 12.5) == pytest.approx(
        3.906402599812564e-05, rel=1e-9
    )
    with pytest.raises(ValueError):
        cm.hit_fraction_isotropic_sphere(10.0, 12.5)


def test_uniformity_flat_field_and_expected():
    rms, mean, n = cm.uniformity(np.full(100, 50.0))
    assert rms == 0.0 and mean == 50.0 and n == 100
    rms2, _, _ = cm.uniformity(np.array([10.0, 20.0]), expected=np.array([10.0, 10.0]))
    assert rms2 == pytest.approx(1.0 / 3.0)  # ratios 1, 2: rms 0.5 over mean 1.5


def test_radial_azimuthal_density_uniform_disc():
    rng = np.random.default_rng(2)
    n = 400000
    r = np.sqrt(rng.uniform(0, 1.0**2, n))
    phi = rng.uniform(0, 2 * math.pi, n)
    x, y = r * np.cos(phi), r * np.sin(phi)
    edges = np.linspace(0, 1.0, 6)
    radial, err, az = cm.radial_azimuthal_density(x, y, None, edges, n_sectors=4)
    expected = n / (math.pi * 1.0**2)
    assert np.allclose(radial, expected, rtol=0.03)
    assert np.allclose(az, expected, rtol=0.1)
    assert np.all(err > 0)


def test_ratio_inputs_drop_empty_reference():
    diff, se = cm.ratio_equivalence_inputs(
        [2.0, 1.0], [1.0, 0.0], [0.1, 0.1], [0.1, 0.1]
    )
    assert diff[0] == pytest.approx(1.0)
    assert np.isnan(diff[1]) and np.isnan(se[1])


def test_time_vs_radius_and_quantisation():
    r = np.array([0.1, 0.2, 0.3, 0.4])
    t = np.array([1.0, 1.0, 2.0, 2.0])
    means, _errors = cm.time_vs_radius(r, t, np.array([0.0, 0.25, 0.5]))
    assert means.tolist() == pytest.approx([1.0, 2.0])
    assert cm.quantise_time(0.04) == pytest.approx(1 / 32)


def test_path_arrival_time_is_distance_over_c():
    t = cm.path_length_arrival_time(
        np.array([0.0, 0.0, 1000.0]), np.array([[0.0, 0.0, 0.0]])
    )
    assert t[0] == pytest.approx(1000.0 / cm.C_M_NS)


def test_event_rms_and_holm():
    rel, mean, n = cm.event_rms_over_mean([100.0, 100.0, 100.0])
    assert rel == 0.0 and mean == 100.0 and n == 3
    assert gates.holm([0.0001, 0.5], 0.001) == [True, False]


def test_frank_tamm_matches_source_comparison():
    from obdeect_validation.adapters import source_comparison as sc

    ours = cm.frank_tamm_yield_per_m(2.9e-4, 300, 600)
    theirs = sc.frank_tamm_per_metre(2.9e-4, 300, 600)
    assert ours == pytest.approx(theirs, rel=1e-6)


def test_flux_law_inverse_square():
    a = cm.flux_law(1.0, 1.0, 0.0, 100.0)
    b = cm.flux_law(1.0, 1.0, 0.0, 200.0)
    assert a / b == pytest.approx(4.0)


def test_horizontal_extinction_integral_constant_mu():
    value = cm.horizontal_extinction_integral(lambda s: np.full_like(s, 1e-4), 1000.0)
    assert value == pytest.approx(math.exp(-0.1), rel=1e-9)


def test_poisson_relative_error():
    assert cm.poisson_relative_error(100, 10000, 0.01) == pytest.approx(
        math.sqrt(0.99 / (0.01 * 10000))
    )
