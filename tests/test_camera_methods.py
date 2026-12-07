"""Unit tests of the camera S3 analysis functions (synthetic data, no simulation)."""

import numpy as np
import pytest

from obdeect_validation.adapters import camera_methods as cm


def test_cluster_ratio_of_sums_identical_is_zero():
    rng = np.random.default_rng(0)
    a = rng.uniform(50, 100, 40)
    value, se = cm.cluster_ratio_of_sums(a, a * 2, a, a * 2)
    assert value == pytest.approx(0.0)
    assert se == pytest.approx(0.0, abs=1e-12)


def test_cluster_ratio_of_sums_recovers_known_ratio():
    rng = np.random.default_rng(1)
    den = rng.uniform(90, 110, 500)
    num = 1.03 * den * rng.normal(1.0, 0.01, 500)
    value, se = cm.cluster_ratio_of_sums(num, den, den, den)
    assert value == pytest.approx(0.03, abs=0.005)
    assert 0 < se < 0.005


def test_fraction_difference_and_se():
    hits = np.array([10, 12, 9, 11] * 10, dtype=float)
    tot = np.full(40, 100.0)
    diff, se = cm.fraction_difference(hits, tot, hits, tot)
    assert diff == pytest.approx(0.0)
    assert se == pytest.approx(0.0, abs=1e-12)  # paired: identical events give no error
    offset = np.arange(40) % 3  # a constant offset would have zero paired variance
    diff, se = cm.fraction_difference(hits + offset, tot, hits, tot)
    assert diff == pytest.approx(offset.mean() / 100.0)
    assert se > 0


def test_afterpulse_tail_counts_pixels_at_or_above_threshold():
    pe = np.array([[0.0, 3.9, 4.0, 10.0], [1.0, 2.0, 3.0, 5.0]])
    assert cm.afterpulse_tail(pe).tolist() == [2.0, 1.0]


def test_afterpulse_tail_ratio_zero_for_identical_inputs():
    rng = np.random.default_rng(2)
    pe = rng.poisson(0.5, size=(100, 50)).astype(float)
    value, se = cm.afterpulse_tail_ratio(pe, pe.copy())
    assert value == pytest.approx(0.0)
    assert se == pytest.approx(0.0, abs=1e-12)


def test_spectrum_distribution_accepts_identical_and_rejects_shift():
    rng = np.random.default_rng(3)
    base = rng.normal(0, 10, size=(2000, 64))
    same = cm.spectrum_distribution_test(base, base.copy())
    assert same["reject"] == 0
    shifted = cm.spectrum_distribution_test(base, base + 3.0)
    assert shifted["reject"] == 1
    assert (
        shifted["min_p"] <= 0.001
    )  # AD floor: reported at the floor, counted as rejection


def test_spectrum_distribution_rejects_bad_shapes():
    with pytest.raises(ValueError):
        cm.spectrum_distribution_test(np.zeros((3, 4)), np.zeros((3, 5)))


def test_pe_relative_bias_per_event():
    rng = np.random.default_rng(4)
    s = rng.uniform(100, 120, size=(60, 30))
    value, se, n = cm.pe_relative_bias_per_event(s * 1.01, s)
    assert value == pytest.approx(0.01)
    assert se == pytest.approx(0.0, abs=1e-12)
    assert n == 60


def test_photostatistics_gain_recovers_input():
    gain, mean = 57.0, 20.0
    var_ped = 12.0**2
    var_sig = var_ped + gain**2 * mean  # Poisson: var of pe count mean times gain^2
    # sigma^2 - sigma_ped^2 = g (1+beta^2) <x> with <x> in ADC -> use mean in ADC
    got = cm.photostatistics_gain(var_sig, var_ped, gain * mean)
    assert got == pytest.approx(gain, rel=1e-9)


def test_photostatistics_gain_excess_factor():
    got = cm.photostatistics_gain(
        100.0 + 4.0 * 10.0 * 2.0, 100.0, 10.0, excess_factor=1.0
    )
    assert got == pytest.approx(4.0 * 10.0 * 2.0 / (2.0 * 10.0))


def test_two_gaussian_spe_gain_recovers_input_gain():
    rng = np.random.default_rng(5)
    n = 20000
    gain, sig_ped, sig_spe, p = 57.0, 10.0, 15.0, 0.4
    npe = rng.binomial(1, p, n)
    charges = rng.normal(0, sig_ped, n) + npe * rng.normal(gain, sig_spe, n)
    res = cm.two_gaussian_spe_gain(charges)
    assert res["fit_ok"] == 1
    assert res["gain_adc_per_pe"] == pytest.approx(gain, rel=0.02)


def test_two_gaussian_rejects_small_sample():
    with pytest.raises(ValueError):
        cm.two_gaussian_spe_gain(np.zeros(10))


def test_relative_error():
    assert cm.relative_error(1.02, 1.0) == pytest.approx(0.02)
    with pytest.raises(ValueError):
        cm.relative_error(1.0, 0.0)


def test_switch_fraction_counts_pixels_reaching_max():
    hg = np.zeros((2, 4, 5))
    hg[0, 0, 2] = 4095
    hg[1, :2, 1] = 5000
    frac = cm.switch_fraction(hg, 4095)
    assert frac.tolist() == [0.25, 0.5]


def test_clipping_mismatch_detects_one_sided_clip():
    a = np.array([[[10.0, 4095.0]]])
    b = np.array([[[10.0, 4000.0]]])
    res = cm.clipping_mismatch(a, b, 4095)
    assert res["clip_mismatch"] == 1
    assert res["above_max"] == 0


def test_lg_hg_ratio_in_overlap_window():
    pe = np.array([10.0, 50.0, 500.0])
    hg = np.array([1.0, 100.0, 9999.0])
    lg = np.array([0.5, 1300.0, 9999.0])
    clipped = np.array([False, False, True])
    assert cm.lg_hg_ratio(pe, lg, hg, clipped) == pytest.approx(13.0)


def test_lg_hg_ratio_requires_entries():
    with pytest.raises(ValueError):
        cm.lg_hg_ratio(
            np.array([1.0]), np.array([1.0]), np.array([1.0]), np.array([False])
        )


def test_saturation_scale_analytic_and_deviation():
    n = np.array([1.0, 100.0, 1000.0])
    cells = 14400.0
    analytic = cm.saturation_scale_analytic(n, cells)
    assert analytic[0] == pytest.approx(1.0)
    assert analytic[1] == pytest.approx(np.exp(-99 / 14400))
    dev = cm.saturation_deviation(analytic * n, n, cells)
    assert dev == pytest.approx(0.0, abs=1e-12)
    assert cm.saturation_deviation(analytic * n * 1.01, n, cells) > 0.005 * 0.5


def test_dc_baseline_rise_is_linear_in_rate():
    rise1 = cm.dc_baseline_rise_adc(0.209, 8.787, 3.0)
    assert rise1 == pytest.approx(0.209 * 8.787 * 3.0)
    rises = {k: k * rise1 for k in (1.0, 3.0, 10.0)}
    assert cm.dc_rise_linearity(rises) == pytest.approx(0.0, abs=1e-12)
    rises[10.0] *= 1.02
    assert cm.dc_rise_linearity(rises) == pytest.approx(0.02)


def test_dc_rise_linearity_needs_reference():
    with pytest.raises(ValueError):
        cm.dc_rise_linearity({3.0: 1.0})


def test_ac_coupling_residual_zero_for_no_shift():
    rng = np.random.default_rng(6)
    off = rng.normal(50, 0.3, 200)
    mean, se = cm.ac_coupling_residual(off + rng.normal(0, 0.01, 200), off)
    assert abs(mean) < 0.01
    assert se > 0


def test_pixel_relative_spread_and_qe_ratio():
    pe = np.array([10.0, 12.0, 8.0, 9.0, 11.0])
    assert cm.pixel_relative_spread(pe) == pytest.approx(
        np.std(pe, ddof=1) / np.mean(pe)
    )
    groups = np.array(["low", "high", "low", "high", "high"])
    val = cm.qe_group_ratio(pe, groups, "low", "high")
    assert val == pytest.approx((10 + 8) / 2 / np.mean([12, 9, 11]))


def test_light_guide_acceptance_matches_table_and_detects_change():
    ang = np.linspace(0, 30, 13)
    table = np.cos(np.radians(ang)) ** 2
    assert cm.light_guide_acceptance_deviation(
        ang, table * 5.0, ang, table
    ) == pytest.approx(0.0, abs=1e-12)
    bad = table.copy()
    bad[6] *= 1.01
    assert cm.light_guide_acceptance_deviation(ang, bad, ang, table) > 0.001


def test_phase_quantisation_zero_for_exact_pulse():
    t_tab = np.linspace(0, 40, 401)
    v_tab = np.exp(-0.5 * ((t_tab - 10) / 3) ** 2)
    t_s = np.array([10.1, 14.35, 20.0])
    samples = 8.787 * np.interp(t_s, t_tab, v_tab)
    assert cm.phase_quantisation_deviation(
        t_s, samples, t_tab, v_tab, 8.787
    ) == pytest.approx(0.0, abs=1e-12)
    assert (
        cm.phase_quantisation_deviation(t_s, samples + 0.1, t_tab, v_tab, 8.787) > 0.01
    )


def test_transit_residual_within_half_step_and_ks_passes_model():
    rng = np.random.default_rng(7)
    raw = rng.normal(0, 0.2, 5000)
    res = cm.transit_residual_ns(raw, 1.0)
    assert np.all(np.abs(res) <= 0.5 + 1e-12)
    _stat, p = cm.transit_residual_ks(res, 1.0, 0.2, seed=3)
    assert p > 0.001
    assert cm.transit_residual_ns(1.2, 1.0) == pytest.approx(0.2)
    with pytest.raises(ValueError):
        cm.transit_residual_ns(1.0, 0.0)


def test_time_mean_difference_ns():
    t = np.linspace(10, 20, 100)
    mean, se = cm.time_mean_difference_ns(t + 0.05, t)
    assert mean == pytest.approx(0.05)
    assert se == pytest.approx(0.0, abs=1e-12)


def test_curved_assignment_counts_mismatches():
    a = np.arange(1_000_000) % 7
    b = a.copy()
    b[[3, 99]] = -1
    res = cm.curved_assignment(a, b)
    assert res["mismatches"] == 2
    assert res["boundary_cases"] == [3, 99]
    assert res["within_tolerance"] == 1  # 2e-6 <= 1e-5
    many = b.copy()
    many[:20] = -1  # 2e-5 > 1e-5
    assert cm.curved_assignment(a, many)["within_tolerance"] == 0
    assert cm.curved_assignment(a, a)["within_tolerance"] == 1


def test_intensity_resolution_per_level():
    rng = np.random.default_rng(8)
    levels = {10.0: rng.normal(10, 1.0, 5000), 100.0: rng.normal(100, 5.0, 5000)}
    res = cm.intensity_resolution(levels)
    assert res[10.0] == pytest.approx(0.1, rel=0.05)
    assert res[100.0] == pytest.approx(0.05, rel=0.05)


def test_time_resolution_pair_recovers_sigma():
    rng = np.random.default_rng(9)
    sigma = 1.5
    a = rng.normal(0, sigma, 50000)
    b = rng.normal(0, sigma, 50000)
    assert cm.time_resolution_pair(a, b) == pytest.approx(sigma, rel=0.02)


def test_pixel_timing_resolution_per_photon_count():
    rng = np.random.default_rng(10)
    out = cm.pixel_timing_resolution(
        {20: rng.normal(0, 0.8, 4000), 2000: rng.normal(0, 0.1, 4000)}
    )
    assert out[20] == pytest.approx(0.8, rel=0.05)
    assert out[2000] == pytest.approx(0.1, rel=0.05)


def test_transfer_function_deviation_linear_and_nonlinear():
    x = np.array([1.0, 10.0, 100.0, 1000.0])
    assert cm.transfer_function_deviation(x, 2.0 * x) == pytest.approx(0.0, abs=1e-12)
    y = 2.0 * x
    y[-1] *= 0.9
    assert cm.transfer_function_deviation(x, y) > 0.05


def test_paired_bootstrap_zero_for_identical_and_positive_for_noise():
    rng = np.random.default_rng(11)
    a = rng.normal(10, 2, size=(300, 5))

    def stat(x, y):
        return x.mean() / y.mean() - 1.0

    assert cm.paired_bootstrap_se(stat, [a, a.copy()], n_boot=20) == pytest.approx(
        0.0, abs=1e-12
    )
    b = a + rng.normal(0, 0.5, a.shape)
    se = cm.paired_bootstrap_se(stat, [a, b], n_boot=40)
    assert 0 < se < 0.05


def test_paired_bootstrap_needs_two_events():
    with pytest.raises(ValueError):
        cm.paired_bootstrap_se(lambda x: x.mean(), [np.ones((1, 3))])


def test_gain_ratio_minus_one_recovers_scale():
    rng = np.random.default_rng(12)
    n = 20000
    npe = rng.binomial(1, 0.4, n)
    charges = rng.normal(0, 10.0, n) + npe * rng.normal(57.0, 15.0, n)
    got = cm.gain_ratio_minus_one(charges * 1.05, charges)
    assert got == pytest.approx(0.05, abs=0.02)


def test_photostat_ratio_identical_is_zero():
    rng = np.random.default_rng(13)
    q = rng.normal(50, 12, 5000)
    assert cm.photostat_ratio_minus_one(q, q, 100.0, 100.0) == pytest.approx(
        0.0, abs=1e-12
    )


def test_transfer_difference_bootstrap_identical_tools():
    rng = np.random.default_rng(14)
    photons = [1.0, 10.0, 100.0]
    levels = [rng.normal(p * 0.5, 0.05 * p * 0.5 + 0.01, 200) for p in photons]
    dev_n, dev_s, se = cm.transfer_difference_bootstrap(
        levels, [x.copy() for x in levels], photons, n_boot=15
    )
    assert dev_n == pytest.approx(dev_s)
    assert se == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(ValueError):
        cm.transfer_difference_bootstrap(levels[:2], levels[:2], photons)
