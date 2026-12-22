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


def test_spectrum_distribution_uses_events_as_samples_and_flags_floor():
    rng = np.random.default_rng(5)
    base = rng.normal(0, 10, size=(500, 64))
    result = cm.spectrum_distribution_test(base, base + 8.0)
    assert result["test"] == "ad"
    assert result["events"] == 500  # one value per event and pixel group
    assert len(result["p_values"]) == cm.DIST_GROUPS
    assert result["min_p_floored"] is True
    assert result["reject"] == 1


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


def test_dc_rise_linearity_needs_reference():
    with pytest.raises(ValueError):
        cm.dc_rise_linearity({3.0: 1.0})


def test_time_mean_difference_ns():
    t = np.linspace(10, 20, 100)
    mean, se = cm.time_mean_difference_ns(t + 0.05, t)
    assert mean == pytest.approx(0.05)
    assert se == pytest.approx(0.0, abs=1e-12)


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


def test_pixel_relative_spread():
    pe = np.array([10.0, 12.0, 8.0, 9.0, 11.0])
    assert cm.pixel_relative_spread(pe) == pytest.approx(
        np.std(pe, ddof=1) / np.mean(pe)
    )
