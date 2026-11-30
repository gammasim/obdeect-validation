"""Metric functions of the shower and stereo case (arrays only; no simulation is run)."""

import numpy as np
import pytest

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_shower as shower


def test_multiplicity_histogram_counts_triggered_telescopes_per_shower():
    triggered = np.array(
        [[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 1], [0, 0, 0, 0]], dtype=bool
    )
    assert shower.multiplicity_histogram(triggered) == {0: 1, 1: 1, 2: 1, 4: 1}


def test_readout_mask_agreement_identical_and_discordant():
    native = np.array([[1, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0]], dtype=bool)
    sim = np.array([[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 0, 1]], dtype=bool)
    result = shower.readout_mask_agreement(native, sim)
    assert result["showers"] == 3
    assert result["identical_showers"] == 1
    assert result["identical_fraction"] == pytest.approx(1 / 3)
    assert result["native_only"] == 0
    assert result["sim_only"] == 2


def test_readout_mask_agreement_rejects_shape_mismatch():
    with pytest.raises(ValueError):
        shower.readout_mask_agreement(np.zeros((2, 4), bool), np.zeros((3, 4), bool))


def test_trigger_z_zero_for_equal_counts_and_flags_a_shift():
    native = np.zeros((1000, 2), bool)
    sim = np.zeros((1000, 2), bool)
    native[:600, 0] = True
    sim[:600, 0] = True
    native[:100, 1] = True
    sim[:700, 1] = True  # 100 vs 700 of 1000
    z = shower.trigger_z(native, sim, 1000)
    assert z[0] == pytest.approx(0.0)
    assert abs(z[1]) > cc.SIGMA


def test_pe_chi2_per_event_is_zero_for_identical_pixels():
    pe = np.array([[0, 3, 7, 0], [5, 5, 0, 1]], dtype=float)
    assert shower.pe_chi2_per_event(pe, pe) == pytest.approx(0.0)


def test_pe_chi2_per_event_known_value():
    native = np.array([[4.0, 0.0]])
    sim = np.array([[2.0, 0.0]])
    # one pixel with n+s > 0: (4-2)^2/(4+2) = 2/3
    assert shower.pe_chi2_per_event(native, sim) == pytest.approx(2 / 3)


def test_pe_chi2_per_event_needs_a_lit_pixel():
    with pytest.raises(ValueError):
        shower.pe_chi2_per_event(np.zeros((1, 3)), np.zeros((1, 3)))


def test_signal_mask_uses_either_side():
    native = np.array([0.0, 1.0, 0.0])
    sim = np.array([0.0, 0.0, 2.0])
    assert shower.signal_mask(native, sim).tolist() == [False, True, True]


def test_image_size_sums_signal_pixels_only():
    charge = np.array([10.0, 20.0, 30.0])
    mask = np.array([True, False, True])
    assert shower.image_size(charge, mask) == pytest.approx(40.0)


def test_time_difference_stats_mean_and_limit():
    native = np.array([10.1, 20.1, 30.1, 40.1])
    sim = np.array([10.0, 20.0, 30.0, 40.0])
    stats = shower.time_difference_stats(native, sim, [1, 2, 3, 4])
    assert stats["mean_ns"] == pytest.approx(0.1)
    assert stats["pairs"] == 4 and stats["clusters"] == 4
    # no spread between clusters: se 0, so the 0.05 ns floor decides
    assert stats["exceeded"] == 1


def test_time_difference_stats_clusters_reduce_the_se():
    rng = np.random.default_rng(3)
    sim = rng.normal(0, 1, 40)
    native = sim + 0.01
    clusters = np.repeat(np.arange(10), 4)  # 10 showers of 4 pairs
    stats = shower.time_difference_stats(native, sim, clusters)
    assert stats["mean_ns"] == pytest.approx(0.01)
    assert stats["clusters"] == 10
    assert stats["exceeded"] == 0  # 0.01 ns is inside the 0.05 ns floor


def test_time_difference_stats_single_cluster_is_blocked():
    stats = shower.time_difference_stats([1.0, 1.0], [0.0, 0.0], [7, 7])
    assert stats["exceeded"] == 1  # no standard error from one cluster: never a pass


def test_pe_bias_exceeded_uses_cluster_sums():
    native = np.array([102.0, 204.0, 306.0, 408.0])
    sim = np.array([100.0, 200.0, 300.0, 400.0])
    result = shower.pe_bias_exceeded(native, sim, [1, 2, 3, 4])
    assert result["bias"] == pytest.approx(0.02)
    assert result["se"] == pytest.approx(0.0, abs=1e-12)
    assert result["exceeded"] == 1


def test_pe_bias_exceeded_inside_floor():
    native = np.array([100.5, 200.5, 300.5, 400.5])
    sim = np.array([100.0, 200.0, 300.0, 400.0])
    result = shower.pe_bias_exceeded(native, sim, [1, 1, 2, 2])
    assert result["exceeded"] == 0


def test_summarize_metrics_counts_failures():
    stats = {
        "shower_count_delta": 0,
        "trigger_z": [0.1, -4.0, 0.5, 0.0],
        "pe_bias": {"exceeded": 0},
        "pe_chi2": 2.5,
        "image_size": {"exceeded": 1},
        "local_time": {"exceeded": 0},
        "central_time": {"exceeded": 0},
    }
    metrics = shower.summarize_metrics(stats)
    assert metrics["candidate_pipeline_complete"] == 1
    assert metrics["trigger_efficiency_outside_3sigma"] == 1
    assert metrics["pe_chi2_limit_exceeded"] == 1
    assert metrics["image_size_limit_exceeded"] == 1
    assert metrics["pe_bias_limit_exceeded"] == 0
    assert metrics["local_time_limit_exceeded"] == 0


def test_multiplicity_histogram_handles_empty_input():
    assert shower.multiplicity_histogram(np.zeros((0, 4), bool)) == {}
