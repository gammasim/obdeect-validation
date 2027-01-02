"""Metric functions of the camera validation cases (synthetic arrays; no simulation is run)."""

import math
from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_flasher as flasher
from obdeect_validation.adapters import camera_methods as cm
from obdeect_validation.adapters import camera_timing as timing
from obdeect_validation.adapters import camera_trigger as trigger


def test_clustered_ratio_bias_zero_for_identical_events():
    num = np.array([10.0, 20.0, 30.0])
    bias, se = cc.clustered_ratio_bias(num, num)
    assert bias == pytest.approx(0.0)
    assert se == pytest.approx(0.0)


def test_clustered_ratio_bias_recovers_constant_ratio():
    den = np.array([100.0, 150.0, 200.0, 250.0])
    bias, se = cc.clustered_ratio_bias(1.02 * den, den)
    assert bias == pytest.approx(0.02)
    assert se == pytest.approx(0.0, abs=1e-12)


def test_clustered_ratio_bias_standard_error_matches_residual_formula():
    rng = np.random.default_rng(1)
    den = rng.uniform(90, 110, 50)
    num = den * (1 + 0.01 + rng.normal(0, 0.05, 50))
    bias, se = cc.clustered_ratio_bias(num, den)
    ratio = num.sum() / den.sum()
    residual = num - ratio * den
    expected = math.sqrt(50 / 49 * np.sum(residual**2)) / den.sum()
    assert bias == pytest.approx(ratio - 1)
    assert se == pytest.approx(expected)


def test_clustered_ratio_bias_needs_two_events():
    with pytest.raises(ValueError):
        cc.clustered_ratio_bias([1.0], [1.0])


def test_pixel_split_injection_changes_the_relative_pixel_spread(tmp_path):
    # A uniform scale keeps std/mean; scaling every second pixel must move it (pixel-flat gate).
    rng = np.random.default_rng(7)
    pe = rng.normal(50.0, 2.0, size=(20, 12))
    samples = rng.normal(100.0, 5.0, size=(20, 2, 12, 8))
    src = tmp_path / "native.npz"
    np.savez(
        src,
        event=np.arange(20),
        triggered=np.ones(20, dtype=bool),
        readout_index=np.zeros(20),
        samples=samples,
        pe_pixel=pe,
        trigger_time=np.zeros(20),
        time_origin=np.zeros(20),
    )
    base = cm.pixel_relative_spread(pe.mean(axis=0))
    uniform = cc.injection_scale_native(src, 1.2, tmp_path / "u.npz")
    split = cc.injection_pixel_split_native(src, 1.2, tmp_path / "s.npz")
    with np.load(uniform) as d:
        assert cm.pixel_relative_spread(d["pe_pixel"].mean(axis=0)) == pytest.approx(
            base
        )
    with np.load(split) as d:
        assert cm.pixel_relative_spread(d["pe_pixel"].mean(axis=0)) > 1.5 * base
        assert np.allclose(d["pe_pixel"][:, 1::2], pe[:, 1::2])


def test_mean_se_known_sample():
    mean, sd, se = cc.mean_se([1.0, 2.0, 3.0, 4.0])
    assert mean == pytest.approx(2.5)
    assert sd == pytest.approx(np.std([1, 2, 3, 4], ddof=1))
    assert se == pytest.approx(sd / 2)


def test_pixel_ratio_stats_counts_zero_mismatch_and_uses_signal_pixels():
    ref = np.array([10.0, 20.0, 0.0, 0.0, 30.0, 1.0])
    cand = np.array([10.0, 22.0, 0.0, 5.0, 33.0, 1.0])
    stats = cc.pixel_ratio_stats(ref, cand)
    assert stats["zero_mismatch"] == 1  # pixel 3 is empty on the reference side only
    assert stats["pixels"] == 3  # pixels 0, 1, 4 have >= 5 pe on both sides
    assert stats["median"] == pytest.approx(1.1)


def test_binomial_z_detects_a_shift_beyond_the_family_wise_limit():
    # 600 of 1000 vs 700 of 1000: sigma = sqrt(0.6*0.4/1000 + 0.7*0.3/1000) ~ 0.0218
    z = cc.binomial_z(600, 1000, 700, 1000)
    assert z == pytest.approx(0.1 / math.sqrt(0.6 * 0.4 / 1000 + 0.7 * 0.3 / 1000))
    assert abs(z) > cc.SIGMA


def test_binomial_z_agreement_and_degenerate_cases():
    assert cc.binomial_z(50, 100, 50, 100) == 0.0
    assert cc.binomial_z(0, 100, 0, 100) == 0.0
    assert cc.binomial_z(0, 100, 100, 100) == math.inf
    assert abs(cc.binomial_z(76, 100, 85, 100)) < cc.SIGMA


def _samples(events=4, pixels=5, samples=12, level=None):
    """(events, gains, pixels, samples) with a constant pedestal and an optional pulse."""
    data = np.full((events, 2, pixels, samples), 400.0)
    if level is not None:
        data[:, 0, :, 4:8] += level
    return data


def test_event_charge_is_window_sum_minus_pedestal():
    data = _samples(level=10.0)
    charge = flasher.event_charge(data, slice(0, 4), slice(0, 12))
    # window of 12 samples: 4 pulse samples at +10 -> 40 ADC above the pedestal
    assert charge.shape == (4, 5)
    assert np.allclose(charge, 40.0)


def test_event_charge_ignores_low_gain():
    data = _samples(level=10.0)
    data[:, 1] += 500.0
    assert np.allclose(flasher.event_charge(data, slice(0, 4), slice(0, 12)), 40.0)


def test_pedestal_summary_mean_and_rms():
    rng = np.random.default_rng(2)
    noise = rng.normal(0, 3.0, size=(200, 2, 6, 7))
    data = 250.0 + noise
    summary = cc.pedestal_summary(data, slice(0, 7))
    assert summary["mean_adc"] == pytest.approx(250.0, abs=0.2)
    assert summary["rms_adc_median"] == pytest.approx(3.0, rel=0.05)
    assert summary["per_event_mean_adc"].shape == (200,)


def test_paired_difference_is_candidate_minus_reference():
    mean, sd, se = cc.paired_difference([1.0, 2.0, 3.0], [1.5, 2.5, 3.5])
    assert mean == pytest.approx(0.5)
    assert sd == pytest.approx(0.0)
    assert se == pytest.approx(0.0)


def test_sim_event_number_is_100_times_the_stream_event():
    assert cc.sim_event_number(100) == 1
    assert cc.sim_event_number(500) == 5
    with pytest.raises(ValueError):
        cc.sim_event_number(101)


def test_sim_photon_frame_times_adds_offset_to_local_trigger():
    log = (
        "some line\n"
        "trigger (local) time= 2.5 ns\n"
        "nominal_delay=1.0 time_offset=-30.0 telescope_delay=0.2\n"
        "trigger (local) time= 3.0 ns\n"
        "nominal_delay=1.0 time_offset=-29.5 telescope_delay=0.2"
    )
    times = timing.sim_photon_frame_times(log)
    assert times == pytest.approx([-27.5, -26.5])


def test_sim_photon_frame_times_rejects_unpaired_lines():
    log = "trigger (local) time= 2.5 ns\n"
    with pytest.raises(RuntimeError):
        timing.sim_photon_frame_times(log)


def test_timing_pairs_in_reference_order_and_counts_sim_only_trigger(
    tmp_path, monkeypatch
):
    native = {
        "event": [1, 2, 3],
        "triggered": [True, False, True],
        "trigger_time": [10.1, np.nan, 30.1],
        "time_origin": [0.0, 0.0, 0.0],
    }
    sim_events = {300: None, 100: None, 200: None}
    monkeypatch.setattr(cc, "read_camera_npz", lambda path: native)
    monkeypatch.setattr(cc, "read_eventio", lambda path: {})
    monkeypatch.setattr(cc, "telescope_events", lambda data, telescope_id: sim_events)
    monkeypatch.setattr(
        cc,
        "aligned_events",
        lambda *args: {"native_only_triggered": [], "sim_only": []},
    )
    log = tmp_path / "sim.log"
    log.write_text(
        "".join(
            f"trigger (local) time= {time} ns\nnominal_delay=0 time_offset=0\n"
            for time in (30, 10, 20)
        )
    )
    results = timing.timing_metrics(
        {"native": None, "simtel": None, "simtel_log": log},
        SimpleNamespace(telescope_id=1),
    )
    assert results["trigger_time_diff_ns"] == pytest.approx(0.1)
    assert results["trigger_time_diff_ns_se"] == pytest.approx(0.0)
    assert results["trigger_time_count_delta"] == 1


def test_turnon_metrics_reports_unexpected_reference_events_only():
    points = [
        {"events": 10, "unexpected_reference_events": 0},
        {"events": 10, "unexpected_reference_events": 2},
    ]
    metrics = trigger.turnon_metrics(points, 0.02)
    assert metrics["turnon_unexpected_reference_events"] == 2
    assert "trigger_fraction_diff_worst" not in metrics


def test_turnon_distinguishes_unknown_event_ids_from_discordant_triggers(monkeypatch):
    monkeypatch.setattr(
        cc,
        "read_camera_npz",
        lambda path: {"event": [1, 2], "triggered": [True, False]},
    )
    monkeypatch.setattr(cc, "read_eventio", lambda path: {})
    monkeypatch.setattr(
        cc, "telescope_events", lambda data, telescope_id: {200: None, 300: None}
    )
    point = trigger.turnon_point(
        {"native": None, "simtel": None}, SimpleNamespace(telescope_id=1)
    )
    assert point["unexpected_reference_events"] == 1
    assert (
        trigger.turnon_metrics([point], 0.02)["turnon_unexpected_reference_events"] == 1
    )


def test_flasher_metrics_on_identical_synthetic_runs_gives_no_bias():
    rng = np.random.default_rng(3)
    events, pixels, samples = 30, 12, 20
    pe = rng.poisson(20.0, size=(events, pixels)).astype(float)
    base = np.full((events, 2, pixels, samples), 300.0)
    base[:, 0, :, 4:10] += 5.0 * pe[:, :, None] / pixels * 10  # pulse scaled by pe
    aligned = {
        "numbers": np.arange(1, events + 1),
        "sim_samples": base,
        "native_samples": base.copy(),
        "sim_pe": pe,
        "native_pe": pe.copy(),
        "sim_triggered": np.ones(events, dtype=bool),
        "native_triggered": np.ones(events, dtype=bool),
        "native_events": events,
        "sim_events": events,
        "native_only_triggered": [],
        "sim_only": [],
    }
    metrics = flasher.flasher_metrics(aligned, slice(0, 4), slice(0, 20))
    assert metrics["pe_bias"] == pytest.approx(0.0)
    assert metrics["charge_bias"] == pytest.approx(0.0)
    assert metrics["pixel_zero_mismatch"] == 0
    assert metrics["event_count_delta"] == 0


def test_flasher_metrics_write_a_two_percent_pe_excess():
    rng = np.random.default_rng(4)
    events, pixels = 40, 30
    sim_pe = rng.poisson(50.0, size=(events, pixels)).astype(float)
    samples = np.full((events, 2, pixels, 10), 200.0)
    samples[:, 0, :, 4:8] += 10.0  # a pulse, so that the charge is not zero
    aligned = {
        "numbers": np.arange(1, events + 1),
        "sim_samples": samples,
        "native_samples": samples.copy(),
        "sim_pe": sim_pe,
        "native_pe": sim_pe * 1.02,
        "native_events": events,
        "sim_events": events,
        "native_only_triggered": [],
        "sim_only": [],
    }
    metrics = flasher.flasher_metrics(aligned, slice(0, 3), slice(0, 10))
    assert metrics["pe_bias"] == pytest.approx(0.02)
    assert metrics["pe_bias_se"] > 0
    assert not any(key.endswith("_limit_exceeded") for key in metrics)
