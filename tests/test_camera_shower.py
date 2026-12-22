"""Metric functions of the shower and stereo case (arrays only; no simulation is run)."""

import math

import numpy as np
import pytest

from obdeect_validation import gates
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


def test_mean_pe_image_detects_reassigned_light_at_equal_yield():
    native = np.array([[10, 0, 3], [20, 0, 3]])
    sim = np.array([[0, 10, 3], [0, 20, 3]])
    result = shower.mean_pe_image_agreement(native, sim)
    assert result["total_variation"] == pytest.approx(30 / 36)
    assert result["lit_pixels"] == 3
    assert result["pearson"] < 0


def test_mean_pe_image_handles_constant_and_dark_images():
    result = shower.mean_pe_image_agreement([[2, 2]], [[1, 1]])
    assert result == {"total_variation": 0.0, "pearson": None, "lit_pixels": 2}
    result = shower.mean_pe_image_agreement([[0, 0]], [[0, 1]])
    assert result == {"total_variation": None, "pearson": None, "lit_pixels": 1}


def test_worker_output_comparison_checks_values_shapes_and_fields(tmp_path):
    serial = tmp_path / "serial.npz"
    parallel = tmp_path / "parallel.npz"
    np.savez(serial, trigger=[True], samples=[np.nan], first=[1])
    np.savez(parallel, trigger=[True], samples=[np.nan], first=[1])
    assert shower.different_npz_fields(serial, parallel) == []
    np.savez(parallel, trigger=[[True]], samples=[np.nan], second=[1])
    assert shower.different_npz_fields(serial, parallel) == [
        "first",
        "second",
        "trigger",
    ]


def test_signal_mask_uses_either_side():
    native = np.array([0.0, 1.0, 0.0])
    sim = np.array([0.0, 0.0, 2.0])
    assert shower.signal_mask(native, sim).tolist() == [False, True, True]


def test_image_size_sums_signal_pixels_only():
    charge = np.array([10.0, 20.0, 30.0])
    mask = np.array([True, False, True])
    assert shower.image_size(charge, mask) == pytest.approx(40.0)


def test_photon_count_se_known_value():
    # N = S = 100 per cluster: sum(N + S) = 400, sum(S) = 200
    assert shower.photon_count_se([100.0], [100.0]) == pytest.approx(
        np.sqrt(200.0) / 100.0
    )


def test_photon_count_se_needs_a_reference():
    with pytest.raises(ValueError):
        shower.photon_count_se([1.0], [0.0])


def test_mcnemar_exact_p_known_values():
    assert gates.mcnemar_exact_p(0, 0) == pytest.approx(1.0)
    assert gates.mcnemar_exact_p(1, 0) == pytest.approx(
        1.0
    )  # one discordant shower: no evidence
    assert gates.mcnemar_exact_p(10, 0) == pytest.approx(2 / 1024)
    assert gates.mcnemar_exact_p(7, 3) == pytest.approx(2 * 176 / 1024)
    assert gates.mcnemar_exact_p(3, 7) == pytest.approx(gates.mcnemar_exact_p(7, 3))


def test_multiplicity_histogram_handles_empty_input():
    assert shower.multiplicity_histogram(np.zeros((0, 4), bool)) == {}


def test_sim_config_argument_is_absolute(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    args = shower.parse_args(
        [
            "--corsika",
            "c.iact",
            "--sim-config",
            "cfg/model/x.cfg",
            "--candidate-binary",
            "b",
            "--array-config",
            "a.json",
        ]
    )
    assert args.sim_config == (tmp_path / "cfg/model/x.cfg").resolve()
    assert args.sim_config.is_absolute()


def test_shower_number_follows_sim_telarray_event_numbers():
    assert shower.shower_number(100) == 1
    assert shower.shower_number(300000) == 3000
    with pytest.raises(ValueError, match="reuse 1 of shower 2"):
        shower.shower_number(201)


def test_dump_events_maps_native_and_sim_event_numbers_alike(tmp_path, monkeypatch):
    import sys
    import types

    events = [
        {"event_id": 100, "central": None, "mc": None, "telescopes": {}},
        {"event_id": 200, "central": None, "mc": None, "telescopes": {}},
    ]
    fake = types.SimpleNamespace(read=lambda path, skip_unsupported: {"events": events})
    monkeypatch.setitem(sys.modules, "obdeect", types.ModuleType("obdeect"))
    camera = types.ModuleType("obdeect.camera")
    camera.eventio = fake
    monkeypatch.setitem(sys.modules, "obdeect.camera", camera)
    monkeypatch.setattr(sys.modules["obdeect"], "camera", camera, raising=False)
    rows = shower.dump_events(tmp_path / "x")
    assert rows["event"] == []  # no telescope content: nothing to keep
    events[0]["telescopes"] = {1: {"adc_samples": None}}
    events[0]["central"] = {"triggered_telescopes": [1], "trigger_times": [5.0]}
    rows = shower.dump_events(tmp_path / "x")
    assert rows["event"] == [1] and rows["triggered"] == [True]


def test_trigger_paired_rows_give_the_paired_fraction_difference_per_telescope():
    native = np.zeros((1000, 2), bool)
    sim = np.zeros((1000, 2), bool)
    native[:600, 0] = True
    sim[:600, 0] = True
    native[:100, 1] = True
    sim[:700, 1] = True  # 100 vs 700 of 1000
    rows = shower.trigger_paired_rows(native, sim)
    assert rows[0]["value"] == pytest.approx(0.0)
    assert rows[1]["value"] == pytest.approx(-0.6)
    assert rows[1]["telescope"] == 2
    assert rows[1]["se"] > 0


def test_time_difference_stats_mean_and_clusters():
    native = np.array([10.1, 20.1, 30.1, 40.1])
    sim = np.array([10.0, 20.0, 30.0, 40.0])
    stats = shower.time_difference_stats(native, sim, [1, 2, 3, 4])
    assert stats["mean_ns"] == pytest.approx(0.1)
    assert stats["pairs"] == 4 and stats["clusters"] == 4
    assert stats["se_ns"] == pytest.approx(0.0, abs=1e-12)


def test_time_difference_stats_clusters_reduce_the_se():
    rng = np.random.default_rng(3)
    sim = rng.normal(0, 1, 40)
    native = sim + 0.01
    clusters = np.repeat(np.arange(10), 4)  # 10 showers of 4 pairs
    stats = shower.time_difference_stats(native, sim, clusters)
    assert stats["mean_ns"] == pytest.approx(0.01)
    assert stats["clusters"] == 10
    assert stats["se_ns"] == pytest.approx(0.0, abs=1e-12)


def test_time_difference_stats_single_cluster_has_no_se():
    stats = shower.time_difference_stats([1.0, 1.0], [0.0, 0.0], [7, 7])
    assert math.isnan(stats["se_ns"])


def test_pe_bias_ratio_se_is_photon_floor_when_clusters_agree():
    # residuals vanish (cluster SE 0), so the photon-count SE sets the uncertainty: sqrt(2020) / 1000
    native = np.array([102.0, 204.0, 306.0, 408.0])
    sim = np.array([100.0, 200.0, 300.0, 400.0])
    result = shower.pe_bias_ratio(native, sim, [1, 2, 3, 4])
    assert result["bias"] == pytest.approx(0.02)
    assert result["se_cluster"] == pytest.approx(0.0, abs=1e-12)
    assert result["se_photon"] == pytest.approx(np.sqrt(2020.0) / 1000.0)
    assert result["se"] == pytest.approx(result["se_photon"])


def test_pe_bias_ratio_large_sample_recovers_a_real_bias():
    rng = np.random.default_rng(7)
    sim = rng.uniform(900.0, 1100.0, 400) * 50.0  # 400 events of about 5e4 pe
    native = sim * 1.05  # 5 % bias, far above the photon SE (~0.1 %)
    clusters = np.repeat(np.arange(100), 4)
    result = shower.pe_bias_ratio(native, sim, clusters)
    assert result["bias"] == pytest.approx(0.05)
    assert result["se"] < 0.01


def test_shower_trigger_mcnemar_p_is_one_for_a_single_discordant_shower():
    native = np.array(
        [True, True, False, False, False, False, False, False, False, False]
    )
    sim = np.array(
        [True, False, False, False, False, False, False, False, False, False]
    )
    result = shower.shower_trigger_mcnemar(native, sim)
    assert (result["native_only"], result["sim_only"]) == (1, 0)
    assert result["p_value"] == pytest.approx(1.0)


def test_shower_trigger_mcnemar_p_is_small_for_one_sided_excess():
    native = np.zeros(200, bool)
    sim = np.zeros(200, bool)
    native[:20] = True  # 20 native-only showers, none sim-only
    assert shower.shower_trigger_mcnemar(native, sim)["p_value"] < 0.0027


def test_shower_trigger_mcnemar_p_is_large_for_symmetric_discordance():
    # many discordant showers but split evenly: the count alone is not a failure
    native = np.zeros(3000, bool)
    sim = np.zeros(3000, bool)
    native[:24] = True
    sim[24:54] = True  # 24 native-only, 30 sim-only (as in the 3000-shower comparison)
    result = shower.shower_trigger_mcnemar(native, sim)
    assert result["native_only"] + result["sim_only"] == 54
    assert result["p_value"] == pytest.approx(gates.mcnemar_exact_p(24, 30))
    assert result["p_value"] > 0.4


def _stats(clusters=12, pe_bias=0.0):
    rows = [
        {"telescope": 1, "value": 0.0, "se": 0.01},
        {"telescope": 2, "value": -0.3, "se": 0.01},
    ]
    block = {"mean_ns": 0.01, "se_ns": 0.02, "pairs": 40, "clusters": clusters}
    return {
        "showers": 10,
        "shower_trigger": {"p_value": 0.5},
        "trigger_rows": rows,
        "pe_bias": {"bias": pe_bias, "se": 0.005, "clusters": clusters},
        "pe_chi2": 2.5,
        "image_size": {"bias": 0.002, "se": 0.004, "clusters": clusters},
        "local_time": block,
        "central_time": block,
    }


MARGINS = {"trigger_efficiency": 0.02}


def test_summarize_metrics_writes_values_and_worst_telescope():
    metrics = shower.summarize_metrics(_stats(), MARGINS)
    assert metrics["candidate_pipeline_complete"] == 1
    assert metrics["showers"] == 10
    assert metrics["shower_trigger_mcnemar_p"] == pytest.approx(0.5)
    assert metrics["pe_chi2"] == pytest.approx(2.5)
    assert metrics["trigger_efficiency_worst_diff"] == pytest.approx(-0.3)
    assert metrics["trigger_efficiency_worst_telescope"] == 2
    assert metrics["pe_bias"] == pytest.approx(0.0)
    assert metrics["image_size_rel"] == pytest.approx(0.002)
    assert metrics["local_time_diff_ns_se"] == pytest.approx(0.02)
    assert metrics["central_time_diff_ns"] == pytest.approx(0.01)
    assert not any(key.endswith("_limit_exceeded") for key in metrics)


def test_summarize_metrics_writes_cluster_quantities_only_with_min_clusters():
    small = shower.summarize_metrics(_stats(clusters=2), MARGINS)
    for name in (
        "pe_bias",
        "image_size_rel",
        "local_time_diff_ns",
        "central_time_diff_ns",
    ):
        assert name not in small  # too few showers: not written, so not judged
    assert "trigger_efficiency_worst_diff" in small
    large = shower.summarize_metrics(_stats(clusters=shower.MIN_CLUSTERS), MARGINS)
    assert large["pe_bias"] == pytest.approx(0.0)


def test_summarize_metrics_needs_the_trigger_efficiency_margin():
    with pytest.raises(ValueError, match="margin"):
        shower.summarize_metrics(_stats(), {})
