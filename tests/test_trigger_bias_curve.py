"""Unit tests of the accidental-rate bias curve and the safe threshold (adapters/trigger_bias_curve.py)."""

from __future__ import annotations

import math

import pytest

from obdeect_validation.adapters import trigger_bias_curve as bc


def _bias(native, reference, thresholds, exposure_s):
    return bc.bias_comparison(
        native, reference, thresholds, exposure_s, min_rate=100.0, margin=0.1
    )


def test_zero_native_counts_enter_the_comparison_as_a_failing_point():
    # Reference 1000 Hz and 0 native counts at threshold 10: relative bias -1, not skipped.
    bias = _bias([0, 1000], [1000, 1000], [10, 11], 1.0)
    assert bias["bias_points"] == 2
    assert bias["bias_worst_threshold"] == 10
    assert bias["bias_worst_ratio_minus_1"] == pytest.approx(-1.0)
    assert bc.equivalence_verdict(bias, 0.1)["verdict"] == "FAIL"


def test_rate_and_poisson_error():
    rate, err = bc.rate_with_error([100, 400], 2.0)
    assert rate.tolist() == [50.0, 200.0]
    assert err.tolist() == pytest.approx([math.sqrt(100) / 2, math.sqrt(400) / 2])


def test_bias_comparison_uses_only_rates_above_100_hz():
    # exposure 1 s: reference rates 1000, 150, 50 Hz; the 50 Hz point is excluded.
    bias = _bias([1100, 150, 60], [1000, 150, 50], [10, 11, 12], 1.0)
    assert bias["bias_points"] == 2
    assert bias["bias_worst_threshold"] == 10
    assert bias["bias_worst_ratio_minus_1"] == pytest.approx(0.1)
    expected_se = abs(1.1) * math.sqrt(1 / 1100 + 1 / 1000)
    assert bias["bias_worst_se"] == pytest.approx(expected_se)


def test_bias_equivalence_margin_and_underpowered():
    bias = _bias([1000000], [1000000], [10], 1.0)  # se 1.4e-3 << margin / 4
    assert bc.equivalence_verdict(bias, 0.1)["verdict"] == "PASS"
    bias = _bias(
        [1000], [100], [10], 1.0
    )  # reference 100 Hz: 1000 vs 100 is a 900 % bias
    assert bc.equivalence_verdict(bias, 0.1)["verdict"] == "FAIL"
    none = _bias([5], [5], [10], 1.0)
    assert bc.equivalence_verdict(none, 0.1)["verdict"] == "UNDERPOWERED"


def test_threshold_at_rate_log_interpolation():
    thr = [10, 20, 30]
    rates = [1e4, 1e2, 1.0]
    # log10 rate: 4 -> 2 -> 0; target 1e3 (log 3) lies halfway between 10 and 20
    assert bc.threshold_at_rate(thr, rates, 1e3) == pytest.approx(15.0)
    assert bc.threshold_at_rate(thr, rates, 1e6) is None


def test_safe_threshold_crossing_and_record_only():
    thresholds = [10.0, 20.0, 30.0, 40.0]
    # log(2 nsb) - log(1.5 proton) = 2.59 at 10 and falls by 0.1 per threshold unit: crossing near 36
    nsb = {t: 1e3 * math.exp(-(t - 10) / 5.0) for t in thresholds}
    proton = {t: 1e2 * math.exp(-(t - 10) / 10.0) for t in thresholds}
    thr = bc.safe_threshold(nsb, proton, thresholds)
    assert thr is not None and 10.0 < thr < 40.0
    assert 2 * nsb[10.0] > 1.5 * proton[10.0]
    assert (
        bc.safe_threshold(nsb, None, thresholds) is None
    )  # proton input missing: record-only
    assert (
        bc.safe_threshold(nsb, {t: 1e9 for t in thresholds}, thresholds) is None
    )  # no sign change


def test_analyse_table_records_safe_threshold_only_without_proton():
    table = {
        "thresholds": [10.0, 20.0, 30.0],
        "exposure_s": 10.0,
        "nsb": {"1": {"native": [1e5, 1e3, 1e1], "reference": [1e5, 1e3, 1e1]}},
    }
    result = bc.analyse_table(table, margin=0.1, min_rate=100.0)
    assert result["metrics"]["bias_worst_ratio_minus_1_x1"] == pytest.approx(0.0)
    assert result["metrics"]["safe_threshold"] is None
    assert "safe_threshold_recorded_only" not in result["metrics"]


def test_threshold_at_rate_with_zero_rate_point():
    # log rates 6.9, 4.6, -inf: the crossing of 10 Hz lies between thresholds 20 and 30
    thr = bc.threshold_at_rate([10, 20, 30], [1e3, 1e2, 0.0], 1e1)
    assert thr is not None and 20.0 <= thr <= 30.0
    assert bc.threshold_at_rate([10, 20], [1e3, 0.0], 1e6) is None
