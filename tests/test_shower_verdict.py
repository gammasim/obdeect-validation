import pytest

from obdeect_validation.adapters.shower_verdict import evaluate


def test_verdict_counts_all_metric_outcomes():
    base = {"verdict": "within tolerance"}
    comparison = {
        "events": 2,
        "telescopes": {
            "1": {
                "density_relative_difference": base,
                "arrival_difference_ns": {"verdict": "outside tolerance"},
                "camera": {
                    "signal_relative_difference": base,
                    "width_deg": {"verdict": "inconclusive"},
                    "length_deg": base,
                    "centroid_displacement_deg": {"verdict": "unqualified"},
                },
            }
        },
    }
    metrics, _ = evaluate(comparison)
    assert metrics["outside_tolerance"] == 1
    assert metrics["inconclusive"] == 1
    assert metrics["unqualified"] == 1
    assert metrics["within_tolerance"] == 3


def _interval(estimate, half_width):
    return {
        "estimate": estimate,
        "interval_95": [estimate - half_width, estimate + half_width],
        "verdict": "within tolerance",
    }


def _comparison(density_estimate=0.01):
    camera = {
        "signal_relative_difference": _interval(0.0, 0.02),
        "width_deg": _interval(0.0, 0.02),
        "length_deg": _interval(0.0, 0.02),
        "centroid_displacement_deg": _interval(0.01, 0.005),
    }
    return {
        "events": 2,
        "telescopes": {
            "1": {
                "density_relative_difference": _interval(density_estimate, 0.02),
                "arrival_difference_ns": _interval(0.1, 0.2),
                "camera": camera,
            }
        },
    }


def test_interval_metrics_give_worst_value_and_se_per_family():
    from obdeect_validation.adapters.shower_verdict import Z95, interval_metrics

    metrics = interval_metrics(_comparison(0.15), 0.2, 0.05, 2.0)
    assert metrics["relative_difference_worst"] == 0.15
    assert metrics["relative_difference_worst_se"] == pytest.approx(0.02 / Z95)
    assert metrics["centroid_displacement_deg_worst"] == 0.01
    assert metrics["arrival_difference_ns_worst_se"] == pytest.approx(0.2 / Z95)


def test_interval_metrics_raise_without_interval():
    from obdeect_validation.adapters.shower_verdict import interval_metrics

    comparison = _comparison()
    comparison["telescopes"]["1"]["camera"]["width_deg"] = {"verdict": "inconclusive"}
    with pytest.raises(ValueError, match="no bootstrap interval"):
        interval_metrics(comparison, 0.2, 0.05, 2.0)
