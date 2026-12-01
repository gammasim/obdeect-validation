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
