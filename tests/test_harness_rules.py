"""Gate and case rules of the harness: tiers, references, injections, t quantile, worst point."""

import math

import numpy as np
import pytest

from obdeect_validation import gates, runner


def _case(**extra):
    case = {
        "id": "x",
        "commands": [{"name": "run", "argv": ["true"]}],
        "metrics": [{"metric": "bias", "expected": 0, "atol": 0.01}],
    }
    case.update(extra)
    return case


def test_case_without_gates_is_recorded_not_passed():
    assert runner._checks_status([]) == "RECORDED"
    assert runner._checks_status([{"status": "REC"}]) == "RECORDED"
    assert runner._checks_status([{"status": "REC"}, {"status": "PASS"}]) == "PASS"


def test_tier_and_reference_are_checked():
    runner.validate_case(_case(tier="contract", reference="analytic"))
    with pytest.raises(runner.ConfigError, match="tier"):
        runner.validate_case(_case(tier="smoke"))
    with pytest.raises(runner.ConfigError, match="reference"):
        runner.validate_case(_case(reference="obdeect"))


def test_basis_is_allowed_on_gates_and_must_be_text():
    runner.validate_case(
        _case(
            metrics=[
                {"metric": "a", "expected": 0, "atol": 1e-6, "basis": "float32 budget"},
                {
                    "metric": "b",
                    "equivalence": {"margin": 0.01, "se_metric": "b_se"},
                    "basis": "requirement 1 %",
                },
            ]
        )
    )
    with pytest.raises(runner.ConfigError, match="basis"):
        runner.validate_case(
            _case(metrics=[{"metric": "a", "expected": 0, "atol": 1, "basis": ""}])
        )


def test_detect_must_name_a_gated_metric():
    variants = {
        "injection": {
            "append_argv": {"run": ["--scale", "0.9"]},
            "expect": "FAIL",
            "detect": ["bias"],
        }
    }
    runner.validate_case(_case(variants=variants))
    variants["injection"]["detect"] = ["unknown"]
    with pytest.raises(runner.ConfigError, match="not a gated metric"):
        runner.validate_case(_case(variants=variants))


def _result(*checks):
    return {"status": "FAIL", "metrics": list(checks)}


def test_injection_caught_by_a_tolerance_gate_is_detected():
    # Effective area x 0.9 trips the tolerance gate; the equivalence on focal length passes.
    result = _result(
        {"metric": "eff_area_rel", "expected": 0, "atol": 0.02, "status": "FAIL"},
        {"metric": "eff_flen_rel", "equivalence": {}, "status": "PASS"},
    )
    judged = runner._judge_injection(result, "FAIL")
    assert judged["sensitivity"] == "detected"
    assert judged["status"] == "PASS"


def test_detect_restricts_the_judged_gates():
    result = _result(
        {"metric": "eff_area_rel", "expected": 0, "atol": 0.02, "status": "PASS"},
        {"metric": "unrelated", "expected": 0, "atol": 0, "status": "FAIL"},
    )
    judged = runner._judge_injection(result, "FAIL", ["eff_area_rel"])
    assert judged["sensitivity"] == "missed"
    assert judged["gated_status"] == "PASS"


def test_injection_on_record_only_checks_is_missed():
    result = {"status": "RECORDED", "metrics": [{"metric": "a", "status": "REC"}]}
    judged = runner._judge_injection(result, "FAIL")
    assert judged["sensitivity"] == "missed"
    assert judged["gated_status"] == "RECORDED"


def test_t_quantile_for_few_seeds():
    assert gates.quantile90() == gates.Z90
    assert gates.quantile90(4) == pytest.approx(2.1318, abs=1e-4)
    # 5 seeds: the normal quantile would pass an interval that the t quantile does not.
    normal = gates.equivalence(0.012, 0.004, 0.02)
    student = gates.equivalence(0.012, 0.004, 0.02, dof=4)
    assert normal["verdict"] == "PASS"
    assert student["verdict"] == "FAIL"
    with pytest.raises(ValueError):
        gates.quantile90(0)


def test_dof_metric_enters_the_equivalence():
    check = {
        "metric": "d80_rel",
        "equivalence": {
            "margin": 0.02,
            "se_metric": "d80_rel_se",
            "dof_metric": "d80_rel_dof",
        },
    }
    values = {"d80_rel": 0.012, "d80_rel_se": 0.004, "d80_rel_dof": 4}
    entry = runner._check_metric(check, values)
    assert entry["status"] == "FAIL"
    assert entry["dof"] == 4


def test_worst_point_is_chosen_by_verdict_not_by_size():
    rows = [
        {"value": 0.07, "se": 0.001, "threshold": 1},  # PASS within 0.1
        {
            "value": 0.06,
            "se": 0.025,
            "threshold": 2,
        },  # straddles the margin: FAIL or UNDERPOWERED
        {"value": 0.0, "se": 0.0, "threshold": 3},
    ]
    worst = gates.worst_by_verdict(rows, 0.1)
    assert worst["threshold"] == 2
    assert worst["verdict"] in ("FAIL", "UNDERPOWERED")
    passing = [{"value": 0.01, "se": 0.001}, {"value": -0.03, "se": 0.001}]
    assert gates.worst_by_verdict(passing, 0.1)["index"] == 1
    with pytest.raises(ValueError):
        gates.worst_by_verdict([], 0.1)


def test_ratio_bias_is_the_clustered_ratio_of_sums():
    rng = np.random.default_rng(1)
    reference = rng.uniform(50, 150, 200)
    candidate = reference * 1.02 + rng.normal(0, 3, 200)
    bias, se = gates.ratio_bias(candidate, reference)
    assert bias == pytest.approx(candidate.sum() / reference.sum() - 1)
    residual = candidate - (1 + bias) * reference
    expected = math.sqrt(200 / 199 * np.sum(residual**2)) / reference.sum()
    assert se == pytest.approx(expected)


def test_paired_differences_vanish_for_identical_inputs():
    hits = [3, 4, 5, 6]
    total = [10, 10, 10, 10]
    assert gates.paired_fraction_difference(hits, total, hits, total) == (0.0, 0.0)
    value, se = gates.paired_ratio_difference(hits, total, hits, total)
    assert value == 0.0 and se == 0.0


def test_range_gate():
    case = _case(metrics=[{"metric": "p", "min": 0.001, "basis": "Holm alpha"}])
    runner.validate_case(case)
    with pytest.raises(runner.ConfigError, match="min must not exceed max"):
        runner.validate_case(_case(metrics=[{"metric": "chi2", "min": 2, "max": 1}]))
    with pytest.raises(runner.ConfigError, match="unknown atol"):
        runner.validate_case(_case(metrics=[{"metric": "chi2", "max": 2, "atol": 1}]))
    check = {"metric": "chi2", "max": 2.0}
    assert runner._check_metric(check, {"chi2": 1.5})["status"] == "PASS"
    assert runner._check_metric(check, {"chi2": 2.5})["status"] == "FAIL"
    check = {"metric": "p", "min": 0.001}
    assert runner._check_metric(check, {"p": 0.0005})["status"] == "FAIL"


# ---- shared statistics and run plumbing (single implementations in gates.py / obdeect_cli.py)


def test_mcnemar_exact_p_hand_values():
    assert gates.mcnemar_exact_p(0, 0) == 1.0
    assert gates.mcnemar_exact_p(5, 5) == 1.0
    assert gates.mcnemar_exact_p(10, 0) == pytest.approx(2 / 1024)
    assert gates.mcnemar_exact_p(7, 3) == pytest.approx(2 * 176 / 1024)
    assert gates.mcnemar_exact_p(3, 7) == gates.mcnemar_exact_p(7, 3)


def test_paired_flag_difference_hand_value():
    # n = 4: candidate-only 1, reference-only 0 -> diff 1/4, se = sqrt(1 - 1/4) / 4.
    diff, se = gates.paired_flag_difference(
        [True, True, False, False], [True, True, True, False]
    )
    assert diff == pytest.approx(0.25)
    assert se == pytest.approx(math.sqrt(0.75) / 4)
    with pytest.raises(ValueError):
        gates.paired_flag_difference([True], [False])


def test_paired_ratio_and_fraction_difference_match_the_old_adapter_formula():
    # The removed camera_methods copies: residual z = (num - R den) / sum(den), se = sqrt(K/(K-1) sum z^2).
    num_a, den_a = np.array([3.0, 5.0, 4.0, 6.0]), np.array([10.0, 11.0, 9.0, 12.0])
    num_b, den_b = np.array([3.5, 4.0, 4.5, 5.0]), np.array([10.0, 10.0, 10.0, 10.0])

    def residual(n, d):
        r = n.sum() / d.sum()
        return r, (n - r * d) / d.sum()

    r_a, z_a = residual(num_a, den_a)
    r_b, z_b = residual(num_b, den_b)
    k = 4
    value, se = gates.paired_ratio_difference(num_a, den_a, num_b, den_b)
    dz = z_a / r_b - r_a * z_b / r_b**2
    assert value == pytest.approx(r_a / r_b - 1)
    assert se == pytest.approx(math.sqrt(k / (k - 1) * np.sum(dz**2)))
    value, se = gates.paired_fraction_difference(num_a, den_a, num_b, den_b)
    assert value == pytest.approx(r_a - r_b)
    assert se == pytest.approx(math.sqrt(k / (k - 1) * np.sum((z_a - z_b) ** 2)))
    from obdeect_validation.adapters import camera_methods as cm

    assert cm.cluster_ratio_of_sums(
        num_a, den_a, num_b, den_b
    ) == gates.paired_ratio_difference(num_a, den_a, num_b, den_b)
    assert cm.fraction_difference(
        num_a, den_a, num_b, den_b
    ) == gates.paired_fraction_difference(num_a, den_a, num_b, den_b)


def test_chain_mode3_biases_use_the_gates_statistics():
    from obdeect_validation.adapters import chain_mode3 as c3

    rows = [(1.0, 10.0, 0.5), (3.0, 10.0, 1.5), (2.0, 20.0, None), (6.0, 10.0, 2.5)]
    # Old formula: bias = sum(D)/sum(R), se = sqrt(K/(K-1) sum (D - bias R)^2) / sum(R).
    diff, ref = np.array([1.0, 3.0, 2.0, 6.0]), np.array([10.0, 10.0, 20.0, 10.0])
    bias = diff.sum() / ref.sum()
    se = math.sqrt(4 / 3 * np.sum((diff - bias * ref) ** 2)) / ref.sum()
    got = c3.clustered_pe_bias(rows)
    assert got[0] == pytest.approx(bias, rel=1e-12)
    assert got[1] == pytest.approx(se, rel=1e-12)
    mean, se = c3.clustered_time_bias(rows)
    assert mean == pytest.approx(1.5)
    assert se == pytest.approx(math.sqrt(1.0) / math.sqrt(3))


def test_camera_run_command_line_order_is_kept():
    from obdeect_validation.adapters import camera_common as cc
    from obdeect_validation.adapters import obdeect_cli as cli

    assert cli.camera_run(
        "m", "-", seed=1, nsb=True, zenith_deg="20", workers=None
    ) == [
        "obdeect",
        "camera",
        "run",
        "m",
        "-",
        "--seed",
        1,
        "--nsb",
        "--zenith-deg",
        "20",
    ]
    setup = type("S", (), {"seed": 3, "telescope_id": 2, "zenith_deg": 20.0})()
    assert cc.native_argv(setup, "m", "p", "o", True, 5) == [
        "obdeect",
        "camera",
        "run",
        "m",
        "p",
        "--seed",
        3,
        "--telescope",
        2,
        "--output",
        "o",
        "--zenith-deg",
        "20",
        "--nsb",
        "--pedestal-events",
        5,
    ]
    assert cc.native_argv(setup, "m", "p", "o") == [
        "obdeect",
        "camera",
        "run",
        "m",
        "p",
        "--seed",
        3,
        "--telescope",
        2,
        "--output",
        "o",
        "--zenith-deg",
        "20",
    ]
