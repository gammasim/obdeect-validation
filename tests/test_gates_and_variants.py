import json
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import pytest

from obdeect_validation import cli, gates, runner
from obdeect_validation.runner import ConfigError

PYTHON = sys.executable

# Writes energy = first appended argument (default 1.0) and delta/se as given.
ENERGY_CODE = (
    "import json,sys; "
    "json.dump({'energy': float(sys.argv[1]) if len(sys.argv) > 1 else 1.0},"
    " open('metrics.json','w'))"
)


def _metrics_command(values: dict[str, float]) -> dict[str, Any]:
    code = f"import json; json.dump({values!r}, open('metrics.json','w'))"
    return {"name": "produce", "argv": [PYTHON, "-c", code]}


def _energy_command() -> dict[str, Any]:
    return {"name": "produce", "argv": [PYTHON, "-c", ENERGY_CODE]}


def _case(
    metrics: list[dict[str, Any]],
    command: dict[str, Any],
    variants: dict[str, Any] | None = None,
) -> dict[str, Any]:
    case: dict[str, Any] = {"id": "sample", "commands": [command], "metrics": metrics}
    if variants is not None:
        case["variants"] = variants
    return case


def _run(tmp_path: Path, case: dict[str, Any], variant: str | None = None) -> dict:
    tmp_path.mkdir(parents=True, exist_ok=True)
    case_file = tmp_path / "case.json"
    case_file.write_text(json.dumps(case), encoding="utf-8")
    return runner.run(None, case_file, tmp_path / "out", None, variant=variant)


def _case_result(summary: dict[str, Any]) -> dict[str, Any]:
    (result,) = summary["cases"]
    return result


EQUIV = {"metric": "delta", "equivalence": {"margin": 1.0, "se_metric": "se"}}


# --- gates ---------------------------------------------------------------------


@pytest.mark.parametrize(
    ("value", "se", "expected"),
    [
        (0.0, 0.1, "PASS"),  # interval [-0.16, 0.16] inside [-1, 1]
        (2.0, 0.1, "FAIL"),  # interval entirely above the margin
        (-2.0, 0.1, "FAIL"),  # interval entirely below the margin
        (0.95, 0.1, "FAIL"),  # straddles the upper margin, well powered
        (0.0, 0.5, "UNDERPOWERED"),  # se above margin / 4, interval inside
    ],
)
def test_equivalence_verdict_table(value: float, se: float, expected: str) -> None:
    result = gates.equivalence(value, se, 1.0)
    assert result["verdict"] == expected
    assert result["lower"] == pytest.approx(value - gates.Z90 * se)
    assert result["upper"] == pytest.approx(value + gates.Z90 * se)


def test_equivalence_fail_takes_precedence_over_underpowered() -> None:
    # Interval entirely outside the margin is FAIL even though se is large.
    assert gates.equivalence(5.0, 1.0, 1.0)["verdict"] == "FAIL"


@pytest.mark.parametrize(
    ("value", "se", "margin", "power_factor"),
    [
        (math.nan, 0.1, 1.0, 4.0),
        (math.inf, 0.1, 1.0, 4.0),
        (0.0, -0.1, 1.0, 4.0),
        (0.0, 0.1, 0.0, 4.0),
        (0.0, 0.1, -1.0, 4.0),
    ],
)
def test_equivalence_rejects_invalid_inputs(
    value: float, se: float, margin: float, power_factor: float
) -> None:
    with pytest.raises(ValueError):
        gates.equivalence(value, se, margin, power_factor)


@pytest.mark.parametrize(
    ("value", "se"), [(0.0, math.inf), (0.0, math.nan), (None, math.inf), (0.1, None)]
)
def test_equivalence_without_finite_se_is_underpowered(value, se) -> None:
    # Fewer than two events (cluster_mean_se gives se = inf): not decidable, not an error.
    assert gates.equivalence(value, se, 1.0)["verdict"] == "UNDERPOWERED"


def test_required_events() -> None:
    assert gates.required_events(1.0, 0.1) == 1600
    assert gates.required_events(1.0, 0.3) == math.ceil((4 / 0.3) ** 2)


def test_cluster_mean_se() -> None:
    mean, se = gates.cluster_mean_se([1.0, 2.0, 3.0])
    assert mean == pytest.approx(2.0)
    assert se == pytest.approx(1.0 / math.sqrt(3))
    assert gates.cluster_mean_se([1.0])[1] == math.inf


def test_paired_relative_difference_skips_non_positive_reference() -> None:
    mean, se = gates.paired_relative_difference([2.0, 3.0, 4.0], [1.0, 2.0, 0.0])
    # per-event relative differences: 1.0 and 0.5 (third event has r = 0)
    assert mean == pytest.approx(0.75)
    assert se == pytest.approx(0.25)  # std(ddof=1) = 0.3536, divided by sqrt(2)
    with pytest.raises(ValueError):
        gates.paired_relative_difference([1.0], [1.0, 2.0])


def test_holm_step_down_stops_at_first_retained() -> None:
    assert gates.holm([0.0001, 0.0005, 0.2], alpha=0.001) == [True, True, False]
    # 0.0004 is below alpha but not below alpha / 3: nothing is rejected.
    assert gates.holm([0.2, 0.0004, 0.0006], alpha=0.001) == [False, False, False]


def test_anderson_returns_a_number() -> None:
    a = [0.1 * i for i in range(50)]
    assert isinstance(gates.anderson_darling_2samp(a, a), float)


def test_distribution_pvalue_floors_explicitly_and_records_it() -> None:
    a = [float(i) for i in range(200)]
    b = [
        float(i) + 500.0 for i in range(200)
    ]  # clearly different: AD p at the SciPy floor
    result = gates.distribution_pvalue(a, b)
    assert result["test"] == "ad"
    assert result["floored"] is True
    assert result["pvalue"] == 0.0
    assert result["pvalue_scipy"] == pytest.approx(gates.AD_PVALUE_FLOOR)
    assert gates.holm([result["pvalue"]] * 8, alpha=0.001) == [True] * 8
    same = gates.distribution_pvalue(a, a)
    assert same["floored"] is False
    assert same["pvalue"] == same["pvalue_scipy"] > 0.001


# --- validate_case ---------------------------------------------------------------


def test_validate_accepts_new_check_forms() -> None:
    case = _case(
        [
            {"metric": "delta", "expected": 0.0, "atol": 0.1},
            {
                "metric": "delta",
                "equivalence": {
                    "margin": 0.02,
                    "se_metric": "se",
                    "reference": 0.01,
                    "power_factor": 3,
                },
            },
            {"metric": "info", "record": True, "reason": "context only"},
        ],
        _energy_command(),
    )
    assert runner.validate_case(case)["metrics"][1]["equivalence"]["margin"] == 0.02


@pytest.mark.parametrize(
    ("check", "message"),
    [
        (
            {"metric": "m", "equivalence": {"margin": 1, "se_metric": "s", "x": 1}},
            "unknown x",
        ),
        ({"metric": "m", "equivalence": {"margin": 0, "se_metric": "s"}}, "positive"),
        ({"metric": "m", "equivalence": {"margin": 1, "se_metric": ""}}, "se_metric"),
        ({"metric": "m", "equivalence": {"se_metric": "s"}}, "missing margin"),
        (
            {"metric": "m", "equivalence": {"margin": 1, "se_metric": "s"}, "atol": 1},
            "unknown atol",
        ),
        ({"metric": "m", "record": True}, "missing reason"),
        ({"metric": "m", "record": True, "reason": ""}, "reason"),
        ({"metric": "m", "record": False, "reason": "x"}, "must be true"),
        ({"metric": "m", "record": True, "reason": "x", "atol": 1}, "unknown atol"),
    ],
)
def test_validate_rejects_bad_check_forms(check: dict, message: str) -> None:
    with pytest.raises(ConfigError, match=message):
        runner.validate_case(_case([check], _energy_command()))


@pytest.mark.parametrize(
    ("variants", "message"),
    [
        ({"other": {"append_argv": {}}}, "unknown variant"),
        ({"injection": {"append_argv": {}}}, 'must be "FAIL" for injection'),
        ({"injection": {"append_argv": {}, "expect": "PASS"}}, "must be"),
        ({"null": {"append_argv": {}, "expect": "FAIL"}}, "only allowed"),
        ({"null": {"append_argv": {"nope": ["1"]}}}, "unknown command 'nope'"),
        ({"null": {"append_argv": {"produce": "1"}}}, "list of strings"),
        ({"null": {"append_argv": {"produce": [1]}}}, "list of strings"),
        ({"null": {"append_argv": {}, "description": ""}}, "description"),
        ({"null": {}}, "append_argv"),
        ({"null": {"append_argv": {}, "extra": 1}}, "unknown extra"),
    ],
)
def test_validate_rejects_bad_variants(variants: dict, message: str) -> None:
    with pytest.raises(ConfigError, match=message):
        runner.validate_case(_case([], _energy_command(), variants=variants))


def test_validate_accepts_variants() -> None:
    variants = {
        "null": {"append_argv": {"produce": ["1.0"]}, "description": "reference"},
        "injection": {"append_argv": {"produce": ["5.0"]}, "expect": "FAIL"},
    }
    case = runner.validate_case(_case([], _energy_command(), variants=variants))
    assert set(case["variants"]) == {"null", "injection"}


# --- evaluation ------------------------------------------------------------------


def test_equivalence_check_statuses_end_to_end(tmp_path: Path) -> None:
    cases = {
        "PASS": {"delta": 0.0, "se": 0.1},
        "FAIL": {"delta": 2.0, "se": 0.1},
        "UNDERPOWERED": {"delta": 0.0, "se": 0.5},
    }
    for expected, values in cases.items():
        summary = _run(tmp_path / expected, _case([EQUIV], _metrics_command(values)))
        result = _case_result(summary)
        assert result["status"] == expected
        assert result["metrics"][0]["status"] == expected
        assert summary["status"] == expected


def test_equivalence_reference_is_subtracted(tmp_path: Path) -> None:
    check = {
        "metric": "delta",
        "equivalence": {"margin": 1.0, "se_metric": "se", "reference": 2.0},
    }
    summary = _run(
        tmp_path, _case([check], _metrics_command({"delta": 2.0, "se": 0.1}))
    )
    assert _case_result(summary)["status"] == "PASS"


def test_record_only_checks_never_change_status(tmp_path: Path) -> None:
    metrics = [
        {"metric": "info", "record": True, "reason": "context"},
        {"metric": "absent", "record": True, "reason": "not produced"},
    ]
    summary = _run(tmp_path, _case(metrics, _metrics_command({"info": 3.5})))
    result = _case_result(summary)
    assert result["status"] == "RECORDED"
    assert summary["status"] == "RECORDED"
    assert [m["status"] for m in result["metrics"]] == ["REC", "REC"]
    assert result["metrics"][0]["actual"] == 3.5
    assert result["metrics"][1]["actual"] is None


def test_record_check_with_non_numeric_value_is_error(tmp_path: Path) -> None:
    metrics = [{"metric": "info", "record": True, "reason": "context"}]
    command = _metrics_command({"info": "text"})
    result = _case_result(_run(tmp_path, _case(metrics, command)))
    assert result["status"] == "ERROR"


def test_missing_se_metric_is_error(tmp_path: Path) -> None:
    result = _case_result(
        _run(tmp_path, _case([EQUIV], _metrics_command({"delta": 0.0})))
    )
    assert result["status"] == "ERROR"
    assert "'se'" in result["metric_error"]


def test_underpowered_is_written_as_junit_failure(tmp_path: Path) -> None:
    _run(tmp_path, _case([EQUIV], _metrics_command({"delta": 0.0, "se": 0.5})))
    root = ET.parse(tmp_path / "out" / "junit.xml").getroot()
    failure = root.find("testcase/failure")
    assert failure is not None and failure.get("message") == "UNDERPOWERED"


def test_blocked_candidate_pipeline_reports_the_recorded_reason(tmp_path: Path) -> None:
    # The adapter writes only the blocked marker; the error must name the reason, not the
    # first metric it did not write.
    code = (
        "import json; json.dump({'candidate_pipeline_complete': 0}, open('metrics.json','w'));"
        " json.dump({'blocked': 'null reference: no trigger'}, open('details.json','w'))"
    )
    metrics = [
        {"metric": "candidate_pipeline_complete", "expected": 1, "atol": 0},
        EQUIV,
    ]
    command = {"name": "produce", "argv": [PYTHON, "-c", code]}
    result = _case_result(_run(tmp_path, _case(metrics, command)))
    assert result["status"] == "ERROR"
    assert result["metric_error"] == (
        "candidate pipeline incomplete: null reference: no trigger"
    )


def test_blocked_verdict_reports_the_case_as_blocked(tmp_path: Path) -> None:
    # A setup that cannot run (no enabled pixels) is BLOCKED, not ERROR; the reason is kept.
    code = (
        "import json; json.dump({'candidate_pipeline_complete': 0}, open('metrics.json','w'));"
        " json.dump({'blocked': 'reference (sim_telarray) reports no enabled pixels',"
        " 'verdict': 'BLOCKED'}, open('details.json','w'))"
    )
    metrics = [
        {"metric": "candidate_pipeline_complete", "expected": 1, "atol": 0},
        EQUIV,
    ]
    command = {"name": "produce", "argv": [PYTHON, "-c", code]}
    result = _case_result(_run(tmp_path, _case(metrics, command)))
    assert result["status"] == "BLOCKED"
    assert result["reason"] == "reference (sim_telarray) reports no enabled pixels"
    assert "metric_error" not in result


@pytest.mark.parametrize(
    ("statuses", "expected"),
    [
        (["PASS", "UNDERPOWERED"], "UNDERPOWERED"),
        (["UNDERPOWERED", "FAIL"], "FAIL"),
        (["FAIL", "BLOCKED"], "BLOCKED"),
        (["BLOCKED", "ERROR"], "ERROR"),
        (["PASS", "PASS"], "PASS"),
    ],
)
def test_overall_precedence(statuses: list[str], expected: str) -> None:
    assert runner._overall([{"status": s} for s in statuses]) == expected


def test_overall_precedence_end_to_end(tmp_path: Path) -> None:
    suite = {
        "id": "unit",
        "cases": [
            _case([EQUIV], _metrics_command({"delta": 0.0, "se": 0.5})),
            {**_case([], _energy_command()), "id": "plain"},
        ],
    }
    suite_file = tmp_path / "suite.json"
    suite_file.write_text(json.dumps(suite), encoding="utf-8")
    summary = runner.run(suite_file, None, tmp_path / "out", None)
    assert [c["status"] for c in summary["cases"]] == ["UNDERPOWERED", "RECORDED"]
    assert summary["status"] == "UNDERPOWERED"


@pytest.mark.parametrize(
    "values", [{"delta": 0.1, "se": None}, {"delta": None, "se": None}]
)
def test_null_metric_is_underpowered_not_error(tmp_path: Path, values) -> None:
    # Adapters write null value/se when there are too few events.
    summary = _run(tmp_path, _case([EQUIV], _metrics_command(values)))
    assert _case_result(summary)["status"] == "UNDERPOWERED"


def test_missing_metric_is_still_error(tmp_path: Path) -> None:
    summary = _run(tmp_path, _case([EQUIV], _metrics_command({"delta": 0.1})))
    assert _case_result(summary)["status"] == "ERROR"


def test_cli_exit_code_four_for_underpowered(tmp_path: Path, capsys) -> None:
    case_file = tmp_path / "case.json"
    case_file.write_text(
        json.dumps(_case([EQUIV], _metrics_command({"delta": 0.0, "se": 0.5}))),
        encoding="utf-8",
    )
    code = cli.main(
        ["run", "--case", str(case_file), "--output", str(tmp_path / "out")]
    )
    assert code == 4
    assert json.loads(capsys.readouterr().out)["status"] == "UNDERPOWERED"


# --- variants --------------------------------------------------------------------


def test_null_variant_appends_argv(tmp_path: Path) -> None:
    check = {"metric": "energy", "expected": 2.5, "atol": 0.01}
    variants = {"null": {"append_argv": {"produce": ["2.5"]}}}
    case = _case([check], _energy_command(), variants=variants)
    without = _case_result(_run(tmp_path / "plain", case))
    assert without["status"] == "FAIL"  # energy 1.0 without the appended argument
    summary = _run(tmp_path / "null", case, variant="null")
    result = _case_result(summary)
    assert result["status"] == "PASS"
    assert result["variant"] == "null"
    assert summary["variant"] == "null"
    assert "sensitivity" not in result


def test_injection_detected_when_gated_fails(tmp_path: Path) -> None:
    check = {"metric": "energy", "expected": 1.0, "atol": 0.01}
    variants = {"injection": {"append_argv": {"produce": ["5.0"]}, "expect": "FAIL"}}
    summary = _run(
        tmp_path, _case([check], _energy_command(), variants=variants), "injection"
    )
    result = _case_result(summary)
    assert result["gated_status"] == "FAIL"
    assert result["status"] == "PASS"
    assert result["sensitivity"] == "detected"
    assert summary["status"] == "PASS"


def test_injection_missed_when_gated_passes(tmp_path: Path) -> None:
    check = {"metric": "energy", "expected": 1.0, "atol": 0.01}
    variants = {"injection": {"append_argv": {"produce": ["1.0"]}, "expect": "FAIL"}}
    summary = _run(
        tmp_path, _case([check], _energy_command(), variants=variants), "injection"
    )
    result = _case_result(summary)
    assert result["gated_status"] == "PASS"
    assert result["status"] == "FAIL"
    assert result["sensitivity"] == "missed"
    assert summary["status"] == "FAIL"


def test_injection_judged_by_all_gates_or_the_named_ones(tmp_path: Path) -> None:
    # Without "detect" every gate counts (a tolerance gate can detect the injected error);
    # with "detect" only the named gates count, so an unrelated failure is not a detection.
    exact = {"metric": "count", "expected": 1.0, "atol": 0.0}
    command = _metrics_command({"delta": 0.0, "se": 0.01, "count": 2.0})
    variants = {"injection": {"append_argv": {}, "expect": "FAIL"}}
    result = _case_result(
        _run(
            tmp_path / "all",
            _case([EQUIV, exact], command, variants=variants),
            "injection",
        )
    )
    assert result["gated_status"] == "FAIL"
    assert result["sensitivity"] == "detected"
    variants = {"injection": {"append_argv": {}, "expect": "FAIL", "detect": ["delta"]}}
    result = _case_result(
        _run(
            tmp_path / "named",
            _case([EQUIV, exact], command, variants=variants),
            "injection",
        )
    )
    assert result["gated_status"] == "PASS"
    assert result["sensitivity"] == "missed"


def test_undefined_variant_is_blocked_and_not_run(tmp_path: Path) -> None:
    check = {"metric": "energy", "expected": 1.0, "atol": 0.01}
    case = _case([check], _energy_command())
    summary = _run(tmp_path, case, variant="injection")
    result = _case_result(summary)
    assert result["status"] == "BLOCKED"
    assert result["reason"] == "variant injection not defined"
    assert result["variant"] == "injection"
    assert not (tmp_path / "out" / "sample" / "metrics.json").exists()


def test_variant_placeholders_are_expanded(tmp_path: Path) -> None:
    # The command reports 1.0 only if the appended "{python}" was expanded to the interpreter.
    code = (
        "import json,sys; json.dump({'same': 1.0 if sys.argv[1] == sys.executable"
        " else 0.0}, open('metrics.json','w'))"
    )
    command = {"name": "produce", "argv": [PYTHON, "-c", code]}
    check = {"metric": "same", "expected": 1.0, "atol": 0.01}
    variants = {"null": {"append_argv": {"produce": ["{python}"]}}}
    case = _case([check], command, variants=variants)
    result = _case_result(_run(tmp_path, case, variant="null"))
    assert result["steps"][0]["argv"][-1] == PYTHON
    assert result["status"] == "PASS"


def test_unknown_variant_name_rejected_by_run(tmp_path: Path) -> None:
    case_file = tmp_path / "case.json"
    case_file.write_text(json.dumps(_case([], _energy_command())), encoding="utf-8")
    with pytest.raises(ConfigError, match="unknown variant"):
        runner.run(None, case_file, tmp_path / "out", None, variant="bogus")


def test_cli_variant_option(tmp_path: Path, capsys) -> None:
    variants = {"null": {"append_argv": {"produce": ["2.5"]}}}
    check = {"metric": "energy", "expected": 2.5, "atol": 0.01}
    case_file = tmp_path / "case.json"
    case_file.write_text(
        json.dumps(_case([check], _energy_command(), variants=variants)),
        encoding="utf-8",
    )
    code = cli.main(
        [
            "run",
            "--case",
            str(case_file),
            "--output",
            str(tmp_path / "out"),
            "--variant",
            "null",
        ]
    )
    assert code == 0
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["variant"] == "null"
    assert summary["cases"][0]["variant"] == "null"
    capsys.readouterr()


def test_record_checks_next_to_a_gate_keep_the_gate_status(tmp_path: Path) -> None:
    metrics = [
        {"metric": "info", "record": True, "reason": "context"},
        {"metric": "info", "expected": 3.5, "atol": 0},
    ]
    summary = _run(tmp_path, _case(metrics, _metrics_command({"info": 3.5})))
    assert _case_result(summary)["status"] == "PASS"


def test_remove_intermediate_keeps_small_and_result_files(
    tmp_path: Path, monkeypatch
) -> None:
    from obdeect_validation import runner

    monkeypatch.delenv("KEEP_INTERMEDIATE", raising=False)
    big = tmp_path / "sub" / "photons.pst"
    big.parent.mkdir()
    big.write_bytes(b"0" * runner.INTERMEDIATE_MIN_BYTES)
    small = tmp_path / "small.simtel"
    small.write_bytes(b"0" * 10)
    metrics = tmp_path / "metrics.json"
    metrics.write_text("{}")
    removed = runner.remove_intermediate(tmp_path)
    assert removed == {
        "files": ["sub/photons.pst"],
        "bytes": runner.INTERMEDIATE_MIN_BYTES,
    }
    assert not big.exists() and small.exists() and metrics.exists()


def test_keep_intermediate_disables_removal(tmp_path: Path, monkeypatch) -> None:
    from obdeect_validation import runner

    monkeypatch.setenv("KEEP_INTERMEDIATE", "1")
    big = tmp_path / "events.simtel.zst"
    big.write_bytes(b"0" * runner.INTERMEDIATE_MIN_BYTES)
    assert runner.remove_intermediate(tmp_path)["files"] == []
    assert big.exists()


def test_weighted_yield_ratio_se_counts_bunches() -> None:
    from obdeect_validation.adapters import source_comparison

    unit = source_comparison.weighted_yield_ratio_se([1.0] * 100, [1.0] * 100)
    assert unit == pytest.approx(math.sqrt(2 / 100))
    # The same photons in bunches of 2: half as many Poisson counts, sqrt(2) larger se.
    bunched = source_comparison.weighted_yield_ratio_se([2.0] * 50, [2.0] * 50)
    assert bunched == pytest.approx(unit * math.sqrt(2))


# --- case templates ----------------------------------------------------------------


def _template(tmp_path: Path) -> Path:
    check = {"metric": "energy", "expected": "{{energy}}", "atol": 0.01}
    case = {
        "id": "sample-{{tag}}",
        "commands": [
            {**_energy_command(), "argv": [PYTHON, "-c", ENERGY_CODE, "{{arg}}"]}
        ],
        "metrics": [check],
    }
    path = tmp_path / "template.json"
    path.write_text(
        json.dumps(
            {
                "template": case,
                "matrix": [
                    {"tag": "a", "arg": "2.0", "energy": 2.0},
                    {"tag": "b", "arg": "3.0", "energy": 3.0},
                ],
            }
        ),
        encoding="utf-8",
    )
    return path


def test_template_expands_one_case_per_row(tmp_path: Path) -> None:
    cases = runner.load_case_file(_template(tmp_path))
    assert [c["id"] for c in cases] == ["sample-a", "sample-b"]
    assert cases[1]["metrics"][0]["expected"] == 3.0  # whole placeholder keeps the type
    summary = runner.run(None, tmp_path / "template.json", tmp_path / "out", None)
    assert [c["status"] for c in summary["cases"]] == ["PASS", "PASS"]


def test_suite_entry_selects_one_template_case(tmp_path: Path) -> None:
    _template(tmp_path)
    suite = tmp_path / "suite.json"
    suite.write_text(
        json.dumps({"id": "s", "cases": ["template.json#sample-b"]}), encoding="utf-8"
    )
    assert [c["id"] for c in runner.load_suite(suite)["cases"]] == ["sample-b"]
    suite.write_text(
        json.dumps({"id": "s", "cases": ["template.json#sample-c"]}), encoding="utf-8"
    )
    with pytest.raises(ConfigError, match="no case 'sample-c'"):
        runner.load_suite(suite)


def test_template_placeholder_without_value_is_an_error(tmp_path: Path) -> None:
    path = tmp_path / "t.json"
    path.write_text(
        json.dumps(
            {
                "template": {"id": "x-{{tag}}", "commands": [], "metrics": []},
                "matrix": [{}],
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ConfigError, match="no matrix value"):
        runner.load_case_file(path)


def test_matrix_row_drops_and_adds_gates(tmp_path: Path) -> None:
    gate = {"metric": "energy", "expected": 1.0, "atol": 5.0, "basis": "test"}
    extra = {"metric": "extra", "record": True, "reason": "row only"}
    path = tmp_path / "t.json"
    template = {
        "id": "x-{{tag}}",
        "commands": [_energy_command()],
        "metrics": [gate, {"metric": "other", "record": True, "reason": "r"}],
    }
    rows = [
        {"tag": "a"},
        {"tag": "b", "drop_metrics": ["other"], "extra_metrics": [extra]},
    ]
    path.write_text(
        json.dumps({"template": template, "matrix": rows}), encoding="utf-8"
    )
    a, b = runner.load_case_file(path)
    assert [m["metric"] for m in a["metrics"]] == ["energy", "other"]
    assert [m["metric"] for m in b["metrics"]] == ["energy", "extra"]
    rows[1]["drop_metrics"] = ["missing"]
    path.write_text(
        json.dumps({"template": template, "matrix": rows}), encoding="utf-8"
    )
    with pytest.raises(ConfigError, match="drop_metrics"):
        runner.load_case_file(path)


def test_equivalence_check_accepts_a_reason(tmp_path: Path) -> None:
    check = {**EQUIV, "reason": "context for the equivalence margin"}
    case = _case([check], _metrics_command({"delta": 0.0, "se": 0.1}))
    assert runner.validate_case(case)["metrics"][0]["reason"] == check["reason"]
    assert _case_result(_run(tmp_path, case))["status"] == "PASS"


def test_blocked_chunk_without_checks_is_not_recorded(tmp_path: Path) -> None:
    # A chunk job has no checks; a blocked candidate run must still not be RECORDED (it would be merged).
    code = (
        "import json; json.dump({'candidate_pipeline_complete': 0}, open('metrics.json','w'));"
        " json.dump({'blocked': 'no enabled pixels', 'verdict': 'BLOCKED'}, open('details.json','w'))"
    )
    command = {"name": "produce", "argv": [PYTHON, "-c", code]}
    result = _case_result(_run(tmp_path, _case([], command)))
    assert result["status"] == "BLOCKED"
    assert result["reason"] == "no enabled pixels"


def test_incomplete_chunk_without_checks_is_an_error(tmp_path: Path) -> None:
    code = "import json; json.dump({'candidate_pipeline_complete': 0}, open('metrics.json','w'))"
    command = {"name": "produce", "argv": [PYTHON, "-c", code]}
    result = _case_result(_run(tmp_path, _case([], command)))
    assert result["status"] == "ERROR"
    assert (
        result["metric_error"]
        == "candidate pipeline incomplete: no reason recorded in details.json"
    )


def test_chunk_without_checks_is_recorded_when_complete(tmp_path: Path) -> None:
    code = "import json; json.dump({'candidate_pipeline_complete': 1}, open('metrics.json','w'))"
    command = {"name": "produce", "argv": [PYTHON, "-c", code]}
    assert _case_result(_run(tmp_path, _case([], command)))["status"] == "RECORDED"


def test_injection_chunk_without_checks_is_not_judged(tmp_path: Path) -> None:
    # The chunk has no checks, so it is not judged as a missed injection; its merge judges it.
    command = _metrics_command({"candidate_pipeline_complete": 1})
    variants = {"injection": {"append_argv": {}, "expect": "FAIL"}}
    result = _case_result(
        _run(tmp_path, _case([], command, variants), variant="injection")
    )
    assert result["status"] == "RECORDED"
    assert "sensitivity" not in result
