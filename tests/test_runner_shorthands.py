"""Case-file and suite shorthands of the runner."""

import json

import pytest

from obdeect_validation import runner


def test_config_records_splice_and_key_substitution():
    value = {
        "template": {
            "id": "a-{{n}}",
            "commands": [
                {"sim_telarray_config": "{{tel}}", "site": "North"},
                {"name": "run-{{n}}", "argv": ["x", "{{extra}}"]},
            ],
            "metrics": [{"records": {"m1": "first", "m2": "second"}}],
            "variants": {"null": {"append_argv": {"run-{{n}}": ["--null"]}}},
        },
        "matrix": [{"n": 1, "tel": "LSTN-01", "extra": ["--flag", "2"]}],
    }
    (case,) = runner.expand_cases(value, "file")
    config, run = case["commands"]
    assert config["timeout"] == 900
    assert config["argv"][4] == "LSTN-01"
    assert config["argv"][6] == "8.0.0"
    assert run["argv"] == ["x", "--flag", "2"]
    assert [m["metric"] for m in case["metrics"]] == ["m1", "m2"]
    assert all(m["record"] is True for m in case["metrics"])
    assert list(case["variants"]["null"]["append_argv"]) == ["run-1"]


def test_config_shorthand_rejects_unknown_keys():
    value = {"id": "a", "commands": [{"sim_telarray_config": "x", "sites": "North"}]}
    with pytest.raises(runner.ConfigError, match="sim_telarray_config"):
        runner.expand_cases(value, "file")


def test_suite_entry_may_name_a_suite(tmp_path):
    case = {"id": "a", "commands": [{"name": "c", "argv": ["true"]}]}
    (tmp_path / "case.json").write_text(json.dumps(case))
    (tmp_path / "one.json").write_text('{"id": "one", "cases": ["case.json"]}')
    (tmp_path / "all.json").write_text('{"id": "all", "cases": ["one.json"]}')
    suite = runner.load_suite(tmp_path / "all.json")
    assert [c["id"] for c in suite["cases"]] == ["a"]
