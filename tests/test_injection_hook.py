"""The generic --inject-metric hook of the injection and null variants."""

import json

import pytest

from obdeect_validation.adapters import common


def test_set_shift_scale_and_null() -> None:
    metrics = {"a": 2.0, "b": 3.0, "c": 4.0}
    common.apply_injection(metrics, ["a=10", "b+=0.5", "c*=1"])
    assert metrics == {"a": 10.0, "b": 3.5, "c": 4.0}


def test_unknown_metric_and_bad_spec_raise() -> None:
    with pytest.raises(ValueError, match="no metric"):
        common.apply_injection({"a": 1.0}, ["x=1"])
    with pytest.raises(ValueError, match="bad"):
        common.apply_injection({"a": 1.0}, ["a"])
    with pytest.raises(ValueError, match="finite"):
        common.apply_injection({"a": None}, ["a+=1"])


def test_results_main_applies_injection(tmp_path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    common.results_main(
        lambda root: ({"x": 1.0}, {}), "d", argv=["--inject-metric", "x+=2"]
    )
    assert json.loads((tmp_path / "metrics.json").read_text()) == {"x": 3.0}


def test_consume_injection_strips_and_remembers(tmp_path, monkeypatch) -> None:
    rest = common.consume_injection(
        ["x", "--inject-metric", "m+=1", "--inject-metric=n*=2", "y"]
    )
    assert rest == ["x", "y"]
    monkeypatch.chdir(tmp_path)
    common.write_results({"m": 1.0, "n": 3.0}, None)
    assert json.loads((tmp_path / "metrics.json").read_text()) == {"m": 2.0, "n": 6.0}
    common.consume_injection([])  # leave no state behind for other tests


def test_every_injection_names_a_gated_metric() -> None:
    """Variants that use the hook name the metric they shift in ``detect`` (runner validates it)."""
    from pathlib import Path

    from obdeect_validation.runner import load_case_file

    for path in sorted((Path(__file__).resolve().parents[1] / "cases").rglob("*.json")):
        for case in load_case_file(path):
            spec = case.get("variants", {}).get("injection", {})
            argv = [a for v in spec.get("append_argv", {}).values() for a in v]
            for i, arg in enumerate(argv[:-1]):
                if arg == "--inject-metric":
                    name = (
                        argv[i + 1].replace("+=", "=").replace("*=", "=").split("=")[0]
                    )
                    assert name in spec.get("detect", []), (case["id"], name)


def test_results_main_takes_injection_after_subparser_arguments(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    # the parsed specs are process-wide: keep them out of the other tests
    monkeypatch.setattr(common, "_PARSED_INJECTION", [])

    def add_arguments(parser):
        parser.add_subparsers(dest="part", required=True).add_parser("one")

    common.results_main(
        lambda root, args: ({"x": 1.0}, {}),
        "d",
        add_arguments,
        argv=["one", "--inject-metric", "x+=2"],
    )
    assert json.loads((tmp_path / "metrics.json").read_text())["x"] == 3.0
