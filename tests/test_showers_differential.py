"""Differential response gates of S5 (showers): synthetic variant metrics, no sim_telarray."""

import json

import pytest

from obdeect_validation.adapters import shower_differential as sd


def test_absolute_difference_passes_when_variants_respond_alike():
    out = sd.response_difference(0.010, 0.0002, 0.0105, 0.0002, "absolute", 0.002)
    assert out["value"] == pytest.approx(0.0005)
    assert (
        out["verdict"] == "PASS"
    )  # 0.0005 +/- 1.645 * 0.00028 inside 0.002 (se <= 0.0005)


def test_absolute_difference_fails_on_atmosphere_sensitivity():
    out = sd.response_difference(0.010, 0.0003, 0.016, 0.0003, "absolute", 0.002)
    assert out["value"] == pytest.approx(0.006)
    assert out["verdict"] == "FAIL"


def test_ratio_of_ratios_azimuth_and_underpowered():
    out = sd.response_difference(0.02, 0.001, 0.021, 0.001, "ratio", 0.01)
    assert out["value"] == pytest.approx(1.021 / 1.02 - 1.0)
    assert out["verdict"] == "PASS"
    weak = sd.response_difference(0.02, 0.01, 0.021, 0.01, "ratio", 0.01)
    assert weak["verdict"] == "UNDERPOWERED"


def test_unknown_mode_rejected():
    with pytest.raises(ValueError):
        sd.response_difference(0.0, 0.0, 0.0, 0.0, "other", 0.01)


def test_compare_metrics_reads_bias_keys(tmp_path):
    a = {"chain_pe_bias": 0.010, "chain_pe_bias_se": 0.0002}
    b = {"chain_pe_bias": 0.0102, "chain_pe_bias_se": 0.0002}
    (tmp_path / "a.json").write_text(json.dumps(a))
    (tmp_path / "b.json").write_text(json.dumps(b))
    result = sd.compare_metrics(a, b, "absolute", 0.002)
    assert result["value"] == pytest.approx(0.0002)
    assert result["verdict"] == "PASS"


def test_chain_command_adds_table_and_injection_options(tmp_path):
    argv = sd.chain_command(
        tmp_path / "CTAO.cfg",
        "LSTN-01",
        "North",
        "8.0.0",
        tmp_path / "in.iact",
        table=tmp_path / "t.dat",
        inject_scale=0.98,
    )
    assert argv[argv.index("--atmosphere-table") + 1] == str(tmp_path / "t.dat")
    assert argv[argv.index("--inject-scale") + 1] == "0.98"
    plain = sd.chain_command(
        tmp_path / "CTAO.cfg", "LSTN-01", "North", "8.0.0", tmp_path / "in.iact"
    )
    assert "--atmosphere-table" not in plain and "--inject-scale" not in plain


def test_case_arguments_parse_mode_and_injection():
    import argparse

    parser = argparse.ArgumentParser()
    sd._add_case_arguments(parser)
    args = parser.parse_args(
        [
            "--mode",
            "ratio",
            "--config",
            "c.cfg",
            "--input-a",
            "a.iact",
            "--inject-scale-b",
            "0.98",
            "--margin",
            "0.01",
        ]
    )
    assert args.mode == "ratio" and args.inject_scale_b == 0.98 and args.input_b is None
    assert args.margin == 0.01
    with pytest.raises(SystemExit):  # the margin is stated by the case, not defaulted
        parser.parse_args(
            ["--mode", "ratio", "--config", "c.cfg", "--input-a", "a.iact"]
        )
