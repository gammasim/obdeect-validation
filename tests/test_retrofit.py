"""Retrofit of the obdeect-vs-sim_telarray comparisons to the equivalence gates.

Synthetic data only (no simulation): new gate quantities and their standard errors, the null and
injection flags, the model-8.0.0 case files, and a static check that every equivalence metric of
those cases is produced by its adapter.
"""

import argparse
import json
import math
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation import gates
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import (
    camera_flasher,
    camera_pedestal,
    camera_shower,
    camera_timing,
    camera_trigger,
    chain_optics,
    source_comparison,
)
from obdeect_validation.adapters import simtools_validate_optics as optics
from obdeect_validation.runner import load_case_file

ROOT = Path(__file__).resolve().parents[1]
ADAPTERS = ROOT / "src/obdeect_validation/adapters"
NEW_CASE_DIRS = ("camera", "chain", "optics")


# --------------------------------------------------------------------------------------------
# Shared helpers
# --------------------------------------------------------------------------------------------


def _aligned(events=12, pixels=5, samples=20, seed=3, pe_scale=1.0):
    """Aligned camera events with a pulse in samples 5..14 and a pedestal near 100 ADC."""
    rng = np.random.default_rng(seed)
    sim_pe = rng.uniform(5.0, 50.0, (events, pixels))
    native_pe = sim_pe * pe_scale
    shape = (events, 2, pixels, samples)
    sim_samples = rng.normal(100.0, 2.0, shape)
    native_samples = sim_samples.copy()
    sim_samples[..., 5:15] += 10.0 * sim_pe[:, None, :, None]
    native_samples[..., 5:15] += 10.0 * native_pe[:, None, :, None]
    return {
        "numbers": np.arange(events),
        "sim_samples": sim_samples,
        "native_samples": native_samples,
        "sim_pe": sim_pe,
        "native_pe": native_pe,
        "sim_triggered": np.ones(events, dtype=bool),
        "native_triggered": np.ones(events, dtype=bool),
        "native_events": events,
        "sim_events": events,
        "native_only_triggered": [],
        "sim_only": [],
    }


def _parser_args(*extra):
    parser = cc.base_parser("test")
    return parser.parse_args(
        [
            "--telescope",
            "LSTN-01",
            "--site",
            "North",
            "--config",
            "/nonexistent/CTAO.cfg",
            "--focal-length",
            "28",
            "--candidate-binary",
            "sim_telarray",
            *extra,
        ]
    )


# --------------------------------------------------------------------------------------------
# Camera metric functions
# --------------------------------------------------------------------------------------------


def test_paired_fraction_difference_counts_candidate_minus_reference():
    reference = [True, True, False, False, True, False]
    candidate = [True, False, True, False, True, False]
    diff, se = gates.paired_flag_difference(reference, candidate)
    # candidate-only 1, reference-only 1 -> difference 0
    assert diff == pytest.approx(0.0)
    assert se == pytest.approx(np.sqrt(2.0) / 6.0)


def test_paired_fraction_difference_identical_is_zero():
    flags = [True, False, True, True]
    assert gates.paired_flag_difference(flags, flags) == (0.0, 0.0)


def test_paired_fraction_difference_needs_two_events():
    with pytest.raises(ValueError):
        gates.paired_flag_difference([True], [False])


def test_jackknife_se_of_mean_equals_sample_standard_error():
    values = np.array([1.0, 3.0, 2.0, 8.0, 5.0, 4.0])
    se = cc.jackknife_se(len(values), lambda idx: values[idx].mean())
    assert se == pytest.approx(values.std(ddof=1) / np.sqrt(len(values)))


def test_jackknife_se_needs_two_events():
    with pytest.raises(ValueError):
        cc.jackknife_se(1, lambda idx: 0.0)


def test_flasher_metrics_write_signed_bias_with_cluster_se():
    aligned = _aligned(pe_scale=1.02)
    metrics = camera_flasher.flasher_metrics(aligned, slice(0, 5), slice(5, 15))
    assert metrics["pe_bias"] == pytest.approx(0.02, abs=1e-9)
    assert metrics["pe_bias_n"] == 12
    assert np.isfinite(metrics["pe_bias_se"])
    assert metrics["charge_bias"] > 0.0  # charge scales with the same pe factor
    assert np.isfinite(metrics["charge_bias_se"])


def test_pedestal_metrics_write_gate_quantities_for_each_tag():
    aligned = _aligned()
    aligned["native_samples"] = (
        aligned["native_samples"] + 0.7
    )  # pedestal offset, same pulses
    metrics = camera_pedestal.pedestal_metrics(aligned, slice(0, 5), "off")
    assert metrics["pedestal_off_mean_diff_adc"] == pytest.approx(0.7)
    assert metrics["pedestal_off_mean_diff_adc_se"] == pytest.approx(0.0, abs=1e-9)
    assert metrics["pedestal_off_rms_ratio_minus_one"] == pytest.approx(0.0, abs=1e-9)
    assert np.isfinite(metrics["pedestal_off_rms_ratio_minus_one_se"])


def test_sim_photon_frame_times_adds_local_trigger_and_offset():
    log = (
        "trigger (local) time= 10.0 ns nominal_delay time_offset= 0.5"
        + "\n"
        + "trigger (local) time= -2.0 nominal_delay time_offset= 1.5"
    )
    assert cc.sim_photon_frame_times(log) == pytest.approx([10.5, -0.5])
    assert camera_timing.sim_photon_frame_times is cc.sim_photon_frame_times


def test_sim_photon_frame_times_rejects_unpaired_lines():
    with pytest.raises(RuntimeError):
        cc.sim_photon_frame_times("trigger (local) time= 1.0\n")


def test_injection_scale_native_scales_photoelectrons_and_samples(tmp_path):
    src = tmp_path / "native.npz"
    np.savez(
        src,
        event=np.array([1, 2]),
        pe_pixel=np.array([[2.0, 4.0], [6.0, 8.0]]),
        samples=np.ones((2, 1, 2, 3)),
        triggered=np.array([True, True]),
    )
    out = cc.injection_scale_native(src, 0.5, tmp_path / "scaled.npz")
    data = cc.read_camera_npz(out)
    assert data["pe_pixel"].tolist() == [[1.0, 2.0], [3.0, 4.0]]
    assert np.allclose(data["samples"], 0.5)
    assert data["event"].tolist() == [1, 2]


def test_base_parser_variant_flags_default_off():
    args = _parser_args()
    assert args.null_reference is False
    assert args.inject_scale == pytest.approx(1.0)
    assert args.inject_time_shift_ns == pytest.approx(0.0)


def test_base_parser_variant_flags_parse_and_reach_setup(tmp_path):
    config = tmp_path / "CTAO.cfg"
    config.write_text("", encoding="utf-8")
    args = _parser_args(
        "--null-reference", "--inject-scale", "0.98", "--inject-time-shift-ns", "0.3"
    )
    args.config = config
    args.models_root = tmp_path
    setup = cc.setup_from_args(args)
    assert setup.null_reference is True
    assert setup.inject_scale == pytest.approx(0.98)
    assert setup.inject_time_shift_ns == pytest.approx(0.3)
    details = cc.collect_details(setup)
    assert details["null_reference"] is True
    assert "injection" in details


MARGIN = 0.02


def _trigger_point(photons, diff, se, events=200):
    return {
        "photons_per_led": photons,
        "events": events,
        "unexpected_reference_events": 0,
        "fraction_diff": diff,
        "fraction_diff_se": se,
    }


def test_trigger_turnon_worst_point_is_the_failing_point_over_underpowered():
    # 8 photons is underpowered (se > margin / 4); 6 photons is FAIL and is the worst.
    points = [
        _trigger_point(4, 0.01, 0.01),
        _trigger_point(8, -0.05, 0.02),
        _trigger_point(6, 0.03, 0.005),
    ]
    metrics = camera_trigger.turnon_metrics(points, MARGIN)
    assert metrics["trigger_fraction_diff_worst"] == pytest.approx(0.03)
    assert metrics["trigger_fraction_diff_worst_se"] == pytest.approx(0.005)
    assert metrics["turnon_unexpected_reference_events"] == 0
    assert "turnon_points_outside_z_limit" not in metrics


def test_trigger_turnon_worst_point_has_worst_verdict_and_events_cover_every_point():
    # The point at 8 photons passes; the one at 4 is underpowered (large se) and is the worst.
    metrics = camera_trigger.turnon_metrics(
        [_trigger_point(8, 0.0, 0.001), _trigger_point(4, 0.01, 0.03)], MARGIN
    )
    assert metrics["trigger_fraction_diff_worst"] == pytest.approx(0.01)
    # sigma_event = 0.03 * sqrt(200); events = (4 * sigma_event / 0.02)^2
    assert metrics["trigger_fraction_events_required"] in (7200, 7201)


def test_trigger_turnon_a_failing_point_is_not_hidden_by_an_underpowered_one():
    metrics = camera_trigger.turnon_metrics(
        [_trigger_point(8, 0.04, 0.001), _trigger_point(4, 0.01, 0.03)], MARGIN
    )
    assert metrics["trigger_fraction_diff_worst"] == pytest.approx(0.04)


def test_trigger_case_events_cover_the_assumed_discordance():
    raw = json.loads(
        (Path(__file__).parents[1] / "cases/camera/trigger-8.0.0.json").read_text()
    )
    events = int(next(row["events"] for row in raw["matrix"] if "8.0.0" in row["id"]))
    # At most 5 % discordant events per intensity: sigma_event = sqrt(0.05).
    assert events >= gates.required_events(math.sqrt(0.05), MARGIN)


def test_telescope_index_uses_the_file_telescope_list():
    assert cc.telescope_index([3, 5, 7], 5) == 1
    assert cc.telescope_index(None, 1) == 0
    with pytest.raises(ValueError):
        cc.telescope_index([3, 5], 4)


def test_trigger_turnon_metrics_without_fraction_keys_has_no_worst_entry():
    metrics = camera_trigger.turnon_metrics(
        [{"unexpected_reference_events": 0}], MARGIN
    )
    assert "trigger_fraction_diff_worst" not in metrics
    assert metrics["turnon_unexpected_reference_events"] == 0


# --------------------------------------------------------------------------------------------
# Chain (optics) gate quantities
# --------------------------------------------------------------------------------------------


def _camera_event(pe, times, n_pe=None):
    return {
        "photoelectrons": {
            0: {
                "photoelectrons": np.asarray(pe, dtype=float),
                "n_pe": float(np.sum(pe)) if n_pe is None else n_pe,
                "time": np.asarray(times, dtype=float),
            }
        }
    }


def test_inject_candidate_scales_pe_and_shifts_times():
    events = {"1": _camera_event([2.0, 4.0], [10.0, 12.0])}
    chain_optics.inject_candidate(events, 0.5, 0.3)
    data = events["1"]["photoelectrons"][0]
    assert data["photoelectrons"].tolist() == [1.0, 2.0]
    assert data["n_pe"] == pytest.approx(3.0)
    assert data["time"].tolist() == pytest.approx([10.3, 12.3])


def test_gate_quantities_chain_pe_time_chi2_and_trigger_worst():
    a = {
        str(i): _camera_event([5.0, 5.0, 10.0], [10.0, 11.0, 12.0]) for i in range(1, 4)
    }
    b = {
        str(i): _camera_event([5.5, 5.5, 11.0], [10.2, 11.2, 12.2]) for i in range(1, 4)
    }
    comparison = {
        "photoelectron_relative_bias": 0.1,
        "photoelectron_relative_bias_se": 0.01,
    }
    triggers = {
        1: {"difference": 0.01, "se": 0.004, "n": 3},
        2: {"difference": -0.05, "se": 0.02, "n": 3},
    }
    out = chain_optics.gate_quantities(a, b, comparison, triggers)
    assert out["chain_pe_bias"] == 0.1
    assert out["chain_pe_bias_se"] == 0.01
    assert out["chain_time_bias_ns"] == pytest.approx(0.2)
    assert out["chain_time_bias_ns_se"] == pytest.approx(0.0, abs=1e-12)
    assert out["chain_time_bias_ns_n"] == 3
    assert out["chain_image_chi2"] > 0.0
    assert np.isfinite(out["chain_image_chi2_se"])
    assert out["chain_trigger_prob_diff_worst"] == pytest.approx(-0.05)
    assert out["chain_trigger_prob_diff_worst_se"] == pytest.approx(0.02)


def test_per_event_pairs_ignores_events_without_both_sides():
    a = {"1": _camera_event([1.0, 2.0], [1.0, 1.0]), "2": {"photoelectrons": {}}}
    b = {"1": _camera_event([1.0, 2.0], [2.0, 2.0]), "2": {"photoelectrons": {}}}
    rows = chain_optics.per_event_pairs(a, b)
    assert rows["times"] == pytest.approx([1.0])
    assert len(rows["chi2"]) == 1


# --------------------------------------------------------------------------------------------
# Optics gate quantities (worst offset)
# --------------------------------------------------------------------------------------------


def test_optics_gate_quantities_pick_worst_by_verdict():
    rows = [
        {
            "psf_cm": {"delta": 0.01, "rel_se": 0.0},
            "eff_area": None,
            "eff_flen": {"delta": 0.0002, "rel_se": 0.0001},
        },
        {
            "psf_cm": {"delta": -0.015, "rel_se": 0.0},
            "eff_area": {"delta": 0.003, "rel_se": 0.0},
            "eff_flen": {"delta": -0.0004, "rel_se": 0.00005},
        },
    ]
    out = optics.gate_quantities(
        rows, {"psf_cm": 0.02, "eff_area": 0.02, "eff_flen": 0.0005}
    )
    # Both PSF rows pass; the tie is broken by |delta| / margin: 0.015/0.02 > 0.01/0.02.
    assert out["psf_d80_rel_worst"] == pytest.approx(-0.015)
    assert out["eff_area_rel_worst"] == pytest.approx(0.003)
    # eff_flen: -0.0004 +- 0.00005 reaches the margin (FAIL); 0.0002 +- 0.0001 does not.
    assert out["eff_flen_rel_worst"] == pytest.approx(-0.0004)
    assert out["eff_flen_rel_worst_se"] == pytest.approx(0.00005)
    # psf and area have no uncertainty: no _se key is written.
    assert "psf_d80_rel_worst_se" not in out
    assert "eff_area_rel_worst_se" not in out


# --------------------------------------------------------------------------------------------
# Light-source adapter (muon, night sky)
# --------------------------------------------------------------------------------------------


def test_source_variant_arguments_parse_and_default_off():
    parser = argparse.ArgumentParser()
    source_comparison.variant_arguments(parser)
    default = parser.parse_args([])
    assert default.null_reference is False
    assert default.inject_scale == pytest.approx(1.0)
    flagged = parser.parse_args(
        ["--null-reference", "--inject-scale", "0.98", "--inject-time-shift-ns", "0.1"]
    )
    assert flagged.null_reference is True
    assert flagged.inject_scale == pytest.approx(0.98)
    assert flagged.inject_time_shift_ns == pytest.approx(0.1)


def test_injected_photons_scales_weights_and_shifts_times():
    data = {
        "w": np.array([1.0, 2.0]),
        "t": np.array([5.0, 6.0]),
        "x": np.array([0.0, 0.0]),
    }
    variant = SimpleNamespace(inject_scale=0.98, inject_time_shift_ns=0.3)
    out = source_comparison.injected_photons(data, variant)
    assert out["w"] == pytest.approx([0.98, 1.96])
    assert out["t"] == pytest.approx([5.3, 6.3])
    assert out is not data
    untouched = source_comparison.injected_photons(data, source_comparison.NO_VARIANT)
    assert untouched is data


def test_muon_null_reference_is_a_clear_error(tmp_path):
    variant = SimpleNamespace(
        null_reference=True, inject_scale=1.0, inject_time_shift_ns=0.0
    )
    with pytest.raises(RuntimeError, match="fake-muon has no seed option"):
        source_comparison.muon_track(tmp_path, variant)


def test_source_main_rejects_variant_flags_for_laser_and_unknown_cases():
    with pytest.raises(ValueError, match="no variant flags"):
        source_comparison.main("laser-beam", ["--null-reference"])
    with pytest.raises(ValueError, match="unknown source case"):
        source_comparison.main("not-a-case", [])


# --------------------------------------------------------------------------------------------
# Shower adapter flags
# --------------------------------------------------------------------------------------------


def test_shower_parse_args_variant_flags(tmp_path):
    base = [
        "--corsika",
        str(tmp_path / "x.iact"),
        "--sim-config",
        str(tmp_path / "CTAO.cfg"),
        "--array-config",
        str(tmp_path / "array.json"),
        "--candidate-binary",
        "sim_telarray",
    ]
    args = camera_shower.parse_args(base)
    assert args.null_reference is False and args.inject_scale == pytest.approx(1.0)
    args = camera_shower.parse_args([*base, "--inject-scale", "0.98"])
    assert args.inject_scale == pytest.approx(0.98)


def test_shower_null_reference_is_a_blocked_run(tmp_path):
    args = camera_shower.parse_args(
        [
            "--corsika",
            str(tmp_path / "x.iact"),
            "--sim-config",
            str(tmp_path / "CTAO.cfg"),
            "--array-config",
            str(tmp_path / "array.json"),
            "--candidate-binary",
            "sim_telarray",
            "--null-reference",
        ]
    )
    with pytest.raises(RuntimeError, match="null test not implemented"):
        camera_shower.run_chain(args, tmp_path, {})


# --------------------------------------------------------------------------------------------
# Case files (model 8.0.0 copies)
# --------------------------------------------------------------------------------------------


def _new_cases():
    """Model-8.0.0 cases of the retrofit (templates expanded), keyed by case id."""
    paths = []
    for directory in NEW_CASE_DIRS:
        paths += sorted((ROOT / "cases" / directory).glob("*-8.0.0.json"))
    cases = (case for path in paths for case in load_case_file(path))
    # Templates of a retrofit group also carry the 7.0.0 regression rows (id ends -7.0.0).
    return {case["id"]: case for case in cases if not case["id"].endswith("-7.0.0")}


NEW_CASES = _new_cases()
REGRESSION_ROWS = {
    case["id"]: case
    for directory in NEW_CASE_DIRS
    for path in sorted((ROOT / "cases" / directory).glob("*-8.0.0.json"))
    for case in load_case_file(path)
    if case["id"].endswith("-7.0.0")
}


def test_new_cases_exist_for_each_retrofit_group():
    for case_id in (
        "camera.flasher-lstn01-8.0.0",
        "camera.flasher-lstn02-8.0.0",
        "camera.pedestal-nsb-lstn01-8.0.0",
        "camera.timing-lstn02-8.0.0",
        "camera.trigger-lsts01-8.0.0",
        "camera.flasher-ssts01-8.0.0",
        "camera.pedestal-nsb-ssts01-8.0.0",
        "camera.timing-ssts01-8.0.0",
        "camera.trigger-ssts01-8.0.0",
    ):
        assert case_id in NEW_CASES


@pytest.mark.parametrize("case_id", sorted(NEW_CASES))
def test_new_case_is_model_8_0_0(case_id):
    assert "8.0.0" in case_id


def _equivalence_metrics(case):
    for check in case["metrics"]:
        if "equivalence" in check:
            yield check["metric"], check["equivalence"]["se_metric"]


def _module_source(name, seen):
    """Source of an adapter module plus the adapter modules it imports (recursively)."""
    if name in seen or not (ADAPTERS / f"{name}.py").is_file():
        return ""
    seen.add(name)
    text = (ADAPTERS / f"{name}.py").read_text(encoding="utf-8")
    imported = re.findall(r"from obdeect_validation\.adapters import ([\w, ]+)", text)
    imported += re.findall(r"obdeect_validation\.adapters\.(\w+)", text)
    for group in imported:
        for module in re.split(r"[,\s]+", group.strip()):
            if module and module != "as":
                text += _module_source(module, seen)
    return text


def _adapter_sources(case):
    text, seen = "", set()
    for command in case["commands"]:
        for arg in command["argv"]:
            match = re.search(r"obdeect_validation\.adapters\.(\w+)", arg)
            if match:
                text += _module_source(match.group(1), seen)
                if match.group(1).startswith("camera_"):
                    text += _module_source("camera_common", seen)
    return text


def _produced(name, source):
    """A metric name is produced when it is written literally, or via the templated pedestal tag,
    or (optics) as the <name>_worst / <name>_worst_se keys built from GATE_NAMES."""
    if name in source:
        return True
    templated = re.sub(r"^(pedestal_)(off|nsb\d*)_", r"\1{tag}_", name)
    if templated != name and templated in source:
        return True
    base = re.sub(r"_worst(_se)?$", "", name)
    return bool(base != name and base in source)


@pytest.mark.parametrize(
    "case_id",
    [
        case_id
        for case_id in sorted(NEW_CASES)
        if any(True for _ in _equivalence_metrics(NEW_CASES[case_id]))
        and case_id.split(".", 1)[1].startswith(
            ("flasher", "pedestal", "timing", "trigger", "optics", "lst", "sst", "mst")
        )
        or case_id.startswith(("chain.", "sst.dbg"))
    ],
)
def test_equivalence_metrics_are_produced_by_the_adapter(case_id):
    case = NEW_CASES[case_id]
    source = _adapter_sources(case)
    checks = list(_equivalence_metrics(case))
    assert checks, f"{case_id} has no equivalence check"
    for metric, se_metric in checks:
        assert _produced(metric, source), f"{case_id}: {metric} not produced"
        assert _produced(se_metric, source), f"{case_id}: {se_metric} not produced"


def test_camera_variants_name_the_adapter_command():
    case = NEW_CASES["camera.timing-lstn01-8.0.0"]
    command = next(
        c["name"] for c in case["commands"] if "camera_timing" in " ".join(c["argv"])
    )
    assert case["variants"]["null"]["append_argv"] == {command: ["--null-reference"]}
    assert case["variants"]["injection"]["append_argv"] == {
        command: ["--inject-time-shift-ns", "0.3"]
    }
    assert case["variants"]["injection"]["expect"] == "FAIL"


def test_7_0_0_regression_rows_use_model_7_0_0():
    for case_id in ("flasher", "pedestal-nsb", "timing", "trigger"):
        case = REGRESSION_ROWS[f"camera.{case_id}-lstn01-7.0.0"]
        text = json.dumps(case["commands"])
        assert "7.0.0" in text
        assert "8.0.0" not in text


def test_led_bunch_size_keeps_rows_below_limit():
    from obdeect_validation.adapters import camera_common as cc

    assert cc.led_bunch_size(10, 1855, 500) == 1
    size = cc.led_bunch_size(5000, 1855, 500)
    assert size > 1
    assert 5000 * 1855 * 500 / size <= cc.MAX_LED_ROWS
    with pytest.raises(ValueError, match="reduce the events"):
        cc.led_bunch_size(10**6, 2048, 10**4)


def test_sim_photon_frame_times_survives_a_warning_inside_a_line():
    log = (
        "Telescope 1: time_oRequested raw data of 40 bins starting at 35 extends beyond "
        "available 75 bins.\n"
        "ffset= -4.00 ns, nominal_delay=  0.00 ns\n"
        "    trigger (local) time=42.00 ns\n"
    )
    assert cc.sim_photon_frame_times(log) == pytest.approx([38.0])
