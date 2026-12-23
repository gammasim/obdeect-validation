"""Chunked camera pedestal and timing runs: pooled per-event data, merge of chunks, chunk jobs.

Synthetic aligned events only (no simulation). A merge of two chunks must equal one run on the
same events for means, standard errors, RMS ratios and counts.
"""

import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation import runner
from obdeect_validation.adapters import camera_chunks as chunks
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_pedestal as pedestal

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "make_case_jobs", ROOT / "containers" / "htcondor" / "make_case_jobs.py"
)
make_case_jobs = importlib.util.module_from_spec(_spec)
sys.modules["make_case_jobs"] = make_case_jobs
_spec.loader.exec_module(make_case_jobs)

PED = slice(0, 5)


def _aligned(seed: int, events: int, pixels: int = 6, samples: int = 10, offset=0.0):
    """Aligned events with a pedestal (gain 0, samples before the pulse) and a sim/native pair."""
    rng = np.random.default_rng(seed)
    base = 200.0 + rng.normal(0.0, 3.0, size=(events, 2, pixels, samples))
    sim = base.copy()
    native = base + offset + rng.normal(0.0, 0.2, size=base.shape) * (1 + offset)
    return {
        "sim_samples": sim,
        "native_samples": native,
        "native_only_triggered": [1] * (seed % 3),
        "sim_only": [2] * (seed % 2),
    }


def _slice_aligned(aligned: dict, idx) -> dict:
    return {
        "sim_samples": aligned["sim_samples"][idx],
        "native_samples": aligned["native_samples"][idx],
        "native_only_triggered": aligned["native_only_triggered"],
        "sim_only": aligned["sim_only"],
    }


def _pedestal_run(aligned: dict, tags=("off", "nsb")) -> dict:
    data: dict = {}
    for tag in tags:
        data.update(chunks.pedestal_event_data(aligned, PED, tag))
    return data


def test_pedestal_pooled_metrics_match_direct_formulas_on_one_run():
    aligned = _aligned(1, events=12, offset=0.7)
    metrics = chunks.pedestal_metrics_from_data(
        chunks.pedestal_event_data(aligned, PED, "off"), "off"
    )
    sim = cc.pedestal_summary(aligned["sim_samples"], PED)
    native = cc.pedestal_summary(aligned["native_samples"], PED)
    mean_diff, _, mean_se = cc.paired_difference(
        sim["per_event_mean_adc"], native["per_event_mean_adc"]
    )
    assert metrics["pedestal_off_mean_diff_adc"] == pytest.approx(mean_diff, abs=1e-12)
    assert metrics["pedestal_off_mean_diff_adc_se"] == pytest.approx(mean_se, abs=1e-12)
    assert metrics["pedestal_off_mean_sim_adc"] == pytest.approx(sim["mean_adc"])
    assert metrics["pedestal_off_rms_native_adc"] == pytest.approx(
        native["rms_adc_median"], rel=1e-9
    )
    assert metrics["pedestal_off_rms_sim_adc"] == pytest.approx(
        sim["rms_adc_median"], rel=1e-9
    )
    rms_ratio = native["rms_adc_median"] / sim["rms_adc_median"] - 1.0
    assert metrics["pedestal_off_rms_ratio_minus_one"] == pytest.approx(
        rms_ratio, rel=1e-9
    )
    n = 12

    def ratio(idx):
        s = cc.pedestal_summary(aligned["sim_samples"][idx], PED)
        m = cc.pedestal_summary(aligned["native_samples"][idx], PED)
        return m["rms_adc_median"] / s["rms_adc_median"] - 1.0

    assert metrics["pedestal_off_rms_ratio_minus_one_se"] == pytest.approx(
        cc.jackknife_se(n, ratio), rel=1e-8
    )


def test_pedestal_merge_of_two_chunks_equals_single_run_on_same_events():
    first = _aligned(3, events=9, offset=0.4)
    second = _aligned(4, events=7, offset=0.4)
    combined = {
        "sim_samples": np.concatenate([first["sim_samples"], second["sim_samples"]]),
        "native_samples": np.concatenate(
            [first["native_samples"], second["native_samples"]]
        ),
        "native_only_triggered": first["native_only_triggered"]
        + second["native_only_triggered"],
        "sim_only": first["sim_only"] + second["sim_only"],
    }
    single = chunks.pooled_metrics(
        "pedestal", _pedestal_run(combined, tags=("off", "nsb"))
    )
    merged = chunks.pooled_metrics(
        "pedestal",
        chunks.merge_data([_pedestal_run(first), _pedestal_run(second)]),
    )
    assert merged.keys() == single.keys()
    for key in single:
        assert merged[key] == pytest.approx(single[key], rel=1e-12, abs=1e-12), key
    expected_delta = (
        len(first["native_only_triggered"])
        + len(first["sim_only"])
        + len(second["native_only_triggered"])
        + len(second["sim_only"])
    )
    assert merged["pedestal_off_event_count_delta"] == expected_delta


def test_pedestal_merge_pools_rms_not_averages_chunk_rms():
    # Chunks with different spreads: the pooled RMS is not the mean of the chunk RMS values.
    quiet = _aligned(5, events=10)
    noisy = _aligned(6, events=10)
    noisy["native_samples"] = noisy["native_samples"] + np.random.default_rng(9).normal(
        0.0, 4.0, size=noisy["native_samples"].shape
    )
    a = chunks.pedestal_metrics_from_data(
        chunks.pedestal_event_data(quiet, PED, "off"), "off"
    )
    b = chunks.pedestal_metrics_from_data(
        chunks.pedestal_event_data(noisy, PED, "off"), "off"
    )
    merged = chunks.pooled_metrics(
        "pedestal",
        chunks.merge_data(
            [
                chunks.pedestal_event_data(quiet, PED, "off"),
                chunks.pedestal_event_data(noisy, PED, "off"),
            ]
        ),
    )
    assert merged["pedestal_off_rms_native_adc"] != pytest.approx(
        0.5 * (a["pedestal_off_rms_native_adc"] + b["pedestal_off_rms_native_adc"])
    )
    assert merged["pedestal_off_rms_native_adc"] > a["pedestal_off_rms_native_adc"]


def test_timing_merge_of_two_chunks_equals_single_run():
    rng = np.random.default_rng(7)
    sim1, sim2 = rng.normal(10, 1, 30), rng.normal(10, 1, 22)
    nat1 = sim1 + 0.05 + rng.normal(0, 0.1, 30)
    nat2 = sim2 + 0.05 + rng.normal(0, 0.1, 22)
    single = chunks.pooled_metrics(
        "timing",
        chunks.timing_event_data(
            np.concatenate([sim1, sim2]), np.concatenate([nat1, nat2]), 3
        ),
    )
    merged = chunks.pooled_metrics(
        "timing",
        chunks.merge_data(
            [
                chunks.timing_event_data(sim1, nat1, 1),
                chunks.timing_event_data(sim2, nat2, 2),
            ]
        ),
    )
    assert merged.keys() == single.keys()
    for key in single:
        assert merged[key] == pytest.approx(single[key], rel=1e-12, abs=1e-12), key
    assert merged["trigger_time_diff_ns_n"] == 52
    assert merged["trigger_time_count_delta"] == 3
    expected_mean, _, expected_se = cc.paired_difference(
        np.concatenate([sim1, sim2]), np.concatenate([nat1, nat2])
    )
    assert merged["trigger_time_diff_ns"] == pytest.approx(expected_mean)
    assert merged["trigger_time_diff_ns_se"] == pytest.approx(expected_se)


def test_timing_metrics_from_data_needs_two_events():
    with pytest.raises(RuntimeError):
        chunks.timing_metrics_from_data(chunks.timing_event_data([1.0], [1.1], 0))


def test_adapter_timing_metrics_match_pooled_formula():
    data = chunks.timing_event_data([1.0, 2.0, 3.5], [1.2, 2.1, 3.4], 0)
    metrics = chunks.timing_metrics_from_data(data)
    assert metrics["trigger_time_diff_ns"] == pytest.approx(
        cc.paired_difference(data["sim"], data["native"])[0]
    )
    assert metrics["trigger_time_matched_events"] == 3


def test_adapter_pedestal_metrics_are_the_pooled_formulas():
    aligned = _aligned(2, events=6)
    assert pedestal.pedestal_metrics(aligned, PED, "nsb") == (
        chunks.pedestal_metrics_from_data(
            chunks.pedestal_event_data(aligned, PED, "nsb"), "nsb"
        )
    )


def test_merge_rejects_mismatched_chunks():
    a = chunks.pedestal_event_data(_aligned(1, 4), PED, "off")
    b = chunks.pedestal_event_data(_aligned(2, 4), slice(0, 4), "off")
    with pytest.raises(ValueError, match="pedestal samples"):
        chunks.merge_data([a, b])
    with pytest.raises(ValueError):
        chunks.merge_data([a, {"other": np.array(1)}])
    with pytest.raises(ValueError):
        chunks.merge_data([])


def test_chunk_data_round_trip(tmp_path):
    data = chunks.timing_event_data([1.0, 2.0], [1.5, 2.5], 4)
    chunks.save_chunk_data(tmp_path, data)
    loaded = chunks.load_chunk_data(tmp_path)
    assert set(loaded) == set(data)
    assert loaded["count_delta"] == 4
    with pytest.raises(RuntimeError):
        chunks.load_chunk_data(tmp_path / "missing")


def test_merge_main_writes_metrics_from_chunk_directories(tmp_path, monkeypatch):
    dirs = []
    for k, data in enumerate(
        [
            chunks.timing_event_data([1.0, 2.0, 3.0], [1.1, 2.2, 2.9], 0),
            chunks.timing_event_data([4.0, 5.0], [4.2, 5.3], 1),
        ]
    ):
        d = tmp_path / f"c{k}"
        d.mkdir()
        chunks.save_chunk_data(d, data)
        (d / "metrics.json").write_text(
            json.dumps({"candidate_pipeline_complete": 1}), encoding="utf-8"
        )
        dirs.append(d)
    out = tmp_path / "merged"
    out.mkdir()
    monkeypatch.chdir(out)
    assert chunks.main(["--kind", "timing", "--chunks", *map(str, dirs)]) == 0
    metrics = json.loads((out / "metrics.json").read_text())
    assert metrics["candidate_pipeline_complete"] == 1
    assert metrics["trigger_time_diff_ns_n"] == 5
    assert metrics["trigger_time_count_delta"] == 1
    details = json.loads((out / "details.json").read_text())
    assert details["chunk_events"] == [3, 2]


def test_merge_main_refuses_incomplete_chunk(tmp_path, monkeypatch):
    d = tmp_path / "c0"
    d.mkdir()
    chunks.save_chunk_data(d, chunks.timing_event_data([1.0, 2.0], [1.0, 2.0], 0))
    (d / "metrics.json").write_text(
        json.dumps({"candidate_pipeline_complete": 0}), encoding="utf-8"
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit):
        chunks.main(["--kind", "timing", "--chunks", str(d)])


# --------------------------------------------------------------------------------------------
# Case definitions and chunk jobs
# --------------------------------------------------------------------------------------------


def _timing_case(events: str = "200", chunks_spec=None):
    case = {
        "id": "camera.timing-x-8.0.0",
        "name": "timing test",
        "requires": ["obdeect"],
        "timeout": 8100,
        "commands": [
            {"name": "generate", "argv": ["simtools-generate-array-config"]},
            {
                "name": "camera-timing",
                "argv": [
                    "{python}",
                    "-m",
                    "obdeect_validation.adapters.camera_timing",
                    "--events",
                    events,
                    "--candidate-binary",
                    "/opt/mode3/sim_telarray",
                ],
                "timeout": 7200,
            },
        ],
        "metrics": [
            {"metric": "candidate_pipeline_complete", "expected": 1, "atol": 0},
            {
                "metric": "trigger_time_diff_ns",
                "equivalence": {"margin": 0.1, "se_metric": "trigger_time_diff_ns_se"},
            },
        ],
        "variants": {
            "null": {"append_argv": {"camera-timing": ["--null-reference"]}},
            "injection": {
                "append_argv": {"camera-timing": ["--inject-time-shift-ns", "0.3"]},
                "expect": "FAIL",
            },
        },
    }
    if chunks_spec is not None:
        case["chunks"] = chunks_spec
    return case


def test_expand_chunks_without_definition_is_identity():
    case = _timing_case()
    chunk_cases, merge = make_case_jobs.expand_chunks(case)
    assert chunk_cases == [case]
    assert merge is None


def test_expand_chunks_writes_chunk_cases_and_merge_case():
    case = _timing_case(chunks_spec={"count": 3, "events": 404})
    chunk_cases, merge = make_case_jobs.expand_chunks(case)
    assert [c["id"] for c in chunk_cases] == [
        "camera.timing-x-8.0.0-c0",
        "camera.timing-x-8.0.0-c1",
        "camera.timing-x-8.0.0-c2",
    ]
    for k, chunk in enumerate(chunk_cases):
        argv = chunk["commands"][1]["argv"]
        assert argv[argv.index("--events") + 1] == "404"
        assert argv[argv.index("--seed") + 1] == str(1 + chunks.SEED_STEP * k)
        assert "chunks" not in chunk
        runner.validate_case(chunk)  # still a valid case
    # the case itself is not changed
    assert (
        case["commands"][1]["argv"][case["commands"][1]["argv"].index("--events") + 1]
        == "200"
    )
    assert merge["id"] == "camera.timing-x-8.0.0"
    argv = merge["commands"][0]["argv"]
    assert argv[argv.index("--kind") + 1] == "timing"
    assert argv[argv.index("--chunks") + 1 :] == [
        "/chunks/camera.timing-x-8.0.0-c0/camera.timing-x-8.0.0-c0",
        "/chunks/camera.timing-x-8.0.0-c1/camera.timing-x-8.0.0-c1",
        "/chunks/camera.timing-x-8.0.0-c2/camera.timing-x-8.0.0-c2",
    ]
    assert merge["metrics"] == case["metrics"]
    assert set(merge["variants"]) == {"null", "injection"}
    assert merge["variants"]["injection"]["expect"] == "FAIL"
    runner.validate_case(merge)


def test_expand_chunks_rejects_case_without_chunkable_adapter():
    case = _timing_case(chunks_spec={"count": 2, "events": 10})
    case["commands"][1]["argv"][2] = "obdeect_validation.adapters.other"
    with pytest.raises(SystemExit):
        make_case_jobs.expand_chunks(case)


def test_chunk_definition_is_validated_and_kept_on_matrix_rows(tmp_path):
    template = _timing_case(events="200")
    template["id"] = "camera.timing-{{tag}}-8.0.0"
    template_file = {
        "template": template,
        "matrix": [{"tag": "a"}, {"tag": "b", "chunks": {"count": 10, "events": 404}}],
    }
    path = tmp_path / "t.json"
    path.write_text(json.dumps(template_file))
    cases = runner.load_case_file(path)
    assert "chunks" not in cases[0]
    assert cases[1]["chunks"] == {"count": 10, "events": 404}
    bad = json.loads(json.dumps(template_file))
    bad["matrix"][1]["chunks"] = {"count": 1, "events": 404}
    path.write_text(json.dumps(bad))
    with pytest.raises(runner.ConfigError):
        runner.load_case_file(path)


def test_chunk_data_survives_intermediate_cleanup(tmp_path):
    chunks.save_chunk_data(tmp_path, {"x": np.zeros(2_000_000)})
    removed = runner.remove_intermediate(tmp_path)
    assert removed["files"] == []
    assert (tmp_path / chunks.CHUNK_DATA).is_file()


def test_bias_curve_case_is_10_chunks_merged_by_trigger_bias_merge():
    """lst.trg.bias-curve-lstn01: 20000 events as 10 chunks of 2000, merged by trigger_bias_merge."""
    case = runner.load_case_file(ROOT / "cases" / "lst" / "trg-bias-curve-lstn01.json")[
        0
    ]
    chunk_cases, merge = make_case_jobs.expand_chunks(case)
    assert len(chunk_cases) == 10
    seeds = []
    for chunk in chunk_cases:
        runner.validate_case(chunk)
        argv = chunk["commands"][-1]["argv"]
        assert argv[argv.index("--events") + 1] == "2000"
        seeds.append(int(argv[argv.index("--seed") + 1]))
    assert len(set(seeds)) == 10
    argv = merge["commands"][0]["argv"]
    assert (
        argv[argv.index("-m") + 1] == "obdeect_validation.adapters.trigger_bias_merge"
    )
    assert argv[argv.index("--rate-margin") + 1] == "0.1"
    assert argv[argv.index("--min-rate-hz") + 1] == "100"
    assert merge["metrics"] == case["metrics"]
    runner.validate_case(merge)


def test_reference_seed_follows_the_chunk_seed():
    seeds = [
        cc.simtel_seed(SimpleNamespace(seed=1 + chunks.SEED_STEP * k)) for k in range(3)
    ]
    assert seeds == [cc.SIMTEL_RANDOM_SEED + chunks.SEED_STEP * k for k in range(3)]


def test_chunk_jobs_have_no_metrics_and_merge_keeps_detect():
    case = _timing_case(chunks_spec={"count": 3, "events": 404})
    case["variants"]["injection"]["detect"] = ["trigger_time_diff_ns"]
    chunk_cases, merge = make_case_jobs.expand_chunks(case)
    for chunk in chunk_cases:
        assert chunk["metrics"] == []  # the merge job evaluates the case metrics
        assert chunk["variants"]["injection"] == {
            "append_argv": {"camera-timing": ["--inject-time-shift-ns", "0.3"]},
            "expect": "FAIL",
        }  # no detect: a chunk job has no checks to detect with
        runner.validate_case(chunk)
    assert merge["metrics"] == case["metrics"]
    assert merge["variants"]["injection"]["detect"] == ["trigger_time_diff_ns"]
    assert merge["variants"]["injection"]["append_argv"] == {"chunk-merge": []}
    runner.validate_case(merge)
