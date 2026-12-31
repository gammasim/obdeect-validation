"""Chunked camera runs: per-event data, merge of chunks and chunk jobs.

Synthetic aligned events only (no simulation). For each kind the merge of two chunks must give the
metrics of one run on the concatenated events (means, standard errors, bootstrap, counts).
"""

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation import runner
from obdeect_validation.adapters import camera_chunks as chunks
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_event_data as ced
from obdeect_validation.adapters import camera_pedestal as pedestal

ROOT = Path(__file__).resolve().parents[1]
PED = slice(0, 7)
WIN = slice(0, 40)
PIXELS, GAINS, SAMPLES = 16, 2, 40  # >= 8 pixels: the spectrum test groups pixels mod 8
N_BOOT = 5


def _aligned(rng, events, amp=10.0, offset=0.0, sim_shift=0.0, only=(0, 0)):
    """A synthetic aligned run: samples (events, gains, pixels, samples) and pe (events, pixels)."""

    def samples(pulse):
        s = rng.normal(100.0 + offset, 3.0, size=(events, GAINS, PIXELS, SAMPLES))
        s[..., 10:20] += pulse
        return s

    pe = rng.poisson(8.0, size=(events, PIXELS)).astype(float)
    return {
        "native_samples": samples(amp),
        "sim_samples": samples(amp + sim_shift),
        "native_pe": pe,
        "sim_pe": np.maximum(pe + rng.integers(-1, 2, size=pe.shape), 0.0),
        "native_only_triggered": [1] * only[0],
        "sim_only": [2] * only[1],
        "native_events": events + only[0],
        "sim_events": events + only[1],
    }


def _concat(parts):
    return {
        key: np.concatenate([p[key] for p in parts], axis=0)
        if isinstance(parts[0][key], np.ndarray)
        else sum((p[key] for p in parts[1:]), parts[0][key])
        for key in parts[0]
    }


def _params(**extra):
    return {
        "pedestal": ced.slice_to_list(PED),
        "window": ced.slice_to_list(WIN),
        **extra,
    }


def _assert_merge_equals_single(kind, chunk_data, single_data) -> dict:
    merged = chunks.pooled_metrics(kind, chunks.merge_data(chunk_data))
    single = chunks.pooled_metrics(kind, single_data)
    assert merged == pytest.approx(single, rel=1e-10, abs=1e-12, nan_ok=True)
    return merged


# --------------------------------------------------------------------------------------------
# Pedestal and timing
# --------------------------------------------------------------------------------------------


def _pedestal_run(aligned: dict, tags=("off", "nsb")) -> dict:
    data: dict = {}
    for tag in tags:
        data.update(chunks.pedestal_event_data(aligned, PED, tag))
    return data


def test_pedestal_pooled_metrics_match_direct_formulas_on_one_run():
    aligned = _aligned(np.random.default_rng(1), 12, offset=0.7, sim_shift=0.5)
    metrics = chunks.pedestal_metrics_from_data(
        chunks.pedestal_event_data(aligned, PED, "off"), "off"
    )

    def direct(idx):
        return [
            cc.pedestal_summary(aligned[f"{side}_samples"][idx], PED)
            for side in ("sim", "native")
        ]

    def ratio(idx):
        sim, native = direct(idx)
        return native["rms_adc_median"] / sim["rms_adc_median"] - 1.0

    sim, native = direct(slice(None))
    mean_diff, _, mean_se = cc.paired_difference(
        sim["per_event_mean_adc"], native["per_event_mean_adc"]
    )
    expected = {
        "mean_diff_adc": mean_diff,
        "mean_diff_adc_se": mean_se,
        "mean_sim_adc": sim["mean_adc"],
        "rms_sim_adc": sim["rms_adc_median"],
        "rms_native_adc": native["rms_adc_median"],
        "rms_ratio_minus_one": ratio(slice(None)),
        "rms_ratio_minus_one_se": cc.jackknife_se(12, ratio),
    }
    for key, value in expected.items():
        assert metrics[f"pedestal_off_{key}"] == pytest.approx(value, rel=1e-8), key
    # The pedestal adapter returns these pooled formulas.
    assert pedestal.pedestal_metrics(aligned, PED, "off") == metrics


def test_pedestal_merge_of_two_chunks_equals_single_run_on_same_events():
    rng = np.random.default_rng(3)
    first = _aligned(rng, 9, offset=0.4, only=(0, 1))
    second = _aligned(rng, 7, offset=0.4, only=(1, 0))
    # A much noisier second chunk: the pooled RMS is not the mean of the chunk RMS values.
    second["native_samples"] += rng.normal(0.0, 4.0, second["native_samples"].shape)
    merged = _assert_merge_equals_single(
        "pedestal",
        [_pedestal_run(first), _pedestal_run(second)],
        _pedestal_run(_concat([first, second])),
    )
    assert merged["pedestal_off_event_count_delta"] == 2
    rms = "pedestal_off_rms_native_adc"
    a, b = (
        chunks.pedestal_metrics_from_data(_pedestal_run(x, ("off",)), "off")[rms]
        for x in (first, second)
    )
    assert merged[rms] != pytest.approx(0.5 * (a + b))
    assert merged[rms] > a


def test_timing_merge_of_two_chunks_equals_single_run():
    rng = np.random.default_rng(7)
    sim1, sim2 = rng.normal(10, 1, 30), rng.normal(10, 1, 22)
    nat1 = sim1 + 0.05 + rng.normal(0, 0.1, 30)
    nat2 = sim2 + 0.05 + rng.normal(0, 0.1, 22)
    sim, nat = np.concatenate([sim1, sim2]), np.concatenate([nat1, nat2])
    merged = _assert_merge_equals_single(
        "timing",
        [
            chunks.timing_event_data(sim1, nat1, 1),
            chunks.timing_event_data(sim2, nat2, 2),
        ],
        chunks.timing_event_data(sim, nat, 3),
    )
    assert merged["trigger_time_diff_ns_n"] == 52
    assert merged["trigger_time_matched_events"] == 52
    assert merged["trigger_time_count_delta"] == 3
    mean, _, se = cc.paired_difference(sim, nat)
    assert merged["trigger_time_diff_ns"] == pytest.approx(mean)
    assert merged["trigger_time_diff_ns_se"] == pytest.approx(se)
    with pytest.raises(RuntimeError):
        chunks.timing_metrics_from_data(chunks.timing_event_data([1.0], [1.1], 0))


# --------------------------------------------------------------------------------------------
# Stimulus, flasher and trigger event data
# --------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("kind", "arrays", "extra", "a_options", "b_options"),
    [
        ("single-pe", ced.single_pe_arrays, {"n_boot": N_BOOT}, {}, {}),
        ("pixel-flat", ced.pixel_flat_arrays, {"n_boot": N_BOOT}, {}, {}),
        # unmatched events in both chunks and a shifted reference in the second
        (
            "flasher",
            ced.flasher_arrays,
            {},
            {"only": (2, 1)},
            {"sim_shift": 0.5, "only": (0, 3)},
        ),
    ],
)
def test_aligned_events_merge_equals_single_run(
    kind, arrays, extra, a_options, b_options
):
    rng = np.random.default_rng(11)
    a, b = _aligned(rng, 30, **a_options), _aligned(rng, 40, **b_options)
    a_data, b_data, single = (
        ced.with_params(arrays(x, PED, WIN), _params(**extra))
        for x in (a, b, _concat([a, b]))
    )
    _assert_merge_equals_single(kind, [a_data, b_data], single)


def test_trigger_merge_equals_single_run():
    rng = np.random.default_rng(14)
    params = _params(intensities=[4, 8], margin=0.02)
    # Event numbers unique within the run (the flags are paired per event).
    runs = []
    for numbers in (list(range(1, 31)), list(range(31, 71))):
        trig = rng.random(len(numbers)) < 0.5
        sim = [n for n, t in zip(numbers, trig) if t and rng.random() < 0.9]
        runs.append((numbers, list(trig), sim))
    single_run = tuple(x + y for x, y in zip(*runs))

    def event_data(run):
        data: dict = {}
        for photons in params["intensities"]:
            data.update(ced.trigger_arrays(*run, photons))
        return ced.with_params(data, params)

    _assert_merge_equals_single(
        "trigger", [event_data(r) for r in runs], event_data(single_run)
    )
    data = ced.trigger_arrays([1, 2, 3], [True, False, True], [1, 999], 4)
    with pytest.raises(RuntimeError, match="no input event"):
        ced.trigger_metrics_from_data(data, [4], 0.02)


def test_pedestal_nsb_merge_equals_single_run():
    rng = np.random.default_rng(15)
    a, b = (
        {tag: _aligned(rng, n, 0.0, off) for tag, off in (("off", 0.0), ("nsb1", 2.0))}
        for n in (30, 40)
    )
    single = {tag: _concat([a[tag], b[tag]]) for tag in a}
    a_data, b_data, single_data = (
        ced.with_params(ced.pedestal_nsb_arrays(x, PED), {}) for x in (a, b, single)
    )
    _assert_merge_equals_single("pedestal-nsb", [a_data, b_data], single_data)


def test_linearity_merge_equals_single_run():
    rng = np.random.default_rng(16)
    levels = [1.0, 10.0, 100.0]
    params = _params(
        levels=levels,
        photons_by_level={"1": 4, "10": 40, "100": 400},
        fadc_max=150.0,
        cells=0.0,
        margins={"charge": 0.01, "resolution": 0.1, "switch": 0.02},
        n_boot=N_BOOT,
    )

    def pairs(n):
        sim = rng.normal(20.0, 1.0, n)
        return sim, sim + rng.normal(0.02, 0.5, n)

    data = [{}, {}, {}]  # chunk a, chunk b, single run
    for level in levels:
        parts = [(_aligned(rng, n), pairs(m)) for n, m in ((30, 12), (40, 20))]
        parts.append(
            (
                _concat([p[0] for p in parts]),
                tuple(np.concatenate(t) for t in zip(*(p[1] for p in parts))),
            )
        )
        for out, (aligned, times) in zip(data, parts):
            out.update(
                ced.linearity_arrays(
                    f"lin{level:g}", aligned, PED, WIN, params["fadc_max"], times
                )
            )
    a_data, b_data, single = (ced.with_params(d, params) for d in data)
    merged = _assert_merge_equals_single("linearity", [a_data, b_data], single)
    # The switch, clipping and timing parts were pooled too (not only the charge bias).
    assert "lin10_switch_fraction_diff_se" in merged
    assert "lin10_trigger_time_diff_ns_se" in merged
    assert "tf_dev_diff_se" in merged


def test_merge_rejects_mismatched_chunks():
    rng = np.random.default_rng(17)
    aligned = _aligned(rng, 4)
    a = chunks.pedestal_event_data(aligned, PED, "off")
    b = chunks.pedestal_event_data(aligned, slice(0, 4), "off")
    with pytest.raises(ValueError, match="pedestal samples"):
        chunks.merge_data([a, b])
    with pytest.raises(ValueError):
        chunks.merge_data([a, {"other": np.array(1)}])
    with pytest.raises(ValueError):
        chunks.merge_data([])
    data = ced.flasher_arrays(aligned, PED, WIN)
    with pytest.raises(ValueError, match="run parameters"):
        chunks.merge_data(
            [ced.with_params(data, _params()), ced.with_params(data, _params(extra=1))]
        )


def test_chunk_data_round_trip_and_cleanup(tmp_path):
    data = chunks.timing_event_data([1.0, 2.0], [1.5, 2.5], 4)
    chunks.save_chunk_data(tmp_path, {**data, "x": np.zeros(2_000_000)})
    assert runner.remove_intermediate(tmp_path)["files"] == []
    loaded = chunks.load_chunk_data(tmp_path)
    assert set(loaded) == {*data, "x"}
    assert loaded["count_delta"] == 4
    with pytest.raises(RuntimeError):
        chunks.load_chunk_data(tmp_path / "missing")


def test_merge_main_pools_chunk_directories(tmp_path, monkeypatch, write_chunk_dir):
    rng = np.random.default_rng(19)
    dirs = []
    for index, n in enumerate((10, 14)):
        data = ced.with_params(
            ced.flasher_arrays(_aligned(rng, n), PED, WIN), _params()
        )
        dirs.append(write_chunk_dir(f"chunk{index}", data))
    monkeypatch.chdir(tmp_path)
    assert chunks.main(["--kind", "flasher", "--chunks", *map(str, dirs)]) == 0
    metrics = json.loads((tmp_path / "metrics.json").read_text())
    assert metrics["events_matched"] == 24
    assert metrics["candidate_pipeline_complete"] == 1
    details = json.loads((tmp_path / "details.json").read_text())
    assert details["chunk_events"] == [10, 14]
    incomplete = write_chunk_dir("incomplete", data, complete=0)
    with pytest.raises(SystemExit):
        chunks.main(["--kind", "flasher", "--chunks", str(incomplete)])


# --------------------------------------------------------------------------------------------
# Case definitions and chunk jobs
# --------------------------------------------------------------------------------------------


def _option(argv, flag):
    return argv[argv.index(flag) + 1]


def _case(module="camera_timing", mode=None, chunks_spec=None):
    argv = ["{python}", "-m", f"obdeect_validation.adapters.{module}"]
    argv += ["--events", "200", *(["--mode", mode] if mode else [])]
    case = {
        "id": "camera.timing-x-8.0.0",
        "name": "timing test",
        "requires": ["obdeect"],
        "timeout": 8100,
        "commands": [
            {"name": "generate", "argv": ["simtools-generate-array-config"]},
            {"name": "camera-timing", "argv": argv, "timeout": 7200},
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


def test_expand_chunks_writes_chunk_cases_and_merge_case(make_case_jobs):
    case = _case()
    assert make_case_jobs.expand_chunks(case) == ([case], None)
    case = _case(chunks_spec={"count": 3, "events": 404})
    case["variants"]["injection"]["detect"] = ["trigger_time_diff_ns"]
    chunk_cases, merge = make_case_jobs.expand_chunks(case)
    ids = [f"camera.timing-x-8.0.0-c{k}" for k in range(3)]
    assert [c["id"] for c in chunk_cases] == ids
    for k, chunk in enumerate(chunk_cases):
        argv = chunk["commands"][1]["argv"]
        assert _option(argv, "--events") == "404"
        assert _option(argv, "--seed") == str(1 + chunks.SEED_STEP * k)
        assert "chunks" not in chunk
        assert chunk["metrics"] == []  # the merge job evaluates the case metrics
        assert chunk["variants"]["injection"] == {
            "append_argv": {"camera-timing": ["--inject-time-shift-ns", "0.3"]},
            "expect": "FAIL",
        }  # no detect: a chunk job has no checks to detect with
        runner.validate_case(chunk)  # still a valid case
    # the case itself is not changed
    assert _option(case["commands"][1]["argv"], "--events") == "200"
    assert merge["id"] == "camera.timing-x-8.0.0"
    argv = merge["commands"][0]["argv"]
    assert _option(argv, "--kind") == "timing"
    assert argv[argv.index("--chunks") + 1 :] == [f"/chunks/{i}/{i}" for i in ids]
    assert merge["metrics"] == case["metrics"]
    assert set(merge["variants"]) == {"null", "injection"}
    injection = merge["variants"]["injection"]
    assert injection["expect"] == "FAIL"
    assert injection["detect"] == ["trigger_time_diff_ns"]
    assert injection["append_argv"] == {"chunk-merge": []}
    runner.validate_case(merge)


@pytest.mark.parametrize(
    ("module", "mode", "kind"),
    [
        ("camera_stimuli", "single-pe", "single-pe"),
        ("camera_stimuli", "pixel-flat", "pixel-flat"),
        ("camera_stimuli", "linearity", "linearity"),
        ("camera_stimuli", "pedestal-nsb", "pedestal-nsb"),
        ("camera_flasher", None, "flasher"),
        ("camera_trigger", None, "trigger"),
        ("other", None, None),  # not chunkable
    ],
)
def test_event_modes_expand_to_chunks_with_their_merge_kind(
    make_case_jobs, module, mode, kind
):
    case = _case(module, mode, {"count": 2, "events": 50})
    if kind is None:
        with pytest.raises(SystemExit):
            make_case_jobs.expand_chunks(case)
        return
    chunk_cases, merge = make_case_jobs.expand_chunks(case)
    assert len(chunk_cases) == 2
    for chunk in chunk_cases:
        assert _option(chunk["commands"][1]["argv"], "--events") == "50"
    assert _option(merge["commands"][0]["argv"], "--kind") == kind


def test_chunk_definition_is_validated_and_kept_on_matrix_rows(tmp_path):
    template = _case()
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
    template_file["matrix"][1]["chunks"] = {"count": 1, "events": 404}
    path.write_text(json.dumps(template_file))
    with pytest.raises(runner.ConfigError):
        runner.load_case_file(path)


def test_bias_curve_case_is_10_chunks_merged_by_trigger_bias_merge(make_case_jobs):
    """lst.trg.bias-curve-lstn01: 20000 events as 10 chunks of 2000, merged by trigger_bias_merge."""
    path = ROOT / "cases" / "lst" / "trg-bias-curve-lstn01.json"
    case = runner.load_case_file(path)[0]
    chunk_cases, merge = make_case_jobs.expand_chunks(case)
    assert len(chunk_cases) == 10
    seeds = set()
    for chunk in chunk_cases:
        runner.validate_case(chunk)
        argv = chunk["commands"][-1]["argv"]
        assert _option(argv, "--events") == "2000"
        seeds.add(int(_option(argv, "--seed")))
    assert len(seeds) == 10
    argv = merge["commands"][0]["argv"]
    assert _option(argv, "-m") == "obdeect_validation.adapters.trigger_bias_merge"
    assert _option(argv, "--rate-margin") == "0.1"
    assert _option(argv, "--min-rate-hz") == "100"
    assert merge["metrics"] == case["metrics"]
    runner.validate_case(merge)


def test_reference_seed_follows_the_chunk_seed():
    seeds = [
        cc.simtel_seed(SimpleNamespace(seed=1 + chunks.SEED_STEP * k)) for k in range(3)
    ]
    assert seeds == [cc.SIMTEL_RANDOM_SEED + chunks.SEED_STEP * k for k in range(3)]
