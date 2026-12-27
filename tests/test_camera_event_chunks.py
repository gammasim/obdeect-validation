"""Chunked camera modes: merging the event data of two chunks equals one run on the same events.

For each kind (single pe, pixel flat, flasher, trigger, pedestal NSB, linearity) the event data of
two synthetic chunks are pooled with camera_chunks.merge_data and the metrics of the pooled data
are compared with the metrics of one run on the concatenated events (means, standard errors,
bootstrap replicas, counts).
"""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation.adapters import camera_chunks as chunks
from obdeect_validation.adapters import camera_event_data as ced

PED = slice(0, 7)
WIN = slice(0, 40)
PIXELS, GAINS, SAMPLES = 16, 2, 40  # >= 8 pixels: the spectrum test groups pixels mod 8
N_BOOT = 5


def _setup():
    return SimpleNamespace(pedestal_samples=PED, window=WIN, telescope_id=1)


def _samples(rng, events, gains=GAINS, amp=0.0, offset=0.0):
    s = rng.normal(100.0 + offset, 3.0, size=(events, gains, PIXELS, SAMPLES))
    s[..., 10:20] += amp
    return s


def _aligned(rng, events, amp=0.0, offset=0.0, sim_shift=0.0, only=(0, 0)):
    """A synthetic aligned run: samples (events, gains, pixels, samples) and pe (events, pixels)."""
    pe = rng.poisson(8.0, size=(events, PIXELS)).astype(float)
    return {
        "native_samples": _samples(rng, events, amp=amp, offset=offset),
        "sim_samples": _samples(rng, events, amp=amp + sim_shift, offset=offset),
        "native_pe": pe,
        "sim_pe": np.maximum(pe + rng.integers(-1, 2, size=pe.shape), 0.0),
        "native_only_triggered": list(range(only[0])),
        "sim_only": list(range(only[1])),
        "native_events": events + only[0],
        "sim_events": events + only[1],
    }


def _concat(parts):
    out = {}
    for key in ("native_samples", "sim_samples", "native_pe", "sim_pe"):
        out[key] = np.concatenate([p[key] for p in parts], axis=0)
    for key in ("native_only_triggered", "sim_only"):
        out[key] = [x for p in parts for x in p[key]]
    out["native_events"] = sum(p["native_events"] for p in parts)
    out["sim_events"] = sum(p["sim_events"] for p in parts)
    return out


def _assert_same_metrics(merged: dict, single: dict):
    assert set(merged) == set(single)
    for key, value in single.items():
        if isinstance(value, (bool, int, np.integer, str)):
            assert merged[key] == value, key
        elif value is None or (isinstance(value, float) and np.isnan(value)):
            assert merged[key] is None or np.isnan(merged[key]), key
        else:
            assert float(merged[key]) == pytest.approx(
                float(value), rel=1e-10, abs=1e-12
            ), key


def _merge_and_compare(kind, chunk_data, single_data, metrics_fn):
    merged = chunks.merge_data(chunk_data)
    _assert_same_metrics(chunks.pooled_metrics(kind, merged), metrics_fn(single_data))


def _params(**extra):
    return {
        "pedestal": ced.slice_to_list(PED),
        "window": ced.slice_to_list(WIN),
        **extra,
    }


@pytest.mark.parametrize(
    ("kind", "seed", "arrays", "metrics_fn", "extra", "a_options", "b_options"),
    [
        (
            "single-pe",
            11,
            ced.single_pe_arrays,
            lambda d: ced.single_pe_metrics_from_data(d, N_BOOT),
            {"n_boot": N_BOOT},
            {},
            {},
        ),
        (
            "pixel-flat",
            12,
            ced.pixel_flat_arrays,
            lambda d: ced.pixel_flat_metrics_from_data(d, N_BOOT),
            {"n_boot": N_BOOT},
            {},
            {},
        ),
        (
            "flasher",
            13,
            ced.flasher_arrays,
            ced.flasher_metrics_from_data,
            {},
            # unmatched events in both chunks and a shifted reference in the second
            {"only": (2, 1)},
            {"sim_shift": 0.5, "only": (0, 3)},
        ),
    ],
)
def test_aligned_events_merge_equals_single_run(
    kind, seed, arrays, metrics_fn, extra, a_options, b_options
):
    rng = np.random.default_rng(seed)
    a = _aligned(rng, 30, amp=10.0, **a_options)
    b = _aligned(rng, 40, amp=10.0, **b_options)

    def event_data(aligned):
        return ced.with_params(arrays(aligned, PED, WIN), _params(**extra))

    _merge_and_compare(
        kind,
        [event_data(a), event_data(b)],
        event_data(_concat([a, b])),
        metrics_fn,
    )


def test_trigger_merge_equals_single_run():
    rng = np.random.default_rng(14)
    intensities = [4, 8]
    # Event numbers unique within the run (the flags are paired per event).
    numbers_a = list(range(1, 31))
    numbers_b = list(range(31, 71))
    trig_a = rng.random(30) < 0.5
    trig_b = rng.random(40) < 0.5
    sim_a = [n for n, t in zip(numbers_a, trig_a) if rng.random() < 0.9]
    sim_b = [n for n, t in zip(numbers_b, trig_b) if rng.random() < 0.9]
    parts = []
    for numbers, trig, sim in ((numbers_a, trig_a, sim_a), (numbers_b, trig_b, sim_b)):
        data = {}
        for photons in intensities:
            data.update(ced.trigger_arrays(numbers, trig, sim, photons))
        parts.append(
            ced.with_params(data, _params(intensities=intensities, margin=0.02))
        )
    single_data = {}
    all_numbers = numbers_a + numbers_b
    all_trig = np.concatenate([trig_a, trig_b])
    all_sim = sim_a + sim_b
    for photons in intensities:
        single_data.update(ced.trigger_arrays(all_numbers, all_trig, all_sim, photons))
    single = ced.with_params(single_data, _params(intensities=intensities, margin=0.02))
    _merge_and_compare(
        "trigger",
        parts,
        single,
        lambda d: ced.trigger_metrics_from_data(d, intensities, 0.02),
    )


def test_trigger_metrics_reject_reference_events_without_input():
    data = ced.trigger_arrays([1, 2, 3], [True, False, True], [1, 999], 4)
    with pytest.raises(RuntimeError, match="no input event"):
        ced.trigger_metrics_from_data(data, [4], 0.02)


def test_pedestal_nsb_merge_equals_single_run():
    rng = np.random.default_rng(15)
    a = {"off": _aligned(rng, 30, offset=0.0), "nsb1": _aligned(rng, 30, offset=2.0)}
    b = {"off": _aligned(rng, 40, offset=0.0), "nsb1": _aligned(rng, 40, offset=2.0)}
    chunk_data = [ced.with_params(ced.pedestal_nsb_arrays(x, PED), {}) for x in (a, b)]
    single_aligned = {tag: _concat([a[tag], b[tag]]) for tag in ("off", "nsb1")}
    single = ced.with_params(ced.pedestal_nsb_arrays(single_aligned, PED), {})
    _merge_and_compare(
        "pedestal-nsb", chunk_data, single, ced.pedestal_nsb_metrics_from_data
    )


def _level_pairs(rng, n):
    sim = rng.normal(20.0, 1.0, n)
    return sim, sim + rng.normal(0.02, 0.5, n)


def test_linearity_merge_equals_single_run():
    rng = np.random.default_rng(16)
    fadc = 150.0
    levels = [1.0, 10.0, 100.0]
    photons = {1.0: 4, 10.0: 40, 100.0: 400}
    params = {
        "levels": levels,
        "photons_by_level": {f"{k:g}": v for k, v in photons.items()},
        "fadc_max": fadc,
        "cells": 0.0,
        "margins": {"charge": 0.01, "resolution": 0.1, "switch": 0.02},
        "n_boot": N_BOOT,
        "pedestal": ced.slice_to_list(PED),
        "window": ced.slice_to_list(WIN),
    }
    parts_aligned = {}
    parts_pairs = {}
    for level in levels:
        parts_aligned[level] = (
            _aligned(rng, 30, amp=10.0),
            _aligned(rng, 40, amp=10.0),
        )
        parts_pairs[level] = (_level_pairs(rng, 12), _level_pairs(rng, 20))
    chunk_data = []
    for index in range(2):
        data = {}
        for level in levels:
            tag = f"lin{level:g}"
            data.update(
                ced.linearity_arrays(
                    tag,
                    parts_aligned[level][index],
                    PED,
                    WIN,
                    fadc,
                    parts_pairs[level][index],
                )
            )
        chunk_data.append(ced.with_params(data, params))
    single_data = {}
    for level in levels:
        tag = f"lin{level:g}"
        sim = np.concatenate([parts_pairs[level][0][0], parts_pairs[level][1][0]])
        nat = np.concatenate([parts_pairs[level][0][1], parts_pairs[level][1][1]])
        single_data.update(
            ced.linearity_arrays(
                tag,
                _concat(list(parts_aligned[level])),
                PED,
                WIN,
                fadc,
                (sim, nat),
            )
        )
    single = ced.with_params(single_data, params)
    merged_metrics = chunks.pooled_metrics("linearity", chunks.merge_data(chunk_data))
    _assert_same_metrics(
        merged_metrics, ced.linearity_metrics_from_data(single, params)
    )
    # The switch, clipping and timing parts were pooled too (not only the charge bias).
    assert "lin10_switch_fraction_diff_se" in merged_metrics
    assert "lin10_trigger_time_diff_ns_se" in merged_metrics
    assert "tf_dev_diff_se" in merged_metrics


def test_merge_rejects_chunks_with_different_parameters():
    rng = np.random.default_rng(17)
    a = ced.with_params(ced.flasher_arrays(_aligned(rng, 10), PED, WIN), _params())
    b = ced.with_params(
        ced.flasher_arrays(_aligned(rng, 10), PED, WIN), _params(extra=1)
    )
    with pytest.raises(ValueError, match="run parameters"):
        chunks.merge_data([a, b])


def test_event_count_is_summed_and_decoded_params_round_trip():
    rng = np.random.default_rng(18)
    a = ced.with_params(ced.flasher_arrays(_aligned(rng, 10), PED, WIN), _params())
    b = ced.with_params(ced.flasher_arrays(_aligned(rng, 15), PED, WIN), _params())
    merged = chunks.merge_data([a, b])
    assert chunks.n_events(merged) == 25
    assert ced.decode_params(merged["params"])["pedestal"] == [0, 7, None]


def test_merge_main_pools_chunk_directories(tmp_path, monkeypatch, write_chunk_dir):
    rng = np.random.default_rng(19)
    dirs = []
    for index, n in enumerate((10, 14)):
        arrays = ced.flasher_arrays(_aligned(rng, n, amp=10.0), PED, WIN)
        data = ced.with_params(arrays, _params())
        dirs.append(write_chunk_dir(f"chunk{index}", data))
    out = tmp_path / "merge"
    out.mkdir()
    monkeypatch.chdir(out)
    assert chunks.main(["--kind", "flasher", "--chunks", *map(str, dirs)]) == 0
    metrics = json.loads((out / "metrics.json").read_text(encoding="utf-8"))
    assert metrics["events_matched"] == 24
    assert metrics["candidate_pipeline_complete"] == 1


@pytest.mark.parametrize(
    ("module", "mode", "kind"),
    [
        ("camera_stimuli", "single-pe", "single-pe"),
        ("camera_stimuli", "pixel-flat", "pixel-flat"),
        ("camera_stimuli", "linearity", "linearity"),
        ("camera_stimuli", "pedestal-nsb", "pedestal-nsb"),
        ("camera_flasher", None, "flasher"),
        ("camera_trigger", None, "trigger"),
    ],
)
def test_event_modes_expand_to_chunks_with_their_merge_kind(
    make_case_jobs, module, mode, kind
):
    adapter = f"obdeect_validation.adapters.{module}"
    argv = ["{python}", "-m", adapter, "--events", "100"]
    if mode:
        argv += ["--mode", mode]
    case = {
        "id": "camera.test-x",
        "chunks": {"count": 2, "events": 50},
        "commands": [{"name": "adapter", "argv": argv, "timeout": 100}],
    }
    chunk_cases, merge = make_case_jobs.expand_chunks(case)
    assert len(chunk_cases) == 2
    for chunk in chunk_cases:
        chunk_argv = chunk["commands"][0]["argv"]
        assert chunk_argv[chunk_argv.index("--events") + 1] == "50"
    merge_argv = merge["commands"][0]["argv"]
    assert merge_argv[merge_argv.index("--kind") + 1] == kind
