import itertools

"""Chunked shower chains: IACT split by shower ranges and exact pooling of chunk partial data."""

from pathlib import Path

import numpy as np
import pytest

from obdeect_validation.adapters import chain_optics as co
from obdeect_validation.adapters import iact_split, shower_chunks
from obdeect_validation.adapters import shower_chain_params as scp

SMALL_INPUT = Path(__file__).resolve().parents[1] / "inputs/gamma-20deg-20-100GeV.iact"


@pytest.fixture
def small_input():
    if not SMALL_INPUT.is_file():
        pytest.skip("inputs/gamma-20deg-20-100GeV.iact not present")
    return SMALL_INPUT


def test_split_keeps_every_shower_in_order(small_input, tmp_path):
    info = iact_split.layout(small_input)
    assert len(info.starts) == 20
    for chunks in (1, 3, 7):
        numbers = []
        for index in range(chunks):
            out = tmp_path / f"chunk-{chunks}-{index}.iact"
            summary = iact_split.split(small_input, chunks, index, out)
            assert summary["showers"] >= 1
            numbers += iact_split.layout(out).numbers
        assert numbers == list(info.numbers)


def test_split_bytes_are_copies_of_the_input(small_input, tmp_path):
    info = iact_split.layout(small_input)
    raw = small_input.read_bytes()
    out = tmp_path / "chunk.iact"
    iact_split.split(small_input, 2, 1, out)
    start, stop = iact_split.chunk_bytes(info, 2, 1)
    chunk = out.read_bytes()
    assert chunk[: info.prefix_end] == raw[: info.prefix_end]
    assert chunk[-(info.size - info.run_end) :] == raw[info.run_end :]
    body = chunk[info.prefix_end : len(chunk) - (info.size - info.run_end)]
    assert body == raw[start:stop]


def test_plan_is_balanced_and_rejects_too_many_chunks(small_input):
    info = iact_split.layout(small_input)
    ranges = iact_split.plan(info, 4)
    assert ranges[0][0] == 0 and ranges[-1][1] == 20
    assert all(a[1] == b[0] for a, b in itertools.pairwise(ranges))
    assert all(stop > first for first, stop in ranges)
    with pytest.raises(ValueError):
        iact_split.plan(info, 21)


def _shower_rows(rng, n):
    names = ("size", "width", "length", "distance", "skewness", "time_gradient")
    rows = []
    for _ in range(n):
        row = {name: float(rng.uniform(0.5, 2.0)) for name in names}
        row["picture"], row["boundary"] = 8.0, 4.0
        rows.append(row)
    return rows


def _shower_inputs(rng, n, lowgain=False):
    """Inputs of partial_arrays for n matched images and 7 showers (one run or one chunk)."""
    ref = _shower_rows(rng, n)
    cand = [
        {k: v * (1 + 0.01 * rng.standard_normal()) for k, v in r.items()} for r in ref
    ]
    offsets = rng.uniform(0, 3, n)
    pe_pairs = np.column_stack([rng.uniform(5, 50, n), rng.uniform(5, 50, n)])
    sat = {
        "status": scp.LOW_GAIN_MISSING if lowgain else None,
        "fractions": [] if lowgain else list(rng.uniform(-0.1, 0.1, n)),
        "charges": []
        if lowgain
        else [tuple(x) for x in rng.uniform(1, 2, (n // 2, 2))],
        "counted": 0 if lowgain else n,
    }
    keys = 7
    return (
        ref,
        cand,
        offsets,
        pe_pairs,
        rng.integers(1, 4, keys),
        rng.integers(1, 4, keys),
        sat,
        keys,
    )


def _partial(inputs):
    arrays = scp.partial_arrays(*inputs)
    arrays["fadc_max"] = np.array(250.0)
    arrays["details_json"] = shower_chunks.encode_details(
        {"pointing": {"zenith_deg": 20.0}}
    )
    return arrays


def _concat_inputs(parts):
    ref, cand, offsets, pe_pairs, ref_m, cand_m, sat, _ = zip(*parts)
    merged_sat = {
        "status": None,
        "fractions": [x for s_ in sat for x in s_["fractions"]],
        "charges": [x for s_ in sat for x in s_["charges"]],
        "counted": sum(s_["counted"] for s_ in sat),
    }
    return (
        [r for part in ref for r in part],
        [r for part in cand for r in part],
        np.concatenate(offsets),
        np.vstack(pe_pairs),
        np.concatenate(ref_m),
        np.concatenate(cand_m),
        merged_sat,
        sum(p[7] for p in parts),
    )


def test_shower_pooled_chunks_equal_single_run():
    rng = np.random.default_rng(1)
    parts = [_shower_inputs(rng, 30), _shower_inputs(rng, 25)]
    pooled = shower_chunks.pool([_partial(p) for p in parts])
    single = _partial(_concat_inputs(parts))
    metrics_pooled, details_pooled = scp.finish(pooled)
    metrics_single, details_single = scp.finish(single)
    assert metrics_pooled == metrics_single
    assert (
        details_pooled["pe_ratio_vs_cog_distance"]
        == details_single["pe_ratio_vs_cog_distance"]
    )
    assert metrics_pooled["image_pairs_n"] == 55
    assert metrics_pooled["trigger_multiplicity_n"] == 14
    assert "hillas_time_gradient_diff" in metrics_pooled


def test_shower_low_gain_chunk_gives_low_gain_verdict_when_pooled():
    rng = np.random.default_rng(2)
    parts = [_shower_inputs(rng, 12), _shower_inputs(rng, 9, lowgain=True)]
    arrays = shower_chunks.pool([_partial(p) for p in parts])
    metrics, details = scp.finish(arrays)
    assert "lg_fraction_diff" not in metrics
    assert details["saturation_lst_shw_04"]["status"] == scp.LOW_GAIN_MISSING


def test_shower_merge_cli_matches_finish(tmp_path, monkeypatch):
    import json

    rng = np.random.default_rng(3)
    dirs = []
    for index in range(2):
        directory = tmp_path / f"chunk{index}"
        directory.mkdir()
        shower_chunks.save(directory, _partial(_shower_inputs(rng, 20)))
        dirs.append(directory)
    expected, _ = scp.finish(shower_chunks.pool([shower_chunks.load(d) for d in dirs]))
    out = tmp_path / "merge"
    out.mkdir()
    monkeypatch.chdir(out)
    assert (
        shower_chunks.merge_main(["--kind", "shower", "--chunks", *map(str, dirs)]) == 0
    )
    written = json.loads((out / "metrics.json").read_text())
    for key, value in expected.items():
        assert written[key] == value


def _camera_events(rng, keys, pattern_shift=0.0):
    events = {}
    for key in keys:
        n_pe = 6
        ref = rng.uniform(0, 30, n_pe)
        cand = ref * (1.02 + 0.01 * rng.standard_normal(n_pe))
        times_ref = rng.uniform(10, 20, n_pe)
        times_cand = times_ref + 0.1 * rng.standard_normal(n_pe)
        triggered = bool(rng.uniform() < 0.8 - pattern_shift)
        telescope = {}
        if triggered:
            telescope = {1: {"adc_samples": rng.integers(0, 200, (16, 40))}}
        events[key] = {
            "trigger_information": {"trigger_pattern": int(triggered)},
            "telescope_events": telescope,
            "photoelectrons": {
                1: {"photoelectrons": ref, "n_pe": float(ref.sum()), "time": times_ref}
            },
            "_cand": {
                "photoelectrons": {
                    1: {
                        "photoelectrons": cand,
                        "n_pe": float(cand.sum()),
                        "time": times_cand,
                    }
                },
                "telescope_events": telescope,
                "trigger_information": {"trigger_pattern": int(triggered)},
            },
        }
    return events


def _split_sides(events):
    ref = {k: {x: v for x, v in e.items() if x != "_cand"} for k, e in events.items()}
    cand = {k: e["_cand"] for k, e in events.items()}
    return ref, cand


def test_chain_pooled_chunks_equal_single_run(tmp_path):
    rng = np.random.default_rng(4)
    keys = [str(100 * i) for i in range(1, 13)]
    events = _camera_events(rng, keys)
    a, b = _split_sides(events)
    details = {"telescope": "LSTN-01", "model_version": "8.0.0", "input": "x"}
    chunk_keys = [keys[:5], keys[5:]]
    partials = []
    for part in chunk_keys:
        ca = {k: a[k] for k in part}
        cb = {k: b[k] for k in part}
        partials.append(co.chain_partial(ca, cb, part, details))
    whole = co.chain_partial(a, b, keys, details)
    single_dir, pooled_dir = tmp_path / "single", tmp_path / "pooled"
    single_dir.mkdir()
    pooled_dir.mkdir()
    single_metrics, _ = co.finish(shower_chunks.pool([whole]), single_dir)
    pooled_metrics, _ = co.finish(shower_chunks.pool(partials), pooled_dir)
    assert single_metrics == pooled_metrics
    assert pooled_metrics["candidate_pipeline_complete"] == 1
    assert pooled_metrics["reference_camera_events"] == len(keys)
    assert (pooled_dir / "paired-photoelectrons.csv").read_text() == (
        single_dir / "paired-photoelectrons.csv"
    ).read_text()


def test_chain_blocked_chunk_is_reported(tmp_path):
    details = {
        "telescope": "LSTN-01",
        "model_version": "8.0.0",
        "candidate_blocked": "x",
    }
    metrics, out = co.blocked_result(tmp_path, details)
    assert metrics == {"candidate_pipeline_complete": 0}
    assert out["candidate_blocked"] == "x"


def _generator():
    import importlib.util

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "make_case_jobs", root / "containers" / "htcondor" / "make_case_jobs.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_generator_expands_shower_and_chain_cases():
    make_case_jobs = _generator()
    case = {
        "id": "lst.shw.test-chunked",
        "chunks": {"count": 3},
        "requires": ["obdeect"],
        "commands": [
            {
                "name": "shower-chain-params",
                "argv": [
                    "{python}",
                    "-m",
                    "obdeect_validation.adapters.shower_chain_params",
                    "--input",
                    "/data/gamma.iact",
                    "--config",
                    "cfg/CTAO.cfg",
                ],
                "timeout": 3600,
            }
        ],
        "metrics": [{"metric": "image_pairs_n", "record": True}],
        "variants": {
            "null": {"append_argv": {"shower-chain-params": ["--null-reference"]}}
        },
    }
    chunks, merge = make_case_jobs.expand_chunks(case)
    assert [c["id"] for c in chunks] == [f"lst.shw.test-chunked-c{k}" for k in range(3)]
    for k, chunk in enumerate(chunks):
        names = [c["name"] for c in chunk["commands"]]
        assert names == ["split-input", "shower-chain-params"]
        split, adapter = chunk["commands"]
        assert split["argv"][split["argv"].index("--index") + 1] == str(k)
        assert split["argv"][split["argv"].index("--chunks") + 1] == "3"
        assert adapter["argv"][adapter["argv"].index("--input") + 1] == "chunk.iact"
        assert adapter["argv"][adapter["argv"].index("--chunk-index") + 1] == str(k)
        assert chunk["metrics"] == []
        assert chunk["variants"]["null"]["append_argv"]["shower-chain-params"] == [
            "--null-reference"
        ]
    assert merge["id"] == "lst.shw.test-chunked"
    assert "--kind" in merge["commands"][0]["argv"]
    assert (
        merge["commands"][0]["argv"][merge["commands"][0]["argv"].index("--kind") + 1]
        == "shower"
    )
    chunk_args = merge["commands"][0]["argv"][
        merge["commands"][0]["argv"].index("--chunks") + 1 :
    ]
    assert chunk_args == [
        f"/chunks/lst.shw.test-chunked-c{k}/{make_case_jobs._safe_id(f'lst.shw.test-chunked-c{k}')}"
        for k in range(3)
    ]
    assert merge["metrics"] == case["metrics"]


def test_generator_keeps_camera_chunks_unchanged_for_events():
    make_case_jobs = _generator()
    case = {
        "id": "camera.x",
        "chunks": {"count": 2, "events": 10},
        "commands": [
            {
                "name": "camera-timing",
                "argv": [
                    "{python}",
                    "-m",
                    "obdeect_validation.adapters.camera_timing",
                    "--events",
                    "200",
                    "--seed",
                    "5",
                ],
            }
        ],
    }
    chunks, _ = make_case_jobs.expand_chunks(case)
    assert all(c["commands"][0]["name"] == "camera-timing" for c in chunks)
    assert chunks[1]["commands"][0]["argv"][-1] == str(5 + 100)
