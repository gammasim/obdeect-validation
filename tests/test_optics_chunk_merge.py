"""Offset chunks of simtools_validate_optics: pooled chunk tables give the metrics of one run."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

from obdeect_validation.adapters import simtools_validate_optics as optics

ROOT = Path(__file__).resolve().parents[1]

CONFIG = {
    "simtools_config": {
        "application": "simtools-validate-optics",
        "configuration": {
            "site": "North",
            "telescope": "LSTN-01",
            "max_offset": 4,
            "offset_step": 1,
            "offset_directions": "N,E",
        },
    },
}
MARGINS = {"psf_cm": 0.02, "eff_area": 0.02, "eff_flen": 0.002}


def _row_table(offset, rng, scale=1.0):
    """One-row table of a run at offset (deg); eff_flen is undefined on axis."""
    x, y = offset
    on_axis = x == 0.0 and y == 0.0
    return {
        "off_x": [x],
        "off_y": [y],
        "psf_cm": [float(rng.uniform(1.0, 2.0)) * scale],
        "eff_area": [float(rng.uniform(40.0, 60.0)) * scale],
        "eff_flen": [None if on_axis else float(rng.uniform(4500, 4700))],
        "eff_flen_err": [None if on_axis else float(rng.uniform(0.01, 0.05))],
    }


def _records(config, null_reference, seed):
    """One record per (run, offset), as run_chunk writes them, from one random draw per item."""
    rng = np.random.default_rng(seed)
    offsets = optics.offsets_of(config["simtools_config"]["configuration"])
    records = []
    for name, _, _, index in optics._items(config, null_reference):
        table = _row_table(offsets[index], rng)
        records.append({"name": name, "offset_index": index, "table": table})
    return records


def _full_tables(records):
    """Tables of one run: every item of the comparison in one table per run name."""
    pooled = {}
    for record in records:
        pooled.setdefault(record["name"], []).append(record)
    tables = {}
    for name, items in pooled.items():
        items.sort(key=lambda r: r["offset_index"])
        tables[name] = {
            column: [value for item in items for value in item["table"][column]]
            for column in items[0]["table"]
        }
    return tables


def test_offsets_match_simtools_order_and_count():
    offsets = optics.offsets_of(CONFIG["simtools_config"]["configuration"])
    assert len(offsets) == 9
    assert offsets[0] == (0.0, 0.0)
    assert (0.0, 1.0) in offsets
    assert (1.0, 0.0) in offsets
    assert (-1.0, 0.0) not in offsets  # only N and E requested


@pytest.mark.parametrize("null_reference", [False, True])
@pytest.mark.parametrize("chunk_count", [18, 9, 4])
def test_pooled_chunks_equal_single_run(null_reference, chunk_count):
    records = _records(CONFIG, null_reference, seed=7)
    single = optics.evaluate(
        CONFIG, _full_tables(records), MARGINS, null_reference, 1.0, 1.0
    )
    # Chunks: item position i goes to chunk i % chunk_count, as in run_chunk.
    items = optics._items(CONFIG, null_reference)
    chunked = []
    for position, record in enumerate(records):
        assert (record["name"], record["offset_index"]) == (
            items[position][0],
            items[position][3],
        )
        chunked.append(record)
    shuffled = [chunked[i] for i in np.random.default_rng(1).permutation(len(chunked))]
    pooled = optics.pool_items(CONFIG, shuffled, null_reference)
    merged = optics.evaluate(CONFIG, pooled, MARGINS, null_reference, 1.0, 1.0)
    assert merged == single


def test_injection_applies_to_pooled_tables_like_single_run():
    records = _records(CONFIG, False, seed=3)
    single = optics.evaluate(CONFIG, _full_tables(records), MARGINS, False, 0.9, 1.0)
    pooled = optics.pool_items(CONFIG, records, False)
    assert optics.evaluate(CONFIG, pooled, MARGINS, False, 0.9, 1.0)[0] == single[0]
    assert single[0]["eff_area_rel_worst"] < -MARGINS["eff_area"]


def test_missing_item_is_an_error():
    records = _records(CONFIG, False, seed=5)
    with pytest.raises(optics.AdapterError, match="missing"):
        optics.pool_items(CONFIG, records[:-1], False)


def test_duplicate_item_is_an_error():
    records = _records(CONFIG, False, seed=5)
    with pytest.raises(optics.AdapterError, match="more than one chunk"):
        optics.pool_items(CONFIG, [*records, records[0]], False)


def test_wrong_offset_in_chunk_is_an_error():
    records = _records(CONFIG, False, seed=5)
    records[2]["table"]["off_x"] = [9.0]
    with pytest.raises(optics.AdapterError, match="does not hold the offset"):
        optics.pool_items(CONFIG, records, False)


def test_offset_file_is_read_back_by_the_simtools_format(tmp_path):
    path = tmp_path / "offset.ecsv"
    optics._write_offset_file(path, [(0.0, 0.0), (0.0, 2.0)])
    lines = path.read_text().splitlines()
    assert lines[0] == "# %ECSV 1.0"
    assert lines[-2:] == ["0.0 0.0", "0.0 2.0"]


def test_make_case_jobs_chunks_optics_case_per_item():
    spec = importlib.util.spec_from_file_location(
        "make_case_jobs", ROOT / "containers" / "htcondor" / "make_case_jobs.py"
    )
    make_case_jobs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(make_case_jobs)
    case = {
        "id": "optics.test",
        "chunks": {"count": 18},
        "commands": [
            {
                "name": "matched-backends",
                "argv": [
                    "{python}",
                    "-m",
                    "obdeect_validation.adapters.simtools_validate_optics",
                    "--config",
                    "{validation}/fixtures/optics-inputs/x.json",
                    "--margins",
                    "{}",
                ],
            }
        ],
        "variants": {
            "injection": {
                "append_argv": {"matched-backends": ["--inject-scale", "0.9"]},
                "expect": "FAIL",
            }
        },
        "metrics": [{"metric": "n_offsets", "expected": 9, "atol": 0}],
    }
    chunks, merge = make_case_jobs.expand_chunks(case)
    assert len(chunks) == 18
    argv = chunks[5]["commands"][0]["argv"]
    assert argv[argv.index("--chunk") + 1] == "5"
    assert argv[argv.index("--chunk-count") + 1] == "18"
    assert "events" not in chunks[5].get("chunks", {})
    assert chunks[5]["metrics"] == []
    assert chunks[5]["variants"]["injection"]["expect"] == "FAIL"
    assert merge["metrics"] == case["metrics"]
    merge_argv = merge["commands"][0]["argv"]
    chunk_dirs = [a for a in merge_argv if a.startswith("/chunks/")]
    assert len(chunk_dirs) == 18
    assert (
        chunk_dirs[0]
        == f"/chunks/optics.test-c0/{make_case_jobs._safe_id('optics.test-c0')}"
    )
    assert "--merge-chunks" in merge_argv
    assert merge["variants"]["injection"]["append_argv"]["chunk-merge"] == [
        "--inject-scale",
        "0.9",
    ]
    assert merge["variants"]["injection"]["expect"] == "FAIL"
