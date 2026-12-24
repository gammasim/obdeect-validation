"""Unit tests of the golden-output adapter: comparison rules, platform key, case file consistency."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

from obdeect_validation.adapters import golden_outputs as golden

CASE = Path(__file__).resolve().parents[1] / "cases/determinism/golden-outputs.json"


def entry(sha, pipeline="p"):
    return {"sha256": sha, "rows": None, "sum_weights": None, "pipeline": pipeline}


def test_platform_key_format():
    key = golden.platform_key()
    assert key.startswith(f"{sys.platform}-")
    assert key.endswith(golden.platform.machine())


def test_compare_identical_outputs_gives_no_differences():
    base = {"a.pst": entry("1"), "b.json": entry("2")}
    details, mismatches, missing = golden.compare(base, dict(base))
    assert (mismatches, missing) == (0, 0)
    assert {d["verdict"] for d in details.values()} == {"match"}


def test_compare_counts_changed_missing_and_unexpected_outputs():
    base = {"a.pst": entry("1"), "b.pst": entry("2"), "c.pst": entry("3")}
    current = {"a.pst": entry("X"), "c.pst": entry("3"), "d.pst": entry("4")}
    details, mismatches, missing = golden.compare(base, current)
    assert mismatches == 1  # a.pst changed bit
    assert missing == 2  # b.pst not produced, d.pst not in baseline
    assert details["a.pst"]["verdict"] == "mismatch"
    assert details["b.pst"]["verdict"] == "missing"
    assert details["d.pst"]["verdict"] == "unexpected"


def test_stage_placeholders_expand_models_only():
    argv = ["obdeect", "ray-tracing", "compile", "--simulation-models", "{models}"]
    assert golden._expand(argv, "/m")[-1] == "/m"
    assert golden._expand(argv, "/m")[0] == "obdeect"


def test_pipeline_dependencies_exist():
    names = {p.name for p in golden.PIPELINES}
    for pipeline in golden.PIPELINES:
        assert set(pipeline.depends_on) <= names


def test_case_file_matches_adapter_metrics():
    case = json.loads(CASE.read_text(encoding="utf-8"))
    assert case["id"] == "determinism.golden-outputs"
    gated = {m["metric"]: (m["expected"], m["atol"]) for m in case["metrics"]}
    assert gated == {
        "outputs_mismatch": (0, 0),
        "outputs_missing": (0, 0),
        "pipeline_failures": (0, 0),
        "baseline_missing": (0, 0),
    }
    assert case["commands"][0]["argv"][-1] == "run"


def test_fixture_eventio_matches_recorded_sha256():
    path = golden.GOLDEN_DIR / "gamma_100gev_1216.eventio"
    if not path.is_file():
        pytest.skip("fixture not available")
    assert golden.common.sha256(path) == golden.EVENTIO_SHA256


def test_baseline_file_for_this_platform_has_all_outputs():
    path = golden.GOLDEN_DIR / f"{golden.platform_key()}.json"
    if not path.is_file():
        pytest.skip(f"no baseline for {golden.platform_key()}")
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["platform"] == golden.platform_key()
    assert len(data["outputs"]) == 23


GRISU = (
    "* HEADF  <-- Start of header flag\n"
    "* Produced by obdeect stream to-grisu {version} from a photon stream\n"
    "* Energy range [TeV]: 0.1 0.1\n"
    "  1.0000000e+00 2.5000000e-01 3\n"
)


def _grisu_entry(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return {
        "sha256": golden.common.sha256(path),
        "content": golden.content_summary(path),
    }


def test_grisu_banner_only_change_passes(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    base = _grisu_entry(tmp_path / "a", "x.grisu", GRISU.format(version="0.11.0"))
    new = _grisu_entry(tmp_path / "b", "x.grisu", GRISU.format(version="0.17.1"))
    assert base["sha256"] != new["sha256"]
    details, mismatches, missing = golden.compare({"x.grisu": base}, {"x.grisu": new})
    assert (mismatches, missing) == (0, 0)
    assert details["x.grisu"]["verdict"] == "match"


def test_grisu_changed_value_fails_beyond_tolerance(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    base = _grisu_entry(tmp_path / "a", "x.grisu", GRISU.format(version="0.11.0"))
    changed = GRISU.format(version="0.17.1").replace("2.5000000e-01", "2.5000100e-01")
    new = _grisu_entry(tmp_path / "b", "x.grisu", changed)
    details, mismatches, _ = golden.compare({"x.grisu": base}, {"x.grisu": new})
    assert mismatches == 1
    assert details["x.grisu"]["differences"]


def test_grisu_value_within_tolerance_passes(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    base = _grisu_entry(tmp_path / "a", "x.grisu", GRISU.format(version="0.11.0"))
    changed = GRISU.format(version="0.17.1").replace("2.5000000e-01", "2.5000000e-01 ")
    new = _grisu_entry(
        tmp_path / "b", "x.grisu", changed.replace("1.0000000e+00", "1.0000000001e+00")
    )
    _, mismatches, _ = golden.compare({"x.grisu": base}, {"x.grisu": new})
    assert mismatches == 0


def _photons(rows, total):
    column = {"rows": rows, "sum": total, "sum_abs": abs(total)}
    return {
        "kind": "photon_stream",
        "rows": rows,
        "sum_weights": float(rows),
        "records": [
            {
                "type": "stream",
                "metadata": {"producer": "obdeect propagation; obdeect <version>"},
            },
            {
                "type": "photons",
                "rows": rows,
                "sum_weights": float(rows),
                "columns": {"x": column},
            },
        ],
    }


def test_photon_stream_changed_row_count_fails():
    base = {"p.pst": {"sha256": "1", "content": _photons(10, 5.0)}}
    new = {"p.pst": {"sha256": "2", "content": _photons(11, 5.0)}}
    details, mismatches, _ = golden.compare(base, new)
    assert mismatches == 1
    assert any("rows" in d for d in details["p.pst"]["differences"])


def test_photon_stream_column_sum_within_tolerance_passes():
    base = {"p.pst": {"sha256": "1", "content": _photons(10, 5.0)}}
    new = {"p.pst": {"sha256": "2", "content": _photons(10, 5.0 + 5e-6 * 1e-2)}}
    _, mismatches, _ = golden.compare(base, new)
    assert mismatches == 0
    far = {"p.pst": {"sha256": "2", "content": _photons(10, 5.0 + 1e-3)}}
    _, mismatches, _ = golden.compare(base, far)
    assert mismatches == 1


def test_photon_stream_metadata_addition_allowed_removal_fails():
    base_content = _photons(10, 5.0)
    added = _photons(10, 5.0)
    added["records"][0]["metadata"]["new_key"] = 1
    removed = _photons(10, 5.0)
    removed["records"][0]["metadata"] = {}
    base = {"p.pst": {"sha256": "1", "content": base_content}}
    _, mismatches, _ = golden.compare(
        base, {"p.pst": {"sha256": "2", "content": added}}
    )
    assert mismatches == 0
    _, mismatches, _ = golden.compare(
        base, {"p.pst": {"sha256": "2", "content": removed}}
    )
    assert mismatches == 1


def test_model_json_provenance_only_change_passes(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    model = {"format": 1, "optics": {"n": [1, 2]}}
    (tmp_path / "a" / "m.json").write_text(
        json.dumps({**model, "provenance": {"v": "0.11.0"}, "sha256": "x"})
    )
    (tmp_path / "b" / "m.json").write_text(
        json.dumps({**model, "provenance": {"v": "0.17.1", "k": 1}, "sha256": "y"})
    )
    base = {
        "m.json": {
            "sha256": "1",
            "content": golden.content_summary(tmp_path / "a" / "m.json"),
        }
    }
    new = {
        "m.json": {
            "sha256": "2",
            "content": golden.content_summary(tmp_path / "b" / "m.json"),
        }
    }
    _, mismatches, _ = golden.compare(base, new)
    assert mismatches == 0
    changed = {
        "m.json": {
            "sha256": "3",
            "content": golden.content_summary(tmp_path / "b" / "m.json"),
        }
    }
    changed["m.json"]["content"]["sha256"] = "different"
    _, mismatches, _ = golden.compare(base, changed)
    assert mismatches == 1


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
def test_non_finite_candidate_values_are_differences(bad):
    def stream(value):
        column = {"rows": 2, "sum": value, "sum_abs": abs(value)}
        record = {"type": "photons", "rows": 2, "sum_weights": 2.0}
        record["columns"] = {"x": column}
        return {
            "kind": "photon_stream",
            "records": [record],
            "rows": 2,
            "sum_weights": 2.0,
        }

    assert golden.content_differences(stream(1.0), stream(bad))
    text = {"kind": "text", "lines": [f"P {bad}"]}
    assert golden.content_differences({"kind": "text", "lines": ["P 1.0"]}, text)
    assert golden.content_differences(text, text)
    assert not golden._numbers_close(1.0, bad)


def test_sum_of_non_finite_values_does_not_raise():
    assert not np.isfinite(golden._sum(np.array([np.inf, -np.inf, 1.0])))
