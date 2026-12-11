"""Merging one-case run directories into one run."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import merge_runs  # noqa: E402


def one_case_run(root: Path, case_id: str, status: str) -> None:
    run = root / case_id
    (run / case_id).mkdir(parents=True)
    (run / case_id / "metrics.json").write_text("{}")
    case = {
        "id": case_id,
        "name": case_id,
        "status": status,
        "steps": [],
        "metrics": [],
    }
    (run / "summary.json").write_text(
        json.dumps(
            {
                "suite": case_id,
                "status": status,
                "provenance": {"p": 1},
                "cases": [case],
            }
        )
    )


def suite_file(path: Path, ids: list[str]) -> Path:
    cases = [
        {"id": i, "commands": [{"name": "x", "argv": ["true"]}], "metrics": []}
        for i in ids
    ]
    path.write_text(json.dumps({"id": "demo", "cases": cases}))
    return path


def test_merge_orders_by_suite_and_marks_missing_cases(tmp_path):
    results = tmp_path / "gate"
    one_case_run(results, "b.case", "PASS")
    one_case_run(results, "a.case", "FAIL")
    suite = suite_file(tmp_path / "suite.json", ["a.case", "b.case", "c.case"])
    summary = merge_runs.merge(results, tmp_path / "out", suite, None)
    assert [c["id"] for c in summary["cases"]] == ["a.case", "b.case", "c.case"]
    assert [c["status"] for c in summary["cases"]] == ["FAIL", "PASS", "BLOCKED"]
    assert summary["status"] == "BLOCKED"
    assert summary["provenance"] == {"p": 1}
    assert (tmp_path / "out" / "a.case" / "metrics.json").is_file()
    assert (
        json.loads((tmp_path / "out" / "summary.json").read_text())["suite"] == "demo"
    )
    assert (tmp_path / "out" / "report.html").is_file()


def test_merge_without_suite_sorts_by_id_and_replaces_output(tmp_path):
    results = tmp_path / "gate"
    one_case_run(results, "z.case", "PASS")
    one_case_run(results, "a.case", "PASS")
    out = tmp_path / "out"
    out.mkdir()
    (out / "stale.txt").write_text("old")
    summary = merge_runs.merge(results, out, None, None)
    assert [c["id"] for c in summary["cases"]] == ["a.case", "z.case"]
    assert summary["status"] == "PASS"
    assert not (out / "stale.txt").exists()


def test_empty_results_directory_gives_empty_pass_summary(tmp_path):
    results = tmp_path / "gate"
    results.mkdir()
    assert merge_runs.merge(results, tmp_path / "out", None, None)["cases"] == []
