"""timing_table.py: wall time, peak memory and budget flags from one-case run directories (no HTCondor)."""

import csv
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "timing_table", ROOT / "scripts" / "timing_table.py"
)
timing_table = importlib.util.module_from_spec(spec)
spec.loader.exec_module(timing_table)

CONDOR_LOG = """\
000 (007.000.000) 01/02 10:00:00 Job submitted from host: <x>
001 (007.000.000) 01/02 10:05:00 Job executing on host: <y>
005 (007.000.000) 01/02 11:00:00 Job terminated.
\t(1) Normal termination (return value 0)
\tPartitionable Resources :    Usage  Request Allocated
\t   Cpus                 :                 2         2
\t   Memory (MB)          :     1500      8192      8192
"""


def write_run(results: Path, variant: str, case: str, durations, status="PASS") -> None:
    run = results / variant / case
    run.mkdir(parents=True)
    entry = {
        "id": case,
        "status": status,
        "steps": [{"name": "s", "duration_seconds": d} for d in durations],
    }
    (run / "summary.json").write_text(json.dumps({"status": status, "cases": [entry]}))


def test_wall_seconds_sums_step_durations() -> None:
    entry = {
        "steps": [
            {"duration_seconds": 100.0},
            {"duration_seconds": 50.5},
            {"name": "x"},
        ]
    }
    assert timing_table.wall_seconds(entry) == 150.5
    assert timing_table.wall_seconds({"steps": []}) is None


def test_peak_memory_from_condor_log(tmp_path: Path) -> None:
    log = tmp_path / "a.case-.log"
    log.write_text(CONDOR_LOG)
    assert timing_table.peak_memory_mb(log) == 1500.0
    assert timing_table.peak_memory_mb(tmp_path / "missing.log") is None


def test_budget_flags_only_cases_strictly_above(tmp_path: Path) -> None:
    results = tmp_path / "results"
    write_run(results, "gate", "over.case", [1000.0, 801.0])  # 1801 s
    write_run(results, "gate", "exact.case", [1800.0])  # not above the budget
    write_run(results, "gate", "short.case", [60.0])
    rows, missing = timing_table.read_rows(results, None, budget=1800.0)
    flags = {r["case"]: r["over_budget"] for r in rows}
    assert flags == {"over.case": True, "exact.case": False, "short.case": False}
    assert missing == []


def test_variant_logs_and_missing_summary(tmp_path: Path) -> None:
    results = tmp_path / "results"
    write_run(results, "null", "b.case", [10.0])
    (results / "gate" / "empty.case").mkdir(parents=True)  # no summary.json
    logs = tmp_path / "logs"
    logs.mkdir()
    (logs / "b.case-null.log").write_text(CONDOR_LOG)
    rows, missing = timing_table.read_rows(results, logs, budget=1800.0)
    assert [r["case"] for r in rows] == ["b.case"]
    assert rows[0]["peak_memory_mb"] == 1500.0
    assert [p.name for p in missing] == ["empty.case"]


def test_main_writes_csv_and_markdown(tmp_path: Path) -> None:
    results = tmp_path / "results"
    write_run(results, "gate", "long.case", [2000.0])
    write_run(results, "gate", "quick.case", [30.0])
    csv_path = tmp_path / "timing.csv"
    md_path = tmp_path / "timing.md"
    assert (
        timing_table.main(
            ["--csv", str(csv_path), "--markdown", str(md_path), str(results)]
        )
        == 0
    )
    with csv_path.open(encoding="utf-8") as handle:
        records = list(csv.DictReader(handle))
    assert [r["case"] for r in records] == ["long.case", "quick.case"]
    assert records[0]["over_budget"] == "True"
    text = md_path.read_text(encoding="utf-8")
    assert "## Over budget" in text
    over_section = text.split("## Over budget")[1].split("## All cases")[0]
    assert "long.case" in over_section and "quick.case" not in over_section
