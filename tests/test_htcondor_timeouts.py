"""HTCondor job generator: step-timeout floor of the per-case copies and the memory ceiling."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "make_case_jobs", ROOT / "containers" / "htcondor" / "make_case_jobs.py"
)
make_case_jobs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(make_case_jobs)


def test_long_timeouts_raised_short_kept_and_large_not_lowered() -> None:
    case = {
        "id": "x",
        "timeout": 8100,
        "commands": [
            {"name": "config", "argv": ["a"], "timeout": 900},
            {"name": "linearity", "argv": ["b"], "timeout": 7200},
            {"name": "scan", "argv": ["c"], "timeout": 43200},
            {"name": "plain", "argv": ["d"]},
        ],
    }
    changed = make_case_jobs.raise_long_timeouts(case, floor=16200, threshold=1200)
    assert changed == 2  # case-level 8100 and linearity 7200 only
    assert case["timeout"] == 16200
    assert case["commands"][0]["timeout"] == 900
    assert case["commands"][1]["timeout"] == 16200
    assert case["commands"][2]["timeout"] == 43200
    assert "timeout" not in case["commands"][3]


def test_threshold_is_inclusive_and_short_stream_steps_unchanged() -> None:
    case = {
        "id": "y",
        "commands": [
            {"name": "a", "argv": ["a"], "timeout": 1200},
            {"name": "b", "argv": ["b"], "timeout": 300},
        ],
    }
    assert make_case_jobs.raise_long_timeouts(case, floor=16200, threshold=1200) == 1
    assert case["commands"][0]["timeout"] == 16200
    assert case["commands"][1]["timeout"] == 300


def test_no_memory_rule_exceeds_16_gb() -> None:
    for rule in make_case_jobs.MEMORY_RULES:
        memory = rule.partition("=")[2]
        assert memory.endswith("GB") and int(memory[:-2]) <= 16, rule
