"""Contract of the case files: what a case must state so that its verdict can be read from it.

Run for one group of cases with ``pytest tests/test_case_contract.py -k cases/camera``.
"""

import json
import re
from pathlib import Path

import pytest

from obdeect_validation.runner import REFERENCES, TIERS, load_case_file

ROOT = Path(__file__).resolve().parents[1]
CASE_FILES = sorted((ROOT / "cases").rglob("*.json"))

#: Gate metric names that hide a pass/fail decision in the adapter (a flag or a count of
#: flags). The threshold belongs in the case file, as a gate on the value itself.
FLAG = re.compile(
    r"(_exceeded|_exceeded_count|_exceeded_limits|^exceeded_limits|_underpowered|_complete"
    r"|_completed|_ok|_limit|_limits|_outside_\w*sigma\w*|_violations?"
    r"|^acceptance_fraction|_matches_\w+|_reported"
    r"|_failures|_checks_failed|_converged|_dropped_photons|_unexpected_reference_events"
    r"|^outside_tolerance|^inconclusive|^unqualified)$"
)


def _gates(case):
    return [check for check in case["metrics"] if "record" not in check]


def _rel(path: Path) -> str:
    return path.relative_to(ROOT).as_posix()


@pytest.mark.parametrize("path", CASE_FILES, ids=_rel)
def test_case_file_states_tier_reference_and_gates(path: Path) -> None:
    raw = json.loads(path.read_text(encoding="utf-8"))
    problems = []
    for case in load_case_file(path):
        where = case["id"]
        body = raw.get("template", raw)
        if "tier" not in body:
            problems.append(f"{where}: no tier")
        tier = case.get("tier", "acceptance")
        assert tier in TIERS
        if not case.get("metrics"):
            problems.append(f"{where}: no checks")
            continue
        gates = _gates(case)
        if tier == "acceptance":
            if case.get("reference") not in REFERENCES:
                problems.append(f"{where}: acceptance case without reference")
            if not gates:
                problems.append(f"{where}: acceptance case without a gate")
            for check in gates:
                if "basis" not in check:
                    problems.append(f"{where}: gate {check['metric']} has no basis")
        if tier == "study" and gates:
            problems.append(f"{where}: study case with gates")
        if tier in ("acceptance", "performance"):
            for check in gates:
                if FLAG.search(check["metric"]):
                    problems.append(f"{where}: flag gate {check['metric']}")
    assert not problems, "\n".join(problems)


def test_no_two_cases_run_the_same_commands() -> None:
    seen: dict[str, str] = {}
    duplicates = []
    for path in CASE_FILES:
        for case in load_case_file(path):
            key = json.dumps([c["argv"] for c in case["commands"]], sort_keys=True)
            if key in seen:
                duplicates.append(f"{case['id']} = {seen[key]}")
            seen.setdefault(key, case["id"])
    assert not duplicates, "\n".join(duplicates)
