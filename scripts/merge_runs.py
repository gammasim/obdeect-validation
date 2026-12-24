#!/usr/bin/env python3
"""Merge one-case run directories (HTCondor jobs of make_case_jobs.py) into one run directory.

Usage: python3 scripts/merge_runs.py RESULTS/gate OUTPUT [--suite suites/X.json] [--container FILE]

RESULTS/gate holds one directory per case (each a run of --case with its own summary.json). OUTPUT
gets the case directories, a combined summary.json, junit.xml and report.html in the layout of a
suite run, ready for scripts/collect_report.py. Cases of --suite without a result are listed as
BLOCKED ("no result"), so a missing job is visible and keeps the overall status from being PASS.
Cases are in suite order (default: sorted by id). An existing OUTPUT is replaced.
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from obdeect_validation.runner import _overall, _safe_id, _write_reports, load_suite


def collect(results: Path) -> dict[str, tuple[dict, Path]]:
    """{case id: (case entry of its summary, run directory)} for every one-case run in results.

    A run with an unreadable or truncated summary.json counts as having no result.
    """
    found: dict[str, tuple[dict, Path]] = {}
    for run in sorted(p for p in results.iterdir() if p.is_dir()):
        summary = run / "summary.json"
        if not summary.is_file():
            continue
        try:
            data = json.loads(summary.read_text(encoding="utf-8"))
        except (OSError, ValueError) as error:
            print(f"unusable {summary}: {error}", file=sys.stderr)
            continue
        for case in data.get("cases", []):
            found[case["id"]] = ({**case, "_provenance": data.get("provenance")}, run)
    return found


def merge(
    results: Path, output: Path, suite: Path | None, container: Path | None
) -> dict:
    found = collect(results)
    if suite:
        loaded = load_suite(suite.resolve())
        order = [c["id"] for c in loaded["cases"]]
        names = {c["id"]: c.get("name", c["id"]) for c in loaded["cases"]}
        suite_id = loaded["id"]
    else:
        order, names, suite_id = sorted(found), {}, results.parent.name
    if output.exists():
        shutil.rmtree(output)
    output.mkdir(parents=True)
    cases, provenance = [], None
    for case_id in order:
        if case_id not in found:
            cases.append(
                {
                    "id": case_id,
                    "name": names.get(case_id, case_id),
                    "status": "BLOCKED",
                    "reason": "no result (job missing, removed or still running)",
                    "steps": [],
                    "metrics": [],
                }
            )
            continue
        entry, run = found[case_id]
        provenance = provenance or entry.pop("_provenance", None)
        entry.pop("_provenance", None)
        source = run / _safe_id(case_id)
        if source.is_dir():
            shutil.copytree(source, output / _safe_id(case_id), symlinks=True)
        cases.append(entry)
    summary = {
        "suite": suite_id,
        "status": _overall(cases),
        "provenance": provenance,
        "cases": cases,
    }
    _write_reports(output, summary)
    if container and container.is_file():
        shutil.copy(container, output / "container.json")
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("results", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--suite", type=Path, default=None)
    ap.add_argument(
        "--container", type=Path, default=None, help="container.json to copy"
    )
    args = ap.parse_args(argv)
    summary = merge(args.results, args.output, args.suite, args.container)
    counts: dict[str, int] = {}
    for case in summary["cases"]:
        counts[case["status"]] = counts.get(case["status"], 0) + 1
    print(
        f"{summary['status']}: "
        + ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
