#!/usr/bin/env python3
"""Per-case wall time, peak memory and status of finished one-case runs, with a budget check.

Usage: python3 scripts/timing_table.py RESULTS [--logs LOGS] [--budget-seconds 1800]
           [--csv FILE] [--markdown FILE]

RESULTS holds one directory per variant (gate, null, injection), each with one directory per case
holding a one-case run (summary.json), as written by containers/htcondor/make_case_jobs.py.
wall_seconds is the sum of the step durations of the case; setup, container start and queue time
are not included. Rows are per job: for a chunked case the row with the case id is the merge job only
(run_all.py reports slowest chunk plus merge). peak_memory_mb is the memory usage in the termination event of the HTCondor job
log LOGS/<case>-<variant>.log (gate: LOGS/<case>-.log). LOGS defaults to RESULTS/logs; the value is
empty when the log or that line is missing. Cases with wall_seconds above --budget-seconds are
listed as over budget. Without --csv or --markdown the markdown report goes to stdout.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

DEFAULT_BUDGET = 1800.0
VARIANTS = ("gate", "null", "injection")
FIELDS = [
    "variant",
    "case",
    "status",
    "wall_seconds",
    "peak_memory_mb",
    "over_budget",
    "run_dir",
]
# "Memory (MB) : usage request allocated" row of the HTCondor termination event.
MEMORY = re.compile(r"^\s*Memory \(MB\)\s*:\s*(\d+)\s+\d+\s+\d+\s*$", re.MULTILINE)


def load_case_entry(run_dir: Path) -> dict | None:
    """The case entry of the one-case summary.json in run_dir, or None if there is no usable summary."""
    summary = run_dir / "summary.json"
    if not summary.is_file():
        return None
    try:
        data = json.loads(summary.read_text(encoding="utf-8"))
    except OSError, ValueError:
        return None
    cases = [c for c in data.get("cases", []) if isinstance(c, dict)]
    return cases[0] if cases else None


def wall_seconds(entry: dict) -> float | None:
    """Sum of the step durations of a case entry (None if no step has a duration)."""
    values = [
        float(step["duration_seconds"])
        for step in entry.get("steps", [])
        if isinstance(step, dict)
        and isinstance(step.get("duration_seconds"), (int, float))
        and not isinstance(step.get("duration_seconds"), bool)
    ]
    return round(sum(values), 1) if values else None


def peak_memory_mb(log: Path) -> float | None:
    """Memory usage (MB) from the last 'Memory (MB)' row of an HTCondor job log, or None."""
    try:
        text = log.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    found = MEMORY.findall(text)
    return float(found[-1]) if found else None


def read_rows(
    results: Path, logs: Path | None, budget: float
) -> tuple[list[dict], list[Path]]:
    """One row per one-case run under results/<variant>/<case>, and the run directories without a summary."""
    rows: list[dict] = []
    missing: list[Path] = []
    for variant_dir in sorted(
        p for p in results.iterdir() if p.is_dir() and p.name in VARIANTS
    ):
        log_variant = "" if variant_dir.name == "gate" else variant_dir.name
        for run_dir in sorted(p for p in variant_dir.iterdir() if p.is_dir()):
            entry = load_case_entry(run_dir)
            if entry is None:
                missing.append(run_dir)
                continue
            case_id = entry.get("id", run_dir.name)
            wall = wall_seconds(entry)
            peak = (
                peak_memory_mb(logs / f"{case_id}-{log_variant}.log")
                if logs is not None
                else None
            )
            rows.append(
                {
                    "variant": variant_dir.name,
                    "case": case_id,
                    "status": entry.get("status", ""),
                    "wall_seconds": wall,
                    "peak_memory_mb": peak,
                    "over_budget": wall is not None and wall > budget,
                    "run_dir": str(run_dir),
                }
            )
    rows.sort(key=lambda r: (r["wall_seconds"] is None, -(r["wall_seconds"] or 0.0)))
    return rows, missing


def _cell(value) -> str:
    if value is None or value == "":
        return "-"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.0f}"
    return str(value)


def _table(rows: list[dict]) -> list[str]:
    lines = [
        "| variant | case | status | wall s | peak MB | over budget |",
        "| --- | --- | --- | ---: | ---: | --- |",
    ]
    for row in rows:
        lines.append(
            "| "
            + " | ".join(
                _cell(row[key])
                for key in (
                    "variant",
                    "case",
                    "status",
                    "wall_seconds",
                    "peak_memory_mb",
                    "over_budget",
                )
            )
            + " |"
        )
    return lines


def to_markdown(rows: list[dict], missing: list[Path], budget: float) -> str:
    over = [r for r in rows if r["over_budget"]]
    lines = [
        f"# Timing (budget {budget:g} s)",
        "",
        (
            f"Cases with a wall time: {len(rows) - sum(r['wall_seconds'] is None for r in rows)}."
            f" Over budget: {len(over)}."
            f" Run directories without summary.json: {len(missing)}."
        ),
        "",
        "## Over budget",
        "",
    ]
    lines += _table(over) if over else ["None."]
    lines += ["", "## All cases", ""]
    lines += _table(rows) if rows else ["No one-case runs found."]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("results", type=Path)
    ap.add_argument("--logs", type=Path, default=None)
    ap.add_argument("--budget-seconds", type=float, default=DEFAULT_BUDGET)
    ap.add_argument("--csv", type=Path, default=None)
    ap.add_argument("--markdown", type=Path, default=None)
    args = ap.parse_args(argv)
    logs = args.logs or args.results / "logs"
    rows, missing = read_rows(
        args.results, logs if logs.is_dir() else None, args.budget_seconds
    )
    for run_dir in missing:
        print(f"no summary.json: {run_dir}", file=sys.stderr)
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
    markdown = to_markdown(rows, missing, args.budget_seconds)
    if args.markdown:
        args.markdown.write_text(markdown, encoding="utf-8")
    if not args.csv and not args.markdown:
        print(markdown, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
