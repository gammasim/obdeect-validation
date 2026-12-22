"""Copy the small, reviewable part of a validation run into reports/ and write its README.md.

Keeps verdicts, metrics, details and figures; drops photon files, simulator
output, logs and generated model configurations. README.md is the entry point of
a report: overview table, then one section per validation step with each case's
verdict, headline numbers and figures (layout in scripts/report_layout.json).
Performance comes last, after "Scope and limits", with its own overview table and its
cases in a fixed order (layout step 'appendix' and 'case_order').

Hand-written text goes into blocks of README.md and is kept when it is rewritten:

    <!-- notes:intro -->        run, versions, result in words
    <!-- notes:<step key> -->   findings for one step (stream, sources, ...)
    <!-- notes:end -->          limits, scope
    <!-- /notes -->             closes each block

A collection replaces the report: case directories and run files of an earlier collection
into the same directory are removed first (README.md and its notes are kept). Cases of a
separate run (e.g. performance) are added with --add; they are listed in report_only.json
and shown as REPORT ONLY. A report-only case keeps its verdict from the run (verdict.json in its
directory: status, gated checks with actual values and limits, what is missing); a case with gated
checks, or BLOCKED / ERROR / FAIL, shows that status instead of REPORT ONLY. The README shows only
the cases of summary.json and that list.

    python scripts/collect_report.py results/full-integrated reports/VERSION/full
    python scripts/collect_report.py --add results/perf reports/VERSION/full
    python scripts/collect_report.py --camera results/camera
    python scripts/collect_report.py --elements results/run reports/VERSION/elements \
        [--null-run results/null] [--injection-run results/injection]
"""

import argparse
import fnmatch
import json
import re
import shutil
import string
from pathlib import Path

KEEP_NAMES = {"metrics.json", "details.json"}
KEEP_SUFFIXES = {".png", ".svg"}
TOP_LEVEL = ("summary.json", "junit.xml", "report.html")
REPORT_ONLY = "report_only.json"
VERDICT = "verdict.json"
VERDICT_KEYS = (
    "name",
    "status",
    "metrics",
    "missing",
    "missing_inputs",
    "missing_modules",
    "reason",
    "error",
    "metric_error",
)
MAX_BYTES = 2_000_000
LAYOUT = Path(__file__).with_name("report_layout.json")
NOTES = re.compile(r"<!-- notes:([\w-]+) -->\n(.*?)<!-- /notes -->", re.DOTALL)
MISSING = "–"


def collect(
    run: Path, report: Path, add: bool = False, camera: bool = False
) -> list[Path]:
    """Copy a run into a report. Without add, the report is replaced (stale case directories
    and run files removed, README.md kept); with add, the run's cases are added as report-only
    cases and recorded in report_only.json."""
    copied = []
    report.mkdir(parents=True, exist_ok=True)
    if add:
        run_cases = {
            case["id"]: case
            for case in _read_json(run / "summary.json").get("cases", [])
            if isinstance(case, dict) and "id" in case
        }
        listed = set(_read_json(report / REPORT_ONLY).get("cases", []))
        listed.update(path.parent.name for path in run.glob("*/metrics.json"))
        listed.update(run_cases)
        (report / REPORT_ONLY).write_text(
            json.dumps({"cases": sorted(listed)}, indent=2) + "\n", encoding="utf-8"
        )
        for case_id, case in run_cases.items():
            target = report / case_id
            target.mkdir(parents=True, exist_ok=True)
            verdict = {key: case[key] for key in VERDICT_KEYS if key in case}
            (target / VERDICT).write_text(
                json.dumps(verdict, indent=2) + "\n", encoding="utf-8"
            )
            copied.append(target / VERDICT)
    else:
        for path in report.iterdir():
            if path.is_dir():
                shutil.rmtree(path)
            elif path.name in (*TOP_LEVEL, REPORT_ONLY) or (
                camera and path.name == "container.json"
            ):
                path.unlink()
        for name in ("summary.json", "container.json") if camera else TOP_LEVEL:
            if (run / name).is_file():
                shutil.copy2(run / name, report / name)
                copied.append(report / name)
    paths = run.glob("camera.*/metrics.json") if camera else run.rglob("*")
    for path in sorted(paths):
        relative = path.relative_to(run)
        if (
            not path.is_file()
            or "cfg" in relative.parts
            or path.stat().st_size > MAX_BYTES
        ):
            continue
        if camera or path.name in KEEP_NAMES or path.suffix in KEEP_SUFFIXES:
            target = report / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, target)
            copied.append(target)
    return copied


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}


def _case_layout(layout: dict, case_id: str) -> dict:
    cases = layout["cases"]
    if case_id in cases:
        return cases[case_id]
    for pattern, entry in cases.items():
        if fnmatch.fnmatchcase(case_id, pattern):
            return entry
    return {}


def _step_of(layout: dict, case_id: str) -> dict:
    """Step of a case: a step listing the case in 'cases' (patterns) wins over id prefixes."""
    for step in layout["steps"]:
        if any(fnmatch.fnmatchcase(case_id, p) for p in step.get("cases", [])):
            return step
    for step in layout["steps"]:
        if "prefix" in step and case_id.startswith(step["prefix"]):
            return step
    return {"key": "other", "title": "Other cases", "intro": ""}


def format_row(template: str, values: dict) -> str:
    """Fill a format string with case values (metrics, and details fields such as
    {showers[0][zenith_deg]}); a missing or wrong-typed value gives '–'."""
    fields = [name for _, name, _, _ in string.Formatter().parse(template) if name]
    if any(values.get(re.split(r"[.\[]", name)[0]) is None for name in fields):
        return MISSING
    try:
        return template.format(**values)
    except ValueError, TypeError, KeyError, IndexError:
        return MISSING


def _values(case_dir: Path) -> dict:
    """Values for the layout templates: details.json fields, overridden by metrics.json."""
    return {
        **_read_json(case_dir / "details.json"),
        **_read_json(case_dir / "metrics.json"),
    }


def _anchor(case_id: str) -> str:
    return case_id.replace(".", "-")


def _figures(case_dir: Path, entry: dict, report: Path) -> list[str]:
    """Markdown of the case figures: listed ones with captions, files listed under
    'links' as links only, then any other figure."""
    lines, shown = [], set()

    def link(path: Path) -> str:
        return path.relative_to(report).as_posix()

    for figure in entry.get("figures", []):
        if (case_dir / figure["file"]).is_file():
            path = case_dir / figure["file"]
            shown.add(path)
            lines += [
                f"![{figure['caption']}]({link(path)})",
                "",
                f"*{figure['caption']}*",
                "",
            ]
    if "links" in entry:
        linked = sorted(
            {
                path
                for pattern in entry["links"]["files"]
                for path in case_dir.glob(pattern)
            }
        )
        shown.update(linked)
        if linked:
            names = " · ".join(
                f"[{p.relative_to(case_dir)}]({link(p)})" for p in linked
            )
            lines += [f"{entry['links']['label']}: {names}", ""]
    others = [
        path
        for path in sorted(case_dir.rglob("*"))
        if path.suffix in KEEP_SUFFIXES and path not in shown
    ]
    if others:
        lines += ["Other figures:", ""]
        lines += [f"![{path.stem}]({link(path)})" for path in others]
        lines.append("")
    return lines


def _checks(case: dict) -> str:
    metrics = case.get("metrics", [])
    passed = sum(1 for metric in metrics if metric.get("status") == "PASS")
    failed = [metric["metric"] for metric in metrics if metric.get("status") != "PASS"]
    text = f"{passed}/{len(metrics)} gated checks pass"
    if failed:
        text += "; failed: " + ", ".join(f"`{name}`" for name in failed)
    if case.get("missing") or case.get("missing_inputs") or case.get("missing_modules"):
        missing = (
            case.get("missing", [])
            + case.get("missing_inputs", [])
            + case.get("missing_modules", [])
        )
        text += "; missing: " + ", ".join(f"`{name}`" for name in missing)
    return text


def _notes(notes: dict, key: str) -> list[str]:
    return [
        f"<!-- notes:{key} -->",
        notes.get(key, "").rstrip("\n"),
        "<!-- /notes -->",
        "",
    ]


def _report_only_case(case_id: str, verdict: dict) -> dict:
    """A report-only case from its run verdict: its status, or REPORT ONLY when it has no gated
    checks and completed (blocked, failed and errored cases always show their status)."""
    gated = bool(verdict.get("metrics"))
    status = verdict.get("status", "UNKNOWN")
    if not gated and status not in ("BLOCKED", "ERROR", "FAIL"):
        status = "REPORT ONLY"
    return {**verdict, "id": case_id, "status": status, "report_only": True}


def _gated_table(case: dict) -> list[str]:
    """Markdown table of the gated checks of a report-only case: actual value and limit."""
    lines = ["| Gated check | Actual | Limit | Verdict |", "|---|---|---|---|"]
    for check in case["metrics"]:
        actual = check.get("actual")
        actual = (
            MISSING
            if actual is None
            else f"{actual:.4g}"
            if isinstance(actual, float)
            else str(actual)
        )
        limit = describe_limit(check)
        lines.append(
            f"| `{check['metric']}` | {actual} | {limit} | {check.get('status', MISSING)} |"
        )
    return lines + [""]


def _labelled_checks(case: dict, entry: dict, step: dict, metrics: dict) -> list[str]:
    """Checks of an appendix case in words: the checks named in the entry's 'check_labels'
    (label, measured value, result), and one line for the bookkeeping checks (patterns in the
    step's 'bookkeeping_checks': runs completed, repetitions)."""
    labels = entry.get("check_labels", {})
    patterns = step.get("bookkeeping_checks", [])
    checks = case.get("metrics", [])
    bookkeeping = [
        c
        for c in checks
        if c["metric"] not in labels
        and any(fnmatch.fnmatchcase(c["metric"], p) for p in patterns)
    ]
    lines = []
    missing = (
        case.get("missing", [])
        + case.get("missing_inputs", [])
        + case.get("missing_modules", [])
    )
    if missing:
        lines += [
            "Not run, missing: " + ", ".join(f"`{name}`" for name in missing) + ".",
            "",
        ]
    shown = [c for c in checks if c not in bookkeeping]
    if shown:
        lines += ["| Check | Measured | Result |", "|---|---|---|"]
        for check in shown:
            label = labels.get(check["metric"], {"label": f"`{check['metric']}`"})
            value = (
                format_row(label.get("value", ""), metrics) if "value" in label else ""
            )
            if not value or value == MISSING:
                value = str(check.get("actual", MISSING))
            lines.append(
                f"| {label['label']} | {value} | {check.get('status', MISSING)} |"
            )
        lines.append("")
    if bookkeeping:
        failed = [c["metric"] for c in bookkeeping if c.get("status") != "PASS"]
        text = (
            f"All runs completed with their repetitions ({len(bookkeeping)} checks)."
            if not failed
            else "Runs that did not complete: "
            + ", ".join(f"`{m}`" for m in failed)
            + "."
        )
        lines += [text, ""]
    return lines


def _cell(column: dict, key: str, metrics: dict) -> str:
    """Value of one table cell: the column metric with {row} replaced by the row key. A column
    without 'format' shows the value as it is (flags); a number column shows '–' for other types."""
    value = metrics.get(column["metric"].format(row=key))
    if value is None:
        return MISSING
    if "format" not in column:
        return str(value)
    if isinstance(value, bool) or not isinstance(value, int | float):
        return MISSING
    return format(value, column["format"])


def _table(table: dict, metrics: dict) -> list[str]:
    """Markdown table of a layout 'tables' entry: one line per row, columns from metric names
    with {row} filled in. A missing value gives '–'; a row or column without any value is left out."""
    columns, rows = table["columns"], table["rows"]
    grid = [[_cell(column, row["key"], metrics) for column in columns] for row in rows]
    # A column without any value (a metric this run does not write) is left out.
    keep = [
        i for i in range(len(columns)) if any(cells[i] != MISSING for cells in grid)
    ]
    lines = []
    for row, cells in zip(rows, grid, strict=True):
        cells = [cells[i] for i in keep]
        if any(cell != MISSING for cell in cells):
            lines.append(f"| {row['label']} | " + " | ".join(cells) + " |")
    if not lines:
        return []
    header = [table["row_label"]] + [columns[i]["label"] for i in keep]
    return [
        "| " + " | ".join(header) + " |",
        "|" + "---|" * len(header),
        *lines,
        "",
    ]


def _headline(entry: dict, metrics: dict) -> str:
    """Comma-separated parts of the headline; parts with a missing metric are left out."""
    if "headline" in entry:
        parts = [format_row(part, metrics) for part in entry["headline"].split(", ")]
        return ", ".join(part for part in parts if part != MISSING) or MISSING
    rows = entry.get("rows", [])
    if not rows:
        return MISSING
    value = format_row(rows[0]["text"], metrics)
    return f"{rows[0]['label']}: {value}" if value != MISSING else MISSING


def _gated_headline(case: dict) -> str:
    """Headline of a case without a layout entry: its gated checks that pass, in words."""
    metrics = case.get("metrics", [])
    if not metrics:
        return MISSING
    passed = sum(1 for metric in metrics if metric.get("status") == "PASS")
    return f"{passed}/{len(metrics)} gated checks pass"


def _title(entry: dict, case: dict, step: dict) -> str:
    """Layout title; {suffix} is the case id without its step prefix (e.g. lst-7.0.0)."""
    if "title" in entry:
        return entry["title"].format(
            suffix=case["id"].removeprefix(step.get("prefix", ""))
        )
    return case.get("name") or case["id"]


def _ordered(step: dict, cases: list[dict]) -> list[dict]:
    """Cases of a step in the order of its 'case_order' patterns; unmatched cases follow in run order."""
    patterns = step.get("case_order", [])

    def rank(case: dict) -> int:
        for index, pattern in enumerate(patterns):
            if fnmatch.fnmatchcase(case["id"], pattern):
                return index
        return len(patterns)

    return sorted(cases, key=rank)


def _counts(cases: list[dict]) -> str:
    statuses = [case.get("status", "UNKNOWN") for case in cases]
    return ", ".join(
        f"{statuses.count(status)} {status}" for status in sorted(set(statuses))
    )


def _overview(
    numbered: list, layout: dict, report: Path, step_column: bool
) -> list[str]:
    """Overview table of (number, step, cases): one line per case, linked to its section."""
    header = (
        "| Step | Kind | Case | Headline | Verdict |"
        if step_column
        else "| Case | Headline | Verdict |"
    )
    lines = [header, "|---" * header.count("|", 1) + "|"]
    for number, step, cases in numbered:
        for case in cases:
            entry = _case_layout(layout, case["id"])
            metrics = _values(report / case["id"])
            cells = [
                f"[{_title(entry, case, step)}](#{_anchor(case['id'])})",
                _headline(entry, metrics) if entry else _gated_headline(case),
                case.get("status", MISSING),
            ]
            if step_column:
                cells.insert(0, f"{number}. {step['title']}")
                cells.insert(1, step.get("kind", MISSING))
            lines.append("| " + " | ".join(cells) + " |")
    return lines + [""]


def _host(report: Path, cases: list[dict]) -> str | None:
    """Host description of the first case whose details carry one (host or host_info)."""
    for case in cases:
        details = _read_json(report / case["id"] / "details.json")
        for key in ("host", "host_info"):
            host = details.get(key)
            if isinstance(host, dict) and host.get("host"):
                return host["host"]
    return None


def _step_section(
    number: int,
    step: dict,
    cases: list[dict],
    layout: dict,
    report: Path,
    notes: dict,
    current: bool,
) -> list[str]:
    """One step: title, intro, notes, then each case with its headline numbers and figures. An
    appendix step (performance) starts with its own overview table."""
    lines = [f"## {number}. {step['title']}", ""]
    if step.get("kind"):
        lines += [f"**Kind of test:** {step['kind']}.", ""]
    lines += [step.get("intro", ""), ""]
    if step.get("appendix"):
        host = _host(report, cases)
        if host:
            lines += [f"Host: {host}", ""]
        lines = [f'<a id="step-{step["key"]}"></a>', "", *lines]
    lines += _notes(notes, step["key"])
    if step.get("appendix"):
        lines += _overview([(number, step, cases)], layout, report, step_column=False)
    for case in cases:
        case_dir = report / case["id"]
        metrics = _values(case_dir)
        entry = _case_layout(layout, case["id"])
        lines += [
            f'<a id="{_anchor(case["id"])}"></a>',
            "",
            f"### {_title(entry, case, step)} — {case.get('status', MISSING)}",
            "",
        ]
        if (
            case.get("name")
            and case["name"] != _title(entry, case, step)
            and not step.get("appendix")
        ):
            lines += [f"Case: {case['name']}", ""]
        if entry.get("description"):
            lines += [entry["description"], ""]
        rows = [
            (row["label"], format_row(row["text"], metrics))
            for row in entry.get("rows", [])
        ]
        if step.get(
            "appendix"
        ):  # performance runs differ in what they measure: no empty rows
            rows = [(label, value) for label, value in rows if value != MISSING]
        if rows:
            lines += ["| Quantity | Value |", "|---|---|"]
            lines += [f"| {label} | {value} |" for label, value in rows]
            lines.append("")
        for table in entry.get("tables", []):
            lines += _table(table, metrics)
        files = [
            f"[{name}]({case['id']}/{name})"
            for name in ("metrics.json", "details.json")
            if (case_dir / name).is_file()
        ]
        if step.get("appendix"):
            # In words, with a notes block per case for the analysis of its numbers.
            lines += _labelled_checks(case, entry, step, metrics)
            lines += _notes(notes, _anchor(case["id"]))
            lines += [f"Data: `{case['id']}` · " + " · ".join(files), ""]
        else:
            if case.get("report_only") and case.get("metrics"):
                lines += _gated_table(case)
            lines += [f"`{case['id']}`: {_checks(case)}. " + " · ".join(files), ""]
        lines += _figures(case_dir, entry, report)
        if current and entry.get("differences"):
            text = format_row(entry["differences"], metrics)
            if text != MISSING:
                lines += [f"> **Expected differences.** {text}", ""]
    return lines


def render_readme(report: Path, layout: dict, notes: dict) -> str:
    """Return README.md of a report directory from summary.json and the case directories.

    Validation steps come first (overview table, reading guide, one section per step, scope and
    limits). Steps marked 'appendix' in the layout (performance) follow at the bottom, each with
    its own overview table; their cases are not in the validation overview or result count.
    """
    summary = _read_json(report / "summary.json")
    cases = list(summary.get("cases", []))
    # Case directories from a separate run (e.g. performance) are shown as report only.
    # Cases of a separate run added with --add (report_only.json); other directories are ignored.
    known = {case["id"] for case in cases}
    cases += [
        _report_only_case(case_id, _read_json(report / case_id / VERDICT))
        for case_id in _read_json(report / REPORT_ONLY).get("cases", [])
        if case_id not in known and (report / case_id).is_dir()
    ]
    steps = []
    for case in cases:
        step = _step_of(layout, case["id"])
        if step not in steps:
            steps.append(step)
    order = [step["key"] for step in layout["steps"]]
    # Appendix steps (performance) last, after every validation step and "Other cases".
    steps.sort(
        key=lambda step: (
            bool(step.get("appendix")),
            order.index(step["key"]) if step["key"] in order else len(order),
        )
    )
    numbered = [
        (
            number,
            step,
            _ordered(step, [c for c in cases if _step_of(layout, c["id"]) == step]),
        )
        for number, step in enumerate(steps, start=1)
    ]
    validation = [item for item in numbered if not item[1].get("appendix")]
    appendix = [item for item in numbered if item[1].get("appendix")]

    edition = report.parent.name if report.name == "full" else report.name
    lines = [f"# {layout['title']}, {edition}", ""]
    lines += _notes(notes, "intro")
    counts = _counts([case for _, _, step_cases in validation for case in step_cases])
    result = (
        f"**Result: {counts or 'no cases'}** (suite `{summary.get('suite', MISSING)}`, "
        f"status {summary.get('status', MISSING)}). Each case below shows what is compared, "
        "its headline numbers and figures; all metrics are in the case's `metrics.json`, "
        "limits and settings in `details.json`."
    )
    lines += [result, ""]
    for number, step, step_cases in appendix:
        lines += [
            (
                f"[{number}. {step['title']}](#step-{step['key']}) "
                f"is at the bottom: {_counts(step_cases)}."
            ),
            "",
        ]
    lines += _overview(validation, layout, report, step_column=True)

    # The reading guide and the expected-differences texts describe the figures and the cases
    # from layout["since"] on; older reports get a short note instead.
    version = (
        ((summary.get("provenance") or {}).get("distributions") or {}).get("obdeect")
        or {}
    ).get("version")
    if report.name == "full":
        current = version != "0.8.1.dev27+g7544a7978"
    else:
        current = report.name >= layout.get("since", "")
    if current and layout.get("reading_guide"):
        lines += ["## How to read this report", ""]
        guide = layout["reading_guide"]
        for item, following in zip(guide, [*guide[1:], ""], strict=True):
            # Paragraphs are separated by a blank line; list items stay together.
            in_list = item.startswith("- ") and following.startswith("- ")
            lines += [item] if in_list else [item, ""]
    elif layout.get("before_since"):
        lines += [layout["before_since"], ""]

    for number, step, step_cases in validation:
        lines += _step_section(number, step, step_cases, layout, report, notes, current)
    lines += ["## Scope and limits", ""]
    lines += _notes(notes, "end")
    for number, step, step_cases in appendix:
        lines += _step_section(number, step, step_cases, layout, report, notes, current)
    return "\n".join(lines).rstrip("\n") + "\n"


def read_notes(readme: Path) -> dict:
    """Hand-written blocks of an existing README.md, by key."""
    if not readme.is_file():
        return {}
    return {
        key: text for key, text in NOTES.findall(readme.read_text(encoding="utf-8"))
    }


def write_readme(report: Path, layout_path: Path = LAYOUT) -> Path:
    layout = _read_json(layout_path)
    readme = report / "README.md"
    readme.write_text(
        render_readme(report, layout, read_notes(readme)), encoding="utf-8"
    )
    return readme


def write_camera_readme(report: Path, run: Path | None = None) -> Path:
    """Write a compact case overview with details only for checks that did not pass."""
    summary = _read_json(report / "summary.json")
    version = (summary.get("provenance") or {}).get("distributions") or {}
    version = (version.get("obdeect") or {}).get("version") or MISSING
    cases = summary.get("cases", [])
    lines = [
        f"# Camera validation — obdeect {version}",
        "",
        f"Suite `{summary.get('suite', MISSING)}`: {summary.get('status', MISSING)}.",
        "",
        "| Case | Result |",
        "|---|---|",
    ]
    for case in cases:
        lines.append(f"| `{case['id']}` | {case.get('status', MISSING)} |")
    failures = [case for case in cases if case.get("status") != "PASS"]
    if failures:
        lines += ["", "## Non-passing cases", ""]
    for case in failures:
        lines += [f"### {case['id']} — {case.get('status', MISSING)}", ""]
        for check in case.get("metrics", []):
            if check.get("status") != "PASS":
                fields = [
                    f"{key}: {check[key]}"
                    for key in ("actual", "expected", "atol")
                    if key in check
                ]
                lines.append(
                    f"- `{check['metric']}`: {check.get('status', MISSING)}"
                    + (f" ({', '.join(fields)})" if fields else "")
                )
        for key in (
            "reason",
            "error",
            "metric_error",
            "missing",
            "missing_inputs",
            "missing_modules",
        ):
            if case.get(key):
                lines.append(f"- {key}: {case[key]}")
        for step in case.get("steps", []):
            if step.get("returncode") not in (None, 0):
                lines.append(
                    f"- Step `{step.get('name', MISSING)}` returned {step['returncode']}."
                )
            if step.get("error"):
                lines.append(f"- Step error: {step['error']}")
        details = _read_json((run or report) / case["id"] / "details.json")
        if details.get("blocked"):
            lines.append(f"- {details['blocked']}")
        lines.append("")
    readme = report / "README.md"
    readme.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    return readme


COVERAGE = Path(__file__).resolve().parents[1] / "fixtures" / "plan-coverage.json"
PLAN_ID = re.compile(r"\b[A-Z]{2,4}-[A-Z]{2,4}-[0-9]{2}\b")
LEADING_IDS = re.compile(
    r"^((?:[A-Z]{2,4}-[A-Z]{2,4}-[0-9]{2})(?:[ /,&]+[A-Z]{2,4}-[A-Z]{2,4}-[0-9]{2})*)"
)
GATED_STATUSES = ("PASS", "FAIL", "UNDERPOWERED", "ERROR", "BLOCKED")
WORST_FIRST = ("ERROR", "BLOCKED", "FAIL", "UNDERPOWERED", "REC-only", "other", "PASS")
SIGN_OFF = "Validator (MC team): ____  Date: ____"


def _elements(layout: dict, case_id: str) -> list[str]:
    """Elements of a case: elements of the first layout rule whose pattern matches."""
    for rule in layout["element_rules"]:
        if fnmatch.fnmatchcase(case_id, rule["pattern"]):
            return rule["elements"]
    return []


def _stage(layout: dict, case_id: str) -> str:
    """Stage of a case: its second id component if that is a stage token, else the first
    matching stage rule, else '-' (unstaged)."""
    parts = case_id.split(".")
    if len(parts) > 1 and parts[1] in layout["stage_tokens"]:
        return layout["stage_tokens"][parts[1]]
    for rule in layout["stage_rules"]:
        if fnmatch.fnmatchcase(case_id, rule["pattern"]):
            return rule["stage"]
    return "-"


def _verdict(case: dict) -> str:
    """Verdict used in the counts: a case whose checks are all record-only is REC-only."""
    metrics = case.get("metrics", [])
    status = case.get("status", "UNKNOWN")
    if status == "PASS" and metrics and all(m.get("status") == "REC" for m in metrics):
        return "REC-only"
    return status if status in GATED_STATUSES else "other"


def _test_ids(case: dict) -> list[str]:
    """Plan test ids at the start of the case name ('LST-IMP-01: mirror list ...')."""
    match = LEADING_IDS.match(case.get("name", ""))
    return PLAN_ID.findall(match.group(1)) if match else []


def _text(value) -> str:
    if value is None:
        return MISSING
    if isinstance(value, dict):
        return "; ".join(f"{key} {item}" for key, item in value.items())
    return str(value)


def _num(value) -> str:
    if value is None:
        return MISSING
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def describe_limit(check: dict) -> str:
    """The limit of one check as text: ``0 ± 0.01``, ``≤ 2``, ``[0.001, 1]``, ``±0.02 (G-EQ)``."""
    if "equivalence" in check:
        eq = check["equivalence"]
        reference = eq.get("reference", 0)
        centre = f"{reference:g} " if reference else ""
        return f"{centre}±{eq['margin']:g} (G-EQ)"
    if "record" in check:
        return "record only"
    if "expected" in check:
        return f"{check['expected']:g} ± {check['atol']:g}"
    if "min" in check and "max" in check:
        return f"[{check['min']:g}, {check['max']:g}]"
    if "min" in check:
        return f"≥ {check['min']:g}"
    return f"≤ {check['max']:g}"


def _check_row(check: dict) -> tuple[str, str, str, str]:
    """Gate, value (± standard error), margin and verdict of one check."""
    if "equivalence" in check:
        margin = f"±{check['equivalence']['margin']:g}"
        value = f"{_num(check.get('actual'))} ± {_num(check.get('se'))}"
        return "G-EQ", value, margin, check.get("status", MISSING)
    if "record" in check:
        return "REC", _num(check.get("actual")), MISSING, "REC"
    return (
        "tolerance",
        _num(check.get("actual")),
        describe_limit(check),
        check.get("status", MISSING),
    )


def _equivalence_count(cases: list[dict]) -> int:
    return sum(
        1
        for case in cases
        for check in case.get("metrics", [])
        if "equivalence" in check
    )


def _plan_results(plan_rows: list[dict], cases: list[dict]) -> dict[str, tuple]:
    """Plan id -> (result, case ids). Result: PASS if a case naming the id passes, else the
    worst verdict of those cases, or 'not implemented' when no case names the id."""
    by_id: dict[str, list[dict]] = {}
    for case in cases:
        for test_id in set(PLAN_ID.findall(case.get("name", ""))):
            by_id.setdefault(test_id, []).append(case)
    results = {}
    for row in plan_rows:
        matched = by_id.get(row["id"], [])
        verdicts = {_verdict(case) for case in matched}
        if not matched:
            result = "not implemented"
        elif "PASS" in verdicts:
            result = "PASS"
        else:
            result = next((v for v in WORST_FIRST if v in verdicts), "other")
        results[row["id"]] = (result, [case["id"] for case in matched])
    return results


def _copy_case(run: Path, case_id: str, target: Path) -> None:
    """Copy metrics, details and figures of one case (as the full report does)."""
    source = run / case_id
    if not source.is_dir():
        return
    for path in sorted(source.rglob("*")):
        relative = path.relative_to(source)
        if (
            not path.is_file()
            or "cfg" in relative.parts
            or path.stat().st_size > MAX_BYTES
        ):
            continue
        if path.name in KEEP_NAMES or path.suffix in KEEP_SUFFIXES:
            (target / relative).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, target / relative)


def _meta(run: Path, summary: dict, container: dict) -> list[str]:
    """Scope and versions: obdeect commit, simtools, sim_telarray reference composition and
    model version (container.json, falling back to the summary provenance)."""
    prov = summary.get("provenance") or {}
    obdeect = container.get("obdeect")
    if isinstance(obdeect, dict):
        obdeect_text = f"{obdeect.get('version', MISSING)} (commit {obdeect.get('commit', MISSING)})"
    else:
        version = ((prov.get("distributions") or {}).get("obdeect") or {}).get(
            "version"
        )
        obdeect_text = f"{version or MISSING} (commit {MISSING})"
    reference = container.get("reference_sim_telarray") or (
        container.get("sim_telarray") or {}
    ).get("reference_direct")
    models = container.get("simulation_models", MISSING)
    productions = re.search(r"productions/([\w.]+)", str(models))
    model_version = (
        productions.group(1) if productions else summary.get("model_version", MISSING)
    )
    git = ", ".join(
        f"`{item.get('path')}` {str(item.get('head'))[:12]}"
        for item in prov.get("git", [])
        if isinstance(item, dict)
    )
    return [
        f"- Run `{run.name}`: suite `{summary.get('suite', MISSING)}`, status {summary.get('status', MISSING)}.",
        f"- obdeect: {obdeect_text}.",
        f"- simtools: {_text(container.get('simtools'))}.",
        f"- sim_telarray reference (composition): {_text(reference)}.",
        f"- Simulation models: {models}; model version {model_version}.",
        f"- Platform {prov.get('platform', MISSING)}, Python {prov.get('python', MISSING)}, runner {prov.get('runner_version', MISSING)}.",
        f"- Git heads: {git or MISSING}.",
        "",
    ]


def _case_summary_row(case: dict, layout: dict, case_dir: Path) -> list[str]:
    checks = case.get("metrics", [])
    gated = [check for check in checks if "record" not in check]
    recorded = [check for check in checks if "record" in check]
    rows = [_check_row(check) for check in gated]
    gates = ", ".join(sorted({row[0] for row in rows})) or MISSING
    values = "; ".join(
        f"`{c['metric']}` {r[1]}" for c, r in zip(gated, rows, strict=True)
    )
    margins = "; ".join(row[2] for row in rows) or MISSING
    rec = "; ".join(
        f"`{c['metric']}` = {_num(c.get('actual'))} ({c.get('reason', MISSING)})"
        for c in recorded
    )
    details = _read_json(case_dir / "details.json")
    return [
        ", ".join(_test_ids(case)) or MISSING,
        f"[{case['id']}](#{_anchor(case['id'])})",
        layout["stages"].get(_stage(layout, case["id"]), MISSING),
        details.get("reference_class", MISSING),
        gates,
        values or MISSING,
        margins,
        _verdict(case),
        rec or MISSING,
    ]


def _problems(case: dict) -> list[str]:
    lines = []
    for key in (
        "reason",
        "error",
        "metric_error",
        "missing",
        "missing_inputs",
        "missing_modules",
    ):
        if case.get(key):
            lines.append(f"- {key}: {_text(case[key])}")
    return lines


def _case_section(case: dict, layout: dict, report: Path, notes: dict) -> list[str]:
    """Per-case section of an element report: checks, problems, notes and figures."""
    entry = _case_layout(layout, case["id"])
    case_dir = report / case["id"]
    details = _read_json(case_dir / "details.json")
    lines = [
        f'<a id="{_anchor(case["id"])}"></a>',
        "",
        f"### {_title(entry, case, {})} — {_verdict(case)}",
        "",
        (
            f"Case `{case['id']}` · stage {layout['stages'].get(_stage(layout, case['id']), MISSING)}"
            f" · reference class {details.get('reference_class', MISSING)}"
        ),
        "",
    ]
    if entry.get("description"):
        lines += [entry["description"], ""]
    checks = case.get("metrics", [])
    if checks:
        lines += [
            "| Check | Gate | Value ± se | Margin | Verdict |",
            "|---|---|---|---|---|",
        ]
        for check in checks:
            gate, value, margin, verdict = _check_row(check)
            if gate == "REC":
                verdict = f"REC: {check.get('reason', MISSING)}"
            lines.append(
                f"| `{check['metric']}` | {gate} | {value} | {margin} | {verdict} |"
            )
        lines.append("")
    lines += _problems(case)
    if _problems(case):
        lines.append("")
    lines += _notes(notes, _anchor(case["id"]))
    lines += _figures(case_dir, entry, report)
    files = [
        f"[{name}]({case['id']}/{name})"
        for name in ("metrics.json", "details.json")
        if (case_dir / name).is_file()
    ]
    if files:
        lines += [" · ".join(files), ""]
    return lines


def _variant_cases(cases: list[dict], layout: dict, element: str | None) -> list[dict]:
    """Cases of a variant run (null or injection) that belong to an element; all for overall."""
    return [
        case
        for case in cases
        if element is None or element in _elements(layout, case["id"])
    ]


def _variant_lines(
    null_cases: list[dict] | None,
    injection_cases: list[dict] | None,
    layout: dict,
    element: str | None,
) -> list[str]:
    lines = ["## Null test", ""]
    if null_cases is None:
        lines += ["No null run given (`--null-run`).", ""]
    else:
        cases = _variant_cases(null_cases, layout, element)
        lines += ["Reference compared with itself: every gate must pass.", ""]
        if cases:
            lines += ["| Case | Null verdict |", "|---|---|"]
            lines += [f"| `{c['id']}` | {_verdict(c)} |" for c in cases]
            lines.append("")
        else:
            lines += ["No null cases for this element.", ""]
    lines += ["## Injection test", ""]
    if injection_cases is None:
        lines += ["No injection run given (`--injection-run`).", ""]
    else:
        cases = _variant_cases(injection_cases, layout, element)
        lines += [
            "Deliberate error injected into obdeect: the gate must detect it.",
            "",
        ]
        if cases:
            lines += [
                "| Case | Status | Gated status | Sensitivity |",
                "|---|---|---|---|",
            ]
            for case in cases:
                lines.append(
                    f"| `{case['id']}` | {case.get('status', MISSING)} | "
                    f"{case.get('gated_status', MISSING)} | {case.get('sensitivity', MISSING)} |"
                )
            lines.append("")
        else:
            lines += ["No injection cases for this element.", ""]
    return lines


def _element_readme(
    element: dict,
    edition: str,
    members: list[dict],
    plan_rows: list[dict],
    results: dict,
    report: Path,
    layout: dict,
    notes: dict,
    meta: list[str],
    null_cases: list[dict] | None,
    injection_cases: list[dict] | None,
) -> str:
    key = element["key"]
    lines = [f"# {element['title']}, {edition}", ""]
    lines += _notes(notes, "intro")
    lines += ["## Scope and versions", ""]
    lines += meta
    lines += [
        f"Plan test IDs of this element: {len(plan_rows)}; cases in this run: {len(members)}.",
        "",
        "## Summary",
        "",
    ]
    if members:
        lines += [
            "| Test ID | Case | Stage | Reference | Gate | Value ± se | Margin | Verdict | Recorded only |",
            "|---|---|---|---|---|---|---|---|---|",
        ]
        for case in members:
            cells = _case_summary_row(case, layout, report / case["id"])
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")
    else:
        lines += ["No cases of this element in the run.", ""]
    lines += ["## Per-case results", ""]
    for case in members:
        lines += _case_section(case, layout, report, notes)
    lines += _variant_lines(null_cases, injection_cases, layout, key)
    lines += ["## Coverage gaps", ""]
    gaps = [
        (row, results[row["id"]])
        for row in plan_rows
        if results[row["id"]][0] != "PASS"
    ]
    if gaps:
        lines += [
            "Plan test IDs without a passing case (what a PASS does not cover is listed in the case notes):",
            "",
        ]
        lines += ["| Plan test | Stage | Result | Case(s) |", "|---|---|---|---|"]
        for row, (result, case_ids) in gaps:
            lines.append(
                f"| {row['id']} | {layout['stages'].get(row['stage'], row['stage'])} | "
                f"{result} | {', '.join(case_ids) or MISSING} |"
            )
        lines.append("")
    else:
        lines += ["None: every plan test of this element has a passing case.", ""]
    lines += ["## Scope and limits", ""]
    lines += _notes(notes, "end")
    lines += [SIGN_OFF, ""]
    return "\n".join(lines).rstrip("\n") + "\n"


def _detail(case: dict) -> str:
    parts = [
        f"`{c['metric']}` {c.get('status')}"
        for c in case.get("metrics", [])
        if c.get("status") not in ("PASS", "REC")
    ]
    parts += [line[2:] for line in _problems(case)]
    parts += [
        f"step `{step.get('name', MISSING)}` returned {step['returncode']}"
        for step in case.get("steps", [])
        if step.get("returncode") not in (None, 0)
    ]
    return "; ".join(parts) or MISSING


def _overall_readme(
    edition: str,
    cases: list[dict],
    layout: dict,
    plan_rows: list[dict],
    results: dict,
    meta: list[str],
    null_cases: list[dict] | None,
    injection_cases: list[dict] | None,
    notes: dict,
) -> str:
    verdicts = layout["coverage"]["verdicts"]
    alpha = layout["coverage"]["equivalence_alpha"]
    lines = [f"# Overall validation report, {edition}", ""]
    lines += _notes(notes, "intro")
    lines += ["## Versions and provenance", ""] + meta
    lines += ["## Verdicts per element", ""]
    header = ["Element", *verdicts, "Total"]
    lines += ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    element_rows = [
        (e["title"], [c for c in cases if e["key"] in _elements(layout, c["id"])])
        for e in layout["elements"]
    ]
    element_rows.append(
        (
            "Framework (shared, no element)",
            [c for c in cases if not _elements(layout, c["id"])],
        )
    )
    for label, group in element_rows:
        counts = {v: sum(1 for c in group if _verdict(c) == v) for v in verdicts}
        lines.append(
            "| "
            + " | ".join([label, *(str(counts[v]) for v in verdicts), str(len(group))])
            + " |"
        )
    lines += [
        "",
        "A case shown under several elements is counted under each of them.",
        "",
        "## Verdicts per stage",
        "",
    ]
    stages = list(layout["stages"])
    header = ["Stage", *verdicts, "Total"]
    lines += ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for stage in stages:
        group = [c for c in cases if _stage(layout, c["id"]) == stage]
        counts = {v: sum(1 for c in group if _verdict(c) == v) for v in verdicts}
        lines.append(
            "| "
            + " | ".join(
                [
                    layout["stages"][stage],
                    *(str(counts[v]) for v in verdicts),
                    str(len(group)),
                ]
            )
            + " |"
        )
    lines += [
        "",
        "## Coverage matrix",
        "",
        "Cell: plan test IDs with a PASS case / plan test IDs of the element and stage (`—`: none).",
        "",
    ]
    matrix_stages = [s for s in stages if s != "-"]
    lines += [
        "| Element | " + " | ".join(matrix_stages) + " |",
        "|---" * (len(matrix_stages) + 1) + "|",
    ]
    for element in layout["elements"]:
        cells = []
        for stage in matrix_stages:
            rows = [
                r
                for r in plan_rows
                if r["element"] == element["key"] and r["stage"] == stage
            ]
            passed = sum(1 for r in rows if results[r["id"]][0] == "PASS")
            cells.append(f"{passed}/{len(rows)}" if rows else "—")
        lines.append(f"| {element['title']} | " + " | ".join(cells) + " |")
    lines += ["", "## Open issues", ""]
    open_cases = [c for c in cases if _verdict(c) != "PASS"]
    if open_cases:
        lines += [
            "| Case | Elements | Stage | Verdict | Detail |",
            "|---|---|---|---|---|",
        ]
        for case in open_cases:
            elements = ", ".join(_elements(layout, case["id"])) or "framework"
            lines.append(
                f"| `{case['id']}` | {elements} | {layout['stages'].get(_stage(layout, case['id']), MISSING)} | "
                f"{_verdict(case)} | {_detail(case)} |"
            )
        lines.append("")
    else:
        lines += ["No open issues: every case passes.", ""]
    gaps = [r for r in plan_rows if results[r["id"]][0] != "PASS"]
    lines += [f"Plan test IDs without a PASS: {len(gaps)} of {len(plan_rows)}.", ""]
    n_eq = _equivalence_count(cases)
    lines += [
        "## Expected false failures (equivalence gates)",
        "",
        (
            f"{n_eq} equivalence gates x {alpha:g} = {n_eq * alpha:.1f} expected false FAIL verdicts. "
            f"Assumption: each equivalence gate is a 90 % interval test at alpha = {alpha:g}, so a comparison "
            "that is truly within its margin fails with probability alpha; gates are treated as independent, "
            "and the expected count is the sum over gates. UNDERPOWERED verdicts are not counted."
        ),
        "",
    ]
    lines += ["## Null and injection tests", ""]
    if null_cases is not None:
        passed = sum(1 for c in null_cases if _verdict(c) == "PASS")
        lines.append(
            f"Null run: {passed} of {len(null_cases)} cases PASS (expected all)."
        )
    else:
        lines.append("No null run given (`--null-run`).")
    if injection_cases is not None:
        detected = sum(1 for c in injection_cases if c.get("sensitivity") == "detected")
        missed = [c["id"] for c in injection_cases if c.get("sensitivity") == "missed"]
        lines.append(
            f"Injection run: {detected} of {len(injection_cases)} detected"
            + (f"; missed: {', '.join(f'`{m}`' for m in missed)}." if missed else ".")
        )
    else:
        lines.append("No injection run given (`--injection-run`).")
    lines += ["", "## Element reports", ""]
    lines += [f"- [{e['title']}]({e['key']}/README.md)" for e in layout["elements"]]
    lines += ["", "## Scope and limits", ""]
    lines += _notes(notes, "end")
    lines += [SIGN_OFF, ""]
    return "\n".join(lines).rstrip("\n") + "\n"


def write_element_reports(
    run: Path,
    out: Path,
    layout_path: Path = LAYOUT,
    coverage_path: Path = COVERAGE,
    null_run: Path | None = None,
    injection_run: Path | None = None,
) -> list[Path]:
    """Write <out>/overall/README.md and <out>/<element>/README.md (with the case figures)
    from a validation run; null and injection runs add their per-case results."""
    layout = _read_json(layout_path)
    summary = _read_json(run / "summary.json")
    container = _read_json(run / "container.json")
    cases = [c for c in summary.get("cases", []) if isinstance(c, dict) and "id" in c]
    plan = _read_json(coverage_path).get("elements", {})
    plan_rows = [
        {**row, "element": element} for element, rows in plan.items() for row in rows
    ]
    results = _plan_results(plan_rows, cases)
    null_cases = (
        _read_json(null_run / "summary.json").get("cases", []) if null_run else None
    )
    injection_cases = (
        _read_json(injection_run / "summary.json").get("cases", [])
        if injection_run
        else None
    )
    meta = _meta(run, summary, container)
    order = list(layout["stages"])
    written = []
    out.mkdir(parents=True, exist_ok=True)
    for element in layout["elements"]:
        key = element["key"]
        directory = out / key
        directory.mkdir(parents=True, exist_ok=True)
        readme = directory / "README.md"
        notes = read_notes(readme)
        for path in directory.iterdir():
            if path.is_dir():
                shutil.rmtree(path)
        members = sorted(
            (c for c in cases if key in _elements(layout, c["id"])),
            key=lambda c: (order.index(_stage(layout, c["id"])), c["id"]),
        )
        for case in members:
            _copy_case(run, case["id"], directory / case["id"])
        text = _element_readme(
            element,
            run.name,
            members,
            plan.get(key, []),
            results,
            directory,
            layout,
            notes,
            meta,
            _variant_cases(null_cases, layout, key) if null_cases is not None else None,
            _variant_cases(injection_cases, layout, key)
            if injection_cases is not None
            else None,
        )
        readme.write_text(text, encoding="utf-8")
        written.append(readme)
    directory = out / "overall"
    directory.mkdir(parents=True, exist_ok=True)
    readme = directory / "README.md"
    text = _overall_readme(
        run.name,
        cases,
        layout,
        plan_rows,
        results,
        meta,
        null_cases,
        injection_cases,
        read_notes(readme),
    )
    readme.write_text(text, encoding="utf-8")
    written.insert(0, readme)
    return written


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "paths",
        nargs="+",
        type=Path,
        help="RUN REPORT, RUN for camera, or REPORT for readme-only",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--add", action="store_true", help="add RUN as report-only cases")
    mode.add_argument(
        "--camera", action="store_true", help="collect a compact camera report"
    )
    mode.add_argument(
        "--readme-only", action="store_true", help="rewrite REPORT/README.md"
    )
    mode.add_argument(
        "--elements",
        action="store_true",
        help="write overall/README.md and one README.md per element (RUN OUT)",
    )
    parser.add_argument(
        "--null-run", type=Path, help="--elements: null-test run directory"
    )
    parser.add_argument(
        "--injection-run", type=Path, help="--elements: injection-test run directory"
    )
    parser.add_argument(
        "--coverage", type=Path, default=COVERAGE, help="--elements: plan-coverage.json"
    )
    args = parser.parse_args()
    if args.readme_only:
        print(write_readme(args.paths[0]))
        return
    if args.elements:
        if len(args.paths) != 2:
            parser.error("expected RUN OUT for --elements")
        run, out = args.paths
        for path in write_element_reports(
            run,
            out,
            coverage_path=args.coverage,
            null_run=args.null_run,
            injection_run=args.injection_run,
        ):
            print(path)
        return
    if args.camera and len(args.paths) == 1:
        run = args.paths[0]
        summary = _read_json(run / "summary.json")
        version = (
            ((summary.get("provenance") or {}).get("distributions") or {}).get(
                "obdeect"
            )
            or {}
        ).get("version")
        suite = summary.get("suite")
        if not isinstance(version, str) or not re.fullmatch(
            r"[a-zA-Z0-9][a-zA-Z0-9.+!-]*", version
        ):
            parser.error("camera run summary must record the installed obdeect version")
        if not isinstance(suite, str) or not re.fullmatch(
            r"camera(?:[.-][a-z0-9.-]+)?", suite
        ):
            parser.error("camera run summary must name a camera suite or case")
        report = Path(__file__).resolve().parents[1] / "reports" / version / suite
    elif len(args.paths) == 2:
        run, report = args.paths
    else:
        parser.error("expected RUN REPORT, or --camera RUN")
    if run.resolve() == report.resolve():
        parser.error("report must be separate from the run directory")
    if (
        args.camera
        and report.exists()
        and not report.name.startswith(("camera.", "camera-"))
        and report.name != "camera"
        and report.parent.name != "camera"
    ):
        parser.error("camera reports must not replace an existing non-camera archive")
    copied = collect(run, report, add=args.add, camera=args.camera)
    if args.camera:
        print(write_camera_readme(report, run))
        return
    write_readme(report)
    total = sum(path.stat().st_size for path in copied)
    print(json.dumps({"files": len(copied), "bytes": total}))


if __name__ == "__main__":
    main()
