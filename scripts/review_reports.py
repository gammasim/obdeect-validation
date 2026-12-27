#!/usr/bin/env python3
"""Write the review reports: reports/README.md and one page per category.

    python scripts/review_reports.py RUN [RUN ...] [--plan DIR] [--out reports]

RUN is an HTCondor run directory (gate/, null/, injection/); later runs replace earlier ones.
Test descriptions come from the validation plan, limits and numbers from the run results, method
texts from review_notes.md.
"""

import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from collect_report import _test_ids

from obdeect_validation.runner import load_case_file

PAGES = {
    "atmosphere": ("Atmosphere, site, night sky", ["atm", "nsb", "geo"]),
    "lstn": ("LST (LSTN-01; LSTN-02 and LSTS-01 named where different)", None),
    "mst-nectarcam": ("MST with NectarCam (MSTN)", None),
    "mst-flashcam": ("MST with FlashCam (MSTS)", None),
    "sst": ("SST (SSTS-01)", None),
    "calibration": ("Calibration devices", ["fl", "il", "las"]),
    "software": ("Software and computing", ["software"]),
}
TELESCOPE_SECTIONS = [
    "import",
    "optics",
    "camera",
    "trigger",
    "showers",
    "requirements",
    "diagnostics",
]
SECTIONS = {
    "IMP": "import",
    "OPT": "optics",
    "CAM": "camera",
    "TRG": "trigger",
    "SHW": "showers",
    "REQ": "requirements",
    "DBG": "diagnostics",
}
TITLES = {
    "import": "Model import",
    "optics": "Optics",
    "camera": "Camera",
    "trigger": "Trigger",
    "showers": "Shower chain",
    "requirements": "Requirements",
    "diagnostics": "Diagnostics",
    "atm": "Atmosphere",
    "nsb": "Night-sky background",
    "geo": "Site geometry",
    "fl": "Flashers",
    "il": "Illuminators",
    "las": "Lasers and lidar",
    "software": "Cases",
}
ORDER = ["ERROR", "FAIL", "UNDERPOWERED", "BLOCKED", "PASS", "RECORDED", "not run"]
TELESCOPE = re.compile(r"(lstn|lsts|mstn|msts|ssts)-?(\d\d)", re.IGNORECASE)


def short(text, limit=110):
    text = " ".join(str(text).replace("|", "/").split())
    return text if len(text) <= limit else text[: limit - 1].rsplit(" ", 1)[0] + " …"


def number(value):
    return f"{value:.3g}" if isinstance(value, float) else str(value)


def plan_tests(plan_dir):
    """{ID: description} from the validation-plan tables."""
    tests = {}
    for path in sorted(plan_dir.glob("*.md")):
        for line in path.read_text(encoding="utf-8").splitlines():
            match = re.match(r"^\| ([A-Z]{2,4}-[A-Z]{2,4}-\d\d) \| ([^|]*)", line)
            if match:
                tests.setdefault(match[1], match[2].strip())
    return tests


def read_results(runs):
    results = {"gate": {}, "null": {}, "injection": {}}
    for run in runs:
        for variant, found in results.items():
            for path in (run / variant).glob("*/summary.json"):
                for case in json.loads(path.read_text(encoding="utf-8"))["cases"]:
                    found[case["id"]] = case | {"_dir": str(path.parent)}
    return results


def read_cases():
    """{id: (case, case file)} of all cases, chunk jobs left out."""
    cases = {}
    for path in sorted((ROOT / "cases").rglob("*.json")):
        for case in load_case_file(path):
            cases[case["id"]] = (case, path.relative_to(ROOT))
    return {
        k: v
        for k, v in cases.items()
        if not (re.search(r"-c\d+$", k) and re.sub(r"-c\d+$", "", k) in cases)
    }


# words of a plan test description -> words of the check names that belong to it
TOPICS = (
    ("area", "area"),
    ("d80", "d80"),
    ("psf", "d80"),
    ("f_eff", "flen"),
    ("plate scale", "flen"),
    ("centroid", "centroid"),
    ("time", "time"),
)


def deciding(result, test=""):
    """The gated check shown for a test: of the checks about its topic, the worst one."""
    gated = [m for m in result.get("metrics", []) if not m.get("record")]
    words = [name for phrase, name in TOPICS if phrase in test.lower()]
    gated = [m for m in gated if any(w in m["metric"] for w in words)] or gated
    if not gated:
        return "–"

    def rank(metric):
        status = metric.get("status")
        margin = (metric.get("equivalence") or {}).get("margin") or metric.get("atol")
        actual, target = (
            metric.get("actual"),
            metric.get("reference", metric.get("expected", 0)),
        )
        used = 0.0
        if (
            margin
            and isinstance(actual, (int, float))
            and isinstance(target, (int, float))
        ):
            used = abs(actual - target) / margin
        return (ORDER.index(status) if status in ORDER else len(ORDER), -used)

    metric = min(gated, key=rank)
    text = f"`{metric['metric']}` {number(metric.get('actual'))}"
    if metric.get("se") is not None:
        text += f" ± {number(metric['se'])}"
    if metric.get("equivalence"):
        limit = f"{number(metric.get('reference', 0))} ± {number(metric['equivalence'].get('margin'))}"
    elif "expected" in metric:
        limit = f"{number(metric['expected'])} ± {number(metric.get('atol'))}"
    else:
        limit = " ".join(
            f"{sign} {number(metric[key])}"
            for key, sign in (("min", "≥"), ("max", "≤"))
            if key in metric
        )
    return f"{text} ({limit})"


def variant(results, ids, kind):
    """Null or injection outcome of a row's cases."""
    states = [results[kind][i]["status"] for i in ids if i in results[kind]]
    states = [s for s in states if s != "RECORDED"]
    if not states:
        return "–"
    names = (
        {"PASS": "ok"}
        if kind == "null"
        else {"PASS": "caught", "FAIL": "**missed**", "ERROR": "error"}
    )
    worst = min(states, key=lambda s: ORDER.index(s) if s in ORDER else len(ORDER))
    if kind == "injection" and "FAIL" in states:
        worst = "FAIL"
    return names.get(worst, worst)


def status_of(results, case_id):
    return results["gate"].get(case_id, {}).get("status", "not run")


def table_row(label, test, ids, cases, results):
    """One table row for the cases ``ids`` of one test (one per telescope)."""
    ids = sorted(ids)
    worst = min(ids, key=lambda i: ORDER.index(status_of(results, i)))
    verdicts = {}
    for case_id in ids:
        tel = TELESCOPE.search(case_id)
        verdicts.setdefault(status_of(results, case_id), []).append(
            f"{tel[1].upper()}-{tel[2]}" if tel else ""
        )
    verdict = "; ".join(
        f"{state} {', '.join(sorted({t for t in tels if t}))}".strip()
        for state, tels in sorted(verdicts.items(), key=lambda kv: ORDER.index(kv[0]))
    )
    case, path = cases[worst]
    result = results["gate"].get(worst)
    reference = (result or {}).get("reference") or case.get("reference") or "model"
    links = f"[case](../{path})"
    modules = {
        word.rsplit(".", 1)[1]
        for command in case.get("commands", [])
        for word in command.get("argv", [])
        if isinstance(word, str) and word.startswith("obdeect_validation.adapters.")
    }
    for module in sorted(modules):
        links += f" [code](../src/obdeect_validation/adapters/{module}.py)"
    return (
        f"| {label} | {short(test)} | {reference} | {deciding(result, test) if result else '–'} | "
        f"{verdict} | {variant(results, ids, 'null')} | {variant(results, ids, 'injection')} | "
        f"`{worst}` {links} |"
    )


HEADER = [
    "| ID | Test | Against | Deciding number (limit) | Verdict | Null | Injection | Where |",
    "|---|---|---|---|---|---|---|---|",
]


PREFIXES = {
    "lstn": ("LST",),
    "mst-nectarcam": ("MST", "NC"),
    "mst-flashcam": ("MST", "FC"),
    "sst": ("SST",),
}


# cases without a plan ID: word in the case id -> section of the telescope page
NAMED = (
    ("import", "import"),
    ("shower", "showers"),
    ("trigger", "trigger"),
    ("turnon", "trigger"),
    ("camera", "camera"),
    ("optics", "optics"),
    ("scan", "optics"),
)


def rows_for(page, cases, tests):
    """{section: [(label, description, [case ids])]} of one page."""
    sections = {}
    by_key = {}
    telescope = {
        "lstn": "ls",
        "mst-nectarcam": "mstn",
        "mst-flashcam": "msts",
        "sst": "ssts",
    }
    for case_id, (case, path) in cases.items():
        ids = _test_ids(case)
        if not ids:
            found = TELESCOPE.search(case_id)
            if page == "software" and not found:
                by_key.setdefault(("software", str(path)), []).append(case_id)
            elif found and found[1].lower().startswith(telescope.get(page, "-")):
                section = next(
                    (name for word, name in NAMED if word in case_id), "diagnostics"
                )
                by_key.setdefault((section, str(path)), []).append(case_id)
            continue
        for test_id in ids:
            prefix, token = test_id.split("-")[:2]
            if (
                prefix == "SITE"
                and page == "atmosphere"
                or prefix == "CAL"
                and page == "calibration"
            ):
                section = token.lower()
            elif prefix in PREFIXES.get(page, ()):
                found = TELESCOPE.search(case_id)
                own = {"LST": "ls", "NC": "mstn", "FC": "msts", "SST": "ssts"}.get(
                    prefix
                )
                tel = found[1].lower() if found else own
                if not (tel or "").startswith(telescope[page]):
                    continue
                section = SECTIONS.get(token, "diagnostics")
            else:
                continue
            by_key.setdefault((section, test_id), []).append(case_id)
    for (section, key), ids in sorted(by_key.items()):
        if key.endswith(".json"):
            name = cases[ids[0]][0].get("name", key)
            label, test = "–", name
        else:
            label, test = key, tests.get(key) or cases[ids[0]][0]["name"]
        sections.setdefault(section, []).append((label, test, ids))
    return sections


def write_page(page, notes, cases, tests, results, out):
    title, order = PAGES[page]
    sections = rows_for(page, cases, tests)
    order = order or TELESCOPE_SECTIONS
    ids = {
        i for section in sections.values() for _, _, row_ids in section for i in row_ids
    }
    counts = Counter(status_of(results, i) for i in ids)
    lines = [f"# {title}", "", "[Index](README.md)", ""]
    lines += [
        ", ".join(f"{counts[s]} {s}" for s in ORDER if counts[s]) + " (cases).",
        "",
    ]
    if notes.get(f"caveat {page}", "- None.") != "- None.":
        lines += ["**Read with these caveats**", "", notes[f"caveat {page}"], ""]
    for section in order:
        if section not in sections:
            continue
        lines += [f"## {TITLES[section]}", "", notes.get(section, ""), "", *HEADER]
        lines += [table_row(*row, cases, results) for row in sections[section]]
        lines.append("")
    (out / f"{page}.md").write_text("\n".join(lines), encoding="utf-8")
    return counts


DIGGING = """## Digging into one result

1. **case** link: inputs, commands, seeds and every limit (JSON).
2. **code** link: what is computed. Pass rules: [gates.py](../src/obdeect_validation/gates.py).
3. Raw output: `<run>/gate/<case id>/` holds `report.html`, `metrics.json`, logs and work files;
   `null/` and `injection/` likewise.
"""
OLDER = (
    "Older runs: [0.11.0](0.11.0/full/README.md), "
    + "[0.10.2 development](0.10.2.dev54+ge0ee51fa8/full/README.md)."
)


def write_reports(runs, plan_dir, out):
    text = (ROOT / "scripts" / "review_notes.md").read_text(encoding="utf-8")
    notes = {
        block.split("\n", 1)[0].strip(): block.split("\n", 1)[1].strip()
        for block in re.split(r"^## ", text, flags=re.MULTILINE)[1:]
    }
    cases, tests, results = read_cases(), plan_tests(plan_dir), read_results(runs)
    covered = {i for case, _ in cases.values() for i in _test_ids(case)}
    lines = ["# obdeect validation: review", "", notes["index"], "", "## Pages", ""]
    lines += [
        "| Category | " + " | ".join(ORDER) + " |",
        "|---|" + "---|" * len(ORDER),
    ]
    for page, (title, _) in PAGES.items():
        counts = write_page(page, notes, cases, tests, results, out)
        lines.append(
            f"| [{title}]({page}.md) | "
            + " | ".join(str(counts[s] or "") for s in ORDER)
            + " |"
        )
    missing = sorted(set(tests) - covered)
    lines += ["", "Counts are cases (one per test and telescope).", ""]
    lines += [
        f"**Plan IDs without a test ({len(missing)}):** {', '.join(missing)}.",
        "",
    ]
    lines += [
        DIGGING,
        "Runs used here: " + ", ".join(f"`{run}`" for run in runs) + ".",
        "",
    ]
    lines += [OLDER, ""]
    (out / "README.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("runs", nargs="+", type=Path)
    parser.add_argument(
        "--plan",
        type=Path,
        default=ROOT.parent
        / "project-notes/projects/cta/202612/obdeect-validation/validation-plan",
    )
    parser.add_argument("--out", type=Path, default=ROOT / "reports")
    args = parser.parse_args()
    write_reports(args.runs, args.plan, args.out)


if __name__ == "__main__":
    main()
