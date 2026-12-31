"""Shared parts of the MST review pages (MSTN with NectarCam, MSTS with FlashCam)."""

import json
import re
from dataclasses import dataclass

import numpy as np

from .common import OUTCOME, link, table, write_page


@dataclass(frozen=True)
class Camera:
    """One MST type."""

    name: str
    directory: str
    tel: str
    model: str
    twins: tuple

    @property
    def tag(self):
        return self.tel.lower().replace("-", "")


NECTARCAM = Camera(
    "NectarCam", "mst-nectarcam", "MSTN-02", "MSTx-NectarCam", ("MSTN-01", "MSTN-03")
)
FLASHCAM = Camera("FlashCam", "mst-flashcam", "MSTS-02", "MSTx-FlashCam", ("MSTS-03",))

# factor and unit of a difference
UNITS = {
    "%": (100.0, " %", 2),
    "%3": (100.0, " %", 3),
    "ns": (1.0, " ns", 3),
    "ADC": (1.0, " ADC counts", 2),
    "frac": (1.0, "", 4),
    "n": (1.0, "", 0),
    "raw": (1.0, "", 4),
}


def number(value, digits=3):
    """Compact number."""
    if value is None:
        return "not available"
    return f"{value:.{digits}g}"


class Page:
    """Lines of one page, its result table and the reliability of its tests."""

    def __init__(self, runs, out, camera, name, title):
        self.runs, self.camera = runs, camera
        self.path = out / camera.directory / name
        self.figures = self.path.parent / "figures"
        self.title = title
        self.scope, self.sections, self.sources = [], [], []
        self.findings, self.outcomes = [], []
        self.zero, self.unclear, self.selfdiff = [], [], []
        self.missed, self.noself = [], []
        self.crossing = []

    # ---------------------------------------------------------------- reading

    def entry(self, case, variant="gate"):
        return self.runs.result(case, variant)

    def check(self, case, metric, variant="gate"):
        for item in self.entry(case, variant).get("metrics", []):
            if item["metric"] == metric:
                return item
        return {}

    def value(self, case, metric):
        item = self.check(case, metric)
        if "actual" in item:
            return item["actual"]
        return self.runs.json(case).get(metric)

    def chunk_errors(self, case):
        """Error messages of the chunks of a case that was never merged."""
        found = []
        for run in reversed(self.runs.paths):
            for path in sorted((run / "gate").glob(f"{case}-c*/summary.json")):
                entry = json.loads(path.read_text())["cases"][0]
                if entry.get("status") == "ERROR":
                    found.append((path.parent, entry.get("metric_error", "")))
            if found:
                break
        return found

    # ---------------------------------------------------------------- content

    def section(
        self,
        title,
        *intro,
        header=("Quantity", "Difference or value", "Accepted", "Result"),
    ):
        """Start a section: introduction, its table of results, figures and text."""
        self.sections.append(
            {
                "title": title,
                "intro": list(intro),
                "header": header,
                "rows": [],
                "body": [],
            }
        )

    def finding(self, text):
        """One entry of the principal findings at the top of the page."""
        self.findings.append(text)

    def row(self, quantity, difference, accepted, outcome):
        self.outcomes.append(outcome)
        self.sections[-1]["rows"].append((quantity, difference, accepted, outcome))

    def cell(self, case, metric, label, unit="%", reliability=True):
        """(value with interval, accepted range, outcome) of one compared metric of a case."""
        item = self.check(case, metric)
        if not item:
            return "no result", "", self.error_outcome(case)
        factor, suffix, digits = UNITS[unit]
        actual = item.get("actual")
        if actual is None:
            text = "not available"
        else:
            sign = "+" if unit not in ("n", "raw", "frac") else ""
            text = f"{actual * factor:{sign}.{digits}f}{suffix}"
            if "lower" in item:
                text += (
                    f" ({item['lower'] * factor:+.{digits}f} to "
                    f"{item['upper'] * factor:+.{digits}f})"
                )
        margin = (item.get("equivalence") or {}).get("margin")
        if margin is not None:
            accepted = f"±{margin * factor:g}{suffix}"
        elif "atol" in item:
            if item.get("expected"):
                accepted = f"{item['expected']:g} ± {item['atol']:.3g}{suffix}"
            else:
                accepted = f"±{item['atol'] * factor:g}{suffix}"
        elif "min" in item:
            accepted = f"≥ {item['min']:g}"
        elif "max" in item:
            accepted = f"≤ {item['max']:g}"
        else:
            accepted = "no limit"
        outcome = OUTCOME["RECORDED"]
        if item.get("status") != "REC":
            outcome = OUTCOME.get(item.get("status"), outcome)
            if (
                item.get("status") == "FAIL"
                and margin is not None
                and "lower" in item
                and item["lower"] <= margin
                and item["upper"] >= -margin
            ):
                self.crossing.append(label)
            if reliability:
                self.reliability(case, metric, label)
        return text, accepted, outcome

    def metric(
        self, case, metric, label, unit="%", accepted=None, reliability=True, group=None
    ):
        """One result row from a compared metric of a case; returns the outcome word.

        ``group`` names the test in the reliability notes (default: the row label).
        """
        text, limit, outcome = self.cell(
            case, metric, group or label, unit, reliability
        )
        self.row(label, text, accepted or limit, outcome)
        return outcome

    def reliability(self, case, metric, label):
        null = self.check(case, metric, "null")
        if not null:
            self.noself.append(label)
        elif null.get("status") == "UNDERPOWERED":
            self.unclear.append(label)
        elif null.get("status") == "FAIL":
            self.selfdiff.append(label)
        elif null.get("actual") == 0 and "equivalence" in null and not null.get("se"):
            self.zero.append(label)
        if self.check(case, metric, "injection").get("status") != "FAIL":
            self.missed.append(label)

    def error_outcome(self, case):
        if self.chunk_errors(case):
            return OUTCOME["ERROR"]
        return self.runs.outcome(case)

    # ---------------------------------------------------------------- output

    def figure(self, name, caption):
        self.sections[-1]["body"] += [f"![{caption}](figures/{name})", ""]

    def text(self, *lines):
        self.sections[-1]["body"] += list(lines)

    def source(self, *paths):
        self.sources += [p for p in paths if p not in self.sources]

    def counts(self):
        kinds = (
            ("differ", OUTCOME["FAIL"]),
            ("did not run", OUTCOME["ERROR"]),
            ("inconclusive", OUTCOME["UNDERPOWERED"]),
            ("agree", OUTCOME["PASS"]),
            ("reported without limit", OUTCOME["RECORDED"]),
            ("not run or not possible", "not run"),
        )
        parts = [(self.outcomes.count(word), text) for text, word in kinds]
        return f"{len(self.outcomes)} results: " + ", ".join(
            f"{n} {text}" for n, text in parts if n
        )

    def write(self):
        def unique(items):
            return "; ".join(dict.fromkeys(items))

        lines = [f"# {self.title}", "", *self.scope, "", "## Principal findings", ""]
        lines += [f"- {text}" for text in self.findings]
        lines += [f"- {self.counts()}."]
        if self.crossing:
            lines.append(
                "- “Differs” means that the 90 % interval is not inside the accepted range. "
                "The interval crosses the limit (it is not wholly outside) for: "
                f"{unique(self.crossing)}."
            )
        lines += [""]
        for section in self.sections:
            lines += [f"## {section['title']}", ""]
            if section["intro"]:
                lines += [*section["intro"], ""]
            if section["rows"]:
                lines += [*table(section["header"], section["rows"]), ""]
            lines += section["body"]
            if lines[-1] != "":
                lines.append("")
        notes = [
            (
                (
                    "Self-comparison of sim_telarray gives exactly zero, so it carries no "
                    "information on random scatter"
                ),
                self.zero,
            ),
            ("Self-comparison of sim_telarray inconclusive", self.unclear),
            ("**Self-comparison of sim_telarray differs**", self.selfdiff),
            ("**Introduced error not detected**", self.missed),
            ("No self-comparison available", self.noself),
        ]
        if any(items for _, items in notes):
            lines += ["## Test reliability", ""]
            lines += [f"- {text}: {unique(items)}." for text, items in notes if items]
            lines += [""]
        lines += ["## Source files", ""]
        lines += ["- " + ", ".join(link(self.path, s) for s in self.sources)]
        lines += ["- Run directories: " + ", ".join(f"`{p}`" for p in self.runs.paths)]
        write_page(self.path, lines)
        return (self.title, f"{self.camera.directory}/{self.path.name}", self.counts())


def grep(path, pattern):
    """First line of a file that matches, or ''."""
    if not path or not path.is_file():
        return ""
    for line in path.read_text(errors="replace").splitlines():
        if re.search(pattern, line):
            return line.strip()
    return ""


def chunk_arrays(runs, case, variant="gate"):
    """Per-event arrays of a case, concatenated over its chunks."""
    for run in reversed(runs.paths):
        base = run / variant
        files = [base / case / case / "chunk_data.npz"]
        files = [f for f in files if f.is_file()] or sorted(
            base.glob(f"{case}-c*/{case}-c*/chunk_data.npz"),
            key=lambda p: int(p.parent.name.rsplit("-c", 1)[1]),
        )
        if files:
            break
    else:
        return {}
    parts = {}
    for path in files:
        with np.load(path, allow_pickle=False) as data:
            for key in data.files:
                array = data[key]
                if array.ndim:
                    parts.setdefault(key, []).append(array)
    return {key: np.concatenate(values) for key, values in parts.items()}
