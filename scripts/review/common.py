"""Shared reading, plotting and page layout of the review reports.

Writing rules for every page (readers are critical gamma-ray astronomers):
- Section headers are noun phrases, never questions. Short declarative sentences.
- Every quantity is named in physics terms with its unit. No check-variable names, no
  "gate", "null", "injection", "verdict", "case", "PASS".
- Outcomes: the words of OUTCOME below.
- Numbers are computed from the run output, never typed. No cause is stated without evidence;
  write "Cause not investigated."
- A page holds: scope; summary table; per test group the set-up (2-4 lines), figure, findings
  and limits of the test; source files. About 150 lines at most.
"""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[2]
SIM, OBD, MODEL = "#2a78d6", "#eb6834", "#6b6b6b"
INK, BAND = "#222222", "#2e7d32"
# further series (e.g. several telescopes in one figure), in this order
SERIES = [SIM, OBD, "#1baf7a", "#eda100", "#4a3aa7"]
OUTCOME = {
    "PASS": "agrees",
    "FAIL": "**differs**",
    "UNDERPOWERED": "inconclusive (statistics)",
    "ERROR": "**did not run (error)**",
    "BLOCKED": "not possible",
    "RECORDED": "reported, no limit",
}

plt.rcParams.update(
    {
        "figure.dpi": 160,
        "savefig.dpi": 160,
        "font.size": 10,
        "axes.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": "#e8e8e8",
        "grid.linewidth": 0.6,
        "legend.frameon": False,
        "lines.linewidth": 1.6,
        "lines.markersize": 4.5,
    }
)


class Runs:
    """Results of HTCondor run directories; a later run replaces an earlier one per case."""

    def __init__(self, paths):
        self.paths = [Path(p) for p in paths]

    def dir(self, case_id, variant="gate"):
        """Work directory of a case (holds metrics.json, details.json, work files), or None."""
        for run in reversed(self.paths):
            path = run / variant / case_id / case_id
            # summary.json is written when the case has finished
            if path.is_dir() and (path.parent / "summary.json").is_file():
                return path
        return None

    def json(self, case_id, name="metrics", variant="gate"):
        """metrics.json / details.json of a case, or {}."""
        path = self.dir(case_id, variant)
        path = path / f"{name}.json" if path else None
        return json.loads(path.read_text()) if path and path.is_file() else {}

    def result(self, case_id, variant="gate"):
        """The case entry of summary.json (status and checks with limits), or {}."""
        for run in reversed(self.paths):
            path = run / variant / case_id / "summary.json"
            if path.is_file():
                return json.loads(path.read_text())["cases"][0]
        return {}

    def outcome(self, case_id):
        status = self.result(case_id).get("status")
        return OUTCOME.get(status, "not run")


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def comparison_figure(
    path,
    x,
    reference,
    candidate,
    difference,
    difference_error,
    limit,
    xlabel,
    ylabel,
    difference_label="obdeect − sim_telarray (%)",
    model=None,
    logx=False,
    logy=False,
    names=("sim_telarray", "obdeect"),
):
    """Two panels: the quantity for both tools, and their difference with the accepted band.

    ``reference`` and ``candidate`` are values at ``x`` (optionally (values, error) tuples);
    ``model`` is an optional (value or array, label) expectation; ``limit`` is the half width of
    the accepted band in the units of ``difference`` (None: no band). ``x`` of the lower panel is
    ``x`` too; pass repeated x values for several positions per x.
    """
    fig, (top, low) = plt.subplots(
        2, 1, figsize=(6.6, 5.0), sharex=True, height_ratios=[2.6, 1.4]
    )
    fig.subplots_adjust(hspace=0.08)
    x_top, x_low = x if isinstance(x, tuple) else (x, x)
    for data, color, marker, name in zip(
        (reference, candidate), (SIM, OBD), ("o", "s"), names, strict=True
    ):
        y, err = data if isinstance(data, tuple) else (data, None)
        top.plot(
            x_top,
            y,
            color=color,
            marker=marker,
            label=name,
            mfc="white" if color == OBD else color,
        )
        if err is not None:
            y, err = np.asarray(y, float), np.asarray(err, float)
            top.fill_between(x_top, y - err, y + err, color=color, alpha=0.15, lw=0)
    if model is not None:
        value, label = model
        top.plot(
            x_top,
            np.broadcast_to(value, np.shape(x_top)),
            color=MODEL,
            ls="--",
            lw=1,
            label=label,
        )
    top.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncols=3, borderaxespad=0)
    top.set_ylabel(ylabel)
    if limit is not None:
        low.axhspan(-limit, limit, color=BAND, alpha=0.10, lw=0, label="accepted range")
    low.axhline(0, color=MODEL, lw=0.8)
    low.errorbar(
        x_low, difference, yerr=difference_error, fmt="o", color=INK, ms=3, lw=1
    )
    largest = np.nanmax(np.abs(difference)) if np.size(difference) else 0
    span = max(largest * 1.25, (limit or 0) * 1.4) or 1
    low.set_ylim(-span, span)
    low.set_ylabel(difference_label, fontsize=8.5)
    low.set_xlabel(xlabel)
    if logx:
        low.set_xscale("log")
    if logy:
        top.set_yscale("log")
    fig.align_ylabels((top, low))
    save(fig, path)


def table(header, rows):
    """Markdown table lines."""
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return out


def link(page, repo_path, text=None):
    """Relative markdown link from a page (Path under reports/) to a file of the repository."""
    depth = len(page.resolve().relative_to(REPO).parts) - 1
    return f"[{text or Path(repo_path).name}]({'../' * depth}{repo_path})"


def write_page(path, lines):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
