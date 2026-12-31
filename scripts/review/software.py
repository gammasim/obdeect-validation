"""Software and computing pages (reports/software): performance, end-to-end chains, formats and
robustness, propagation geometry, and optics checks that are not tied to one telescope page."""

import csv
import json
import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

from review.common import (
    BAND,
    INK,
    MODEL,
    OBD,
    OUTCOME,
    SERIES,
    SIM,
    link,
    save,
    table,
    write_page,
)

SRC = "src/obdeect_validation/adapters"
#: propagation tests reported on the atmosphere page (those carrying a SITE-* plan identifier)
SITE_PAGE = "SITE-"


class Results:
    """Finished results of the runs: the newest run that holds a summary of the test."""

    def __init__(self, runs):
        self.runs = runs
        self.used = set()

    def _run(self, cid, variant="gate"):
        for run in reversed(self.runs.paths):
            if (run / variant / cid / "summary.json").is_file():
                return run
        return None

    def result(self, cid, variant="gate"):
        run = self._run(cid, variant)
        if run is None:
            return {}
        self.used.add(run)
        return json.loads((run / variant / cid / "summary.json").read_text())["cases"][
            0
        ]

    def dir(self, cid, variant="gate"):
        run = self._run(cid, variant)
        return run / variant / cid / cid if run else None

    def json(self, cid, name="metrics.json", variant="gate"):
        path = self.dir(cid, variant)
        path = path / name if path else None
        return json.loads(path.read_text()) if path and path.is_file() else {}

    def checks(self, cid, variant="gate"):
        return {m["metric"]: m for m in self.result(cid, variant).get("metrics", [])}

    def check(self, cid, name, variant="gate"):
        return self.checks(cid, variant).get(name, {})

    def outcome(self, cid):
        return OUTCOME.get(self.result(cid).get("status"), "not run")


def word(record):
    return OUTCOME.get(record.get("status"), "not run")


def interval(record, factor=1.0, digits=2):
    """'value [lower, upper]' of a result with a 90 % interval."""
    if not record:
        return "—"
    return (
        f"{record['actual'] * factor:+.{digits}f} "
        f"[{record['lower'] * factor:+.{digits}f}, {record['upper'] * factor:+.{digits}f}]"
    )


def forest(path, rows, panels, height=0.34):
    """Dot plot with 90 % intervals: one line per comparison, one panel per quantity.

    ``rows`` are labels; ``panels`` is a list of (axis label, accepted half width, series) with
    series = [(name, colour, marker, filled, [(value, lower, upper) or None per row])].
    """
    n = len(rows)
    fig, axes = plt.subplots(
        1,
        len(panels),
        figsize=(3.2 + 3.6 * len(panels), 1.5 + height * n),
        sharey=True,
        squeeze=False,
    )
    y = np.arange(n)
    for axis, (label, limit, series) in zip(axes[0], panels, strict=True):
        if limit is not None:
            axis.axvspan(
                -limit, limit, color=BAND, alpha=0.10, lw=0, label="accepted range"
            )
        axis.axvline(0, color=MODEL, lw=0.8)
        for k, (name, color, marker, filled, data) in enumerate(series):
            offset = (k - (len(series) - 1) / 2) * 0.24
            points = [(i, d) for i, d in enumerate(data) if d is not None]
            if not points:
                continue
            value = np.array([d[0] for _, d in points])
            error = [
                value - np.array([d[1] for _, d in points]),
                np.array([d[2] for _, d in points]) - value,
            ]
            axis.errorbar(
                value,
                [i + offset for i, _ in points],
                xerr=np.clip(error, 0, None),
                fmt=marker,
                color=color,
                mfc=color if filled else "white",
                ms=4.5,
                lw=1.2,
                label=name,
            )
        axis.set_xlabel(label)
    axes[0][0].set_yticks(y, rows)
    axes[0][0].set_ylim(n - 0.5, -0.5)
    handles, labels = {}, []
    for axis in axes[0]:
        for h, lab in zip(*axis.get_legend_handles_labels(), strict=True):
            handles.setdefault(lab, h)
    labels = list(handles)
    fig.tight_layout()
    fig.legend(
        [handles[k] for k in labels],
        labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncols=3,
    )
    save(fig, path)


def point(record, factor=1.0):
    if not record or "lower" not in record:
        return None
    return tuple(record[k] * factor for k in ("actual", "lower", "upper"))


def differences_text(found):
    """Short text of the differences of one output; per-column entries are grouped."""
    changed, reversed_sign, other = set(), set(), []
    hashed = False
    for entry in found:
        column = re.search(r"column (\w+) sum (\S+) -> (\S+)", entry)
        if "efficiency_status" in entry:
            hashed = True
        elif column:
            name, old, new = column.groups()
            opposite = float(old) != 0 and float(old) == -float(new)
            (reversed_sign if opposite else changed).add(name)
        elif not entry.startswith("record "):
            other.append(entry.replace("->", "→"))
        elif "first_interaction_m" in entry:
            other.append(entry.split(").", 1)[-1].replace("->", "→"))
    parts = (["model hash in the metadata"] if hashed else []) + other
    if reversed_sign:
        parts.append("sign reversed in the sums of " + ", ".join(sorted(reversed_sign)))
    if changed:
        parts.append("photon values differ in " + ", ".join(sorted(changed)))
    return "; ".join(parts) or "content differs"


def sources(page, res, cases, adapters):
    """Source-file and raw-output lines."""
    lines = ["## Sources", ""]
    lines.append(
        "Definitions: " + ", ".join(link(page, f"cases/{c}", c) for c in cases) + "."
    )
    lines.append("")
    lines.append(
        "Analysis code: "
        + ", ".join(link(page, f"{SRC}/{a}", a) for a in adapters)
        + "."
    )
    lines.append("")
    lines.append(
        "Raw output (`<run>/gate/<test name>/`): "
        + ", ".join(f"`{p}`" for p in res.runs.paths if p in res.used)
        + "."
    )
    return lines


def names(ids):
    return ", ".join(f"`{i}`" for i in ids)


# --------------------------------------------------------------------------- end-to-end chains

CHAINS = [
    # identifier, label, group
    ("chain.optics-bypass1-lstn01-8.0.0", "LSTN-01, 20°", "optics"),
    ("chain.optics-bypass1-lstn01-60deg-8.0.0", "LSTN-01, 60°", "optics"),
    ("chain.optics-bypass1-mstn01-8.0.0", "MSTN-01, 20°", "optics"),
    ("chain.optics-bypass1-msts01-8.0.0", "MSTS-01, 20°", "optics"),
    ("chain.optics-bypass1-ssts01-8.0.0", "SSTS-01, 20°", "optics"),
    ("chain.optics-bypass1-lstn01-7.0.0", "LSTN-01, 20°, model 7.0.0", "optics"),
    ("chain.atmosphere-substitution", "atmosphere only, 20°", "atmosphere"),
    ("chain.mode3-envelope", "atmosphere + optics, thinned", "full"),
    ("chain.simtools-bypass1", "simtools chain, unit atmosphere in camera", "full"),
    ("chain.simtools-bypass3", "simtools chain, camera-only sim_telarray", "full"),
    ("chain.stream-roundtrip-threshold", "file format only, 20–100 GeV", "format"),
]


def chain_values(res, cid):
    """p.e. bias, time bias (ns), trigger-probability difference and images of one chain test."""
    checks = res.checks(cid)
    metrics = res.json(cid)
    pe = checks.get("chain_pe_bias") or checks.get("photoelectron_relative_bias")
    time = (
        checks.get("chain_time_bias_ns")
        or checks.get("arrival_time_bias_ns")
        or checks.get("mean_arrival_time_difference_ns")
    )
    trigger = checks.get("chain_trigger_prob_diff_worst") or checks.get(
        "trigger_probability_diff_worst"
    )
    return pe or {}, time or {}, trigger or {}, metrics


def pairs(res, cid):
    """[reference p.e., candidate p.e.] per event and telescope."""
    path = res.dir(cid)
    path = path / "paired-photoelectrons.csv" if path else None
    if not path or not path.is_file():
        return None
    with path.open() as stream:
        return np.array(
            [
                [float(r["reference"]), float(r["candidate"])]
                for r in csv.DictReader(stream)
            ]
        )


def pair_figure(res, path, panels, columns=2, size=3, alpha=0.45):
    rows = int(np.ceil(len(panels) / columns))
    fig, axes = plt.subplots(
        rows, columns, figsize=(8.0, 2.4 * rows + 0.3), sharey=True, squeeze=False
    )
    for axis, (cid, label) in zip(axes.flat, panels, strict=False):
        data = pairs(res, cid)
        if data is None:
            axis.set_visible(False)
            continue
        ref, cand = data.T
        keep = ref > 0
        diff = 100 * (cand[keep] / ref[keep] - 1)
        axis.plot(ref[keep], diff, ".", ms=size, color=OBD, alpha=alpha, mew=0)
        axis.axhline(0, color=INK, lw=0.8)
        axis.set_xscale("log")
        axis.xaxis.set_major_locator(LogLocator(base=10, subs=(1, 3)))
        axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        axis.xaxis.set_minor_formatter(NullFormatter())
        axis.set_title(f"{label} ({keep.sum()} images)", fontsize=9)
    for axis in axes[-1]:
        axis.set_xlabel("photo-electrons in sim_telarray")
    for axis in axes[:, 0]:
        axis.set_ylabel("per image (%)")
    fig.tight_layout()
    save(fig, path)


def chain_page(res, out):
    page = out / "software" / "chain.md"
    figs = out / "software" / "figures"
    values = {cid: chain_values(res, cid) for cid, _, _ in CHAINS}
    labels = [label for _, label, _ in CHAINS]
    optics = [(c, label) for c, label, g in CHAINS if g == "optics"]

    seed = []
    for cid, _, group in CHAINS:
        record = res.check(cid, "chain_pe_bias", "null") if group == "optics" else {}
        seed.append(point(record, 100))
    forest(
        figs / "chain-yield.png",
        labels,
        [
            (
                "photo-electron difference (%)",
                1.0,
                [
                    (
                        "obdeect − sim_telarray",
                        OBD,
                        "s",
                        True,
                        [point(values[c][0], 100) for c, _, _ in CHAINS],
                    ),
                    ("sim_telarray, 2nd seed − 1st", SIM, "o", False, seed),
                ],
            )
        ],
        height=0.42,
    )
    forest(
        figs / "chain-time-trigger.png",
        labels,
        [
            (
                "arrival-time difference (ns)",
                0.1,
                [
                    (
                        "obdeect − sim_telarray",
                        OBD,
                        "s",
                        True,
                        [point(values[c][1]) for c, _, _ in CHAINS],
                    )
                ],
            ),
            (
                "trigger-probability difference (%)",
                2.0,
                [
                    (
                        "obdeect − sim_telarray",
                        OBD,
                        "s",
                        True,
                        [point(values[c][2], 100) for c, _, _ in CHAINS],
                    )
                ],
            ),
        ],
    )
    pair_figure(
        res,
        figs / "chain-images.png",
        [(c, label) for c, label in optics if "7.0.0" not in c]
        + [("chain.simtools-bypass3", "simtools chain, LSTN-01")],
    )

    rows = []
    for cid, label, _ in CHAINS:
        pe, time, trigger, metrics = values[cid]
        rows.append(
            (
                label,
                f"{metrics['matched_event_telescope_samples']:.0f}",
                f"{interval(pe, 100)} {word(pe)}" if pe else "—",
                f"{interval(time, 1, 3)} {word(time)}" if time else "—",
                f"{interval(trigger, 100)} {word(trigger)}" if trigger else "—",
                f"{metrics['mean_image_reduced_chi2']:.2f}"
                if "mean_image_reduced_chi2" in metrics
                else "—",
                res.outcome(cid),
            )
        )

    differs = [
        (label, v)
        for cid, label, _ in CHAINS
        for v in [values[cid][2]]
        if v.get("status") == "FAIL"
    ]
    pe_all = [values[c][0] for c, _, g in CHAINS if values[c][0]]
    worst_pe = max(pe_all, key=lambda r: abs(r["actual"]))
    seed_bad = [
        (label, res.check(c, "chain_pe_bias", "null"))
        for c, label in optics
        if res.check(c, "chain_pe_bias", "null").get("status") == "FAIL"
    ]
    failed_pe = [r for r in pe_all if r["status"] == "FAIL"]
    findings = [
        (
            f"- Photo-electron yield: {len(failed_pe)} comparisons differ (table)."
            if failed_pe
            else "- Photo-electron yield: no comparison differs. The largest difference is "
            f"{100 * worst_pe['actual']:+.2f} % [{100 * worst_pe['lower']:+.2f}, "
            f"{100 * worst_pe['upper']:+.2f}]."
        ),
        "- Inconclusive yield comparisons: "
        + "; ".join(
            label
            for c, label, _ in CHAINS
            if values[c][0].get("status") == "UNDERPOWERED"
        )
        + ".",
    ]
    for c, label in optics:
        pe, null = values[c][0], res.check(c, "chain_pe_bias", "null")
        if null and pe and (pe["upper"] < 0 or pe["lower"] > 0):
            findings.append(
                f"- {label}: the interval of the yield difference ({100 * pe['actual']:+.2f} %) "
                "excludes zero. sim_telarray with a second random seed differs from itself by "
                f"{100 * null['actual']:+.2f} % [{100 * null['lower']:+.2f}, "
                f"{100 * null['upper']:+.2f}]."
            )
    trigger_text = []
    for label, record in differs:
        cid = next(c for c, lab, _ in CHAINS if lab == label)
        detail = res.json(cid, "details.json")["trigger_probability_per_telescope"]["1"]
        metrics = res.json(cid)
        trigger_text.append(100 * record["actual"])
        findings.append(
            f"- **Trigger probability differs, {label}:** {100 * record['actual']:+.1f} % "
            f"[{100 * record['lower']:+.1f}, {100 * record['upper']:+.1f}]; the interval crosses "
            f"the accepted ± {100 * record['equivalence']['margin']:.0f} %. obdeect triggers "
            f"{metrics['candidate_camera_events']:.0f} events, the reference "
            f"{metrics['reference_camera_events']:.0f}, of {detail['n']} simulated: "
            f"{detail['both']} in both, {detail['candidate_only']} only with obdeect, "
            f"{detail['reference_only']} only in the reference (McNemar p = "
            f"{detail['mcnemar_p']:.2g}). Cause not investigated."
        )
    simtools = [c for c, _, _ in CHAINS if c.startswith("chain.simtools")]
    if len({res.json(c).get("reference_camera_events") for c in simtools}) == 1:
        findings.append(
            "- The two simtools comparisons (model 7.0.0) share the reference simulation. "
            "They are not independent evidence."
        )
    for label, record in seed_bad:
        findings.append(
            f"- **Reference reproducibility, {label}:** sim_telarray with a second random seed "
            f"differs from itself by {100 * record['actual']:+.1f} % [{100 * record['lower']:+.1f}, "
            f"{100 * record['upper']:+.1f}] in photo-electrons. The statistical error from "
            "shower-to-shower scatter does not cover this. Cause not investigated."
        )
    a, b = (values[f"chain.optics-bypass1-lstn01-{v}.0.0"][0] for v in (7, 8))
    if a and b and a["actual"] == b["actual"]:
        findings.append(
            "- The model 7.0.0 and 8.0.0 comparisons of LSTN-01 give numerically identical "
            "results. They are not independent evidence."
        )

    curv = "chain.curvature-high-zenith"
    curv_rows = []
    for show in res.json(curv, "details.json").get("showers", []):
        z = show["zenith_deg"]
        record = res.check(curv, f"pe_ratio_difference_{z}deg")
        curv_rows.append(
            (
                f"{z}°",
                f"{show['pe_ratio']['measured_ratio']:.4f}",
                f"{show['pe_ratio']['predicted_ratio']:.4f}",
                interval(record, 100),
                word(record),
            )
        )

    sens = res.check("chain.optics-bypass1-lstn01-8.0.0", "chain_pe_bias", "injection")
    detected, detected_time = (
        sum(res.check(c, m, "injection").get("status") == "FAIL" for c, _ in optics)
        for m in ("chain_pe_bias", "chain_time_bias_ns")
    )
    sens_time = res.check(
        "chain.optics-bypass1-lstn01-8.0.0", "chain_time_bias_ns", "injection"
    )
    lines = [
        "# End-to-end comparisons on air showers",
        "",
        "## Scope",
        "",
        (
            "Identical CORSIKA showers are simulated twice. Reference: sim_telarray with full optics. "
            "obdeect replaces part of the chain and hands the photons to the sim_telarray camera. "
            "Both use the same model parameters. The two chains draw independent random numbers, "
            "except in the file-format comparison (identical photons and seeds)."
        ),
        "",
        (
            "Accepted ranges: photo-electrons ± 1 %, mean arrival time ± 0.1 ns, trigger probability "
            "± 2 %. Brackets are 90 % intervals, showers being the statistical unit. A quantity agrees "
            "if the interval lies inside the range. It is inconclusive if the standard error exceeds a "
            "quarter of the limit. It differs if the interval lies outside the range, or crosses a "
            "limit although the standard error is small; the central value can then be inside."
        ),
        "",
        "## Summary",
        "",
        *table(
            [
                "Comparison",
                "Images",
                "Photo-electrons (%)",
                "Arrival time (ns)",
                "Trigger probability (%)",
                "Image χ²",
                "Overall",
            ],
            rows,
        ),
        "",
        (
            "Image χ²: mean reduced χ² per pixel between paired images (1 for pure counting noise). "
            "— : no accepted range applied."
        ),
        "",
        "## Findings",
        "",
        *findings,
        "",
        "## Photo-electron yield",
        "",
        "![Photo-electron difference of each comparison](figures/chain-yield.png)",
        "",
        "## Arrival time and trigger",
        "",
        "![Arrival time and trigger probability](figures/chain-time-trigger.png)",
        "",
        "## Image amplitudes",
        "",
        "![Difference per image against image size](figures/chain-images.png)",
        "",
        "## Curved atmosphere, 65° and 75° zenith",
        "",
        (
            "sim_telarray has a plane-parallel atmosphere, obdeect uses the CORSIKA curved treatment. "
            "The detected ratio obdeect / sim_telarray is compared with the ratio predicted from the "
            "same photon bunches (± 1 % accepted)."
        ),
        "",
        *table(
            ["Zenith", "Measured ratio", "Predicted ratio", "Difference (%)", "Result"],
            curv_rows,
        ),
        "",
        "## Shower images against CORSIKA",
        "",
        f"`shower.corsika-pilot` (1 TeV, 20°): {res.outcome('shower.corsika-pilot')}. Missing "
        "inputs: "
        + ", ".join(
            f"`{p}`"
            for p in res.result("shower.corsika-pilot").get("missing_inputs", [])
        )
        + ".",
        "",
        "## Limits of these tests",
        "",
        (
            "- Reference self-test (second sim_telarray seed): only the optics comparisons have one "
            "(open circles). The other comparisons have none."
        ),
        (
            "- Sensitivity test, optics comparisons: a yield loss and a delay applied to the "
            f"obdeect result (LSTN-01, 20° then reads {100 * sens['actual']:+.1f} % and "
            f"{sens_time['actual']:+.2f} ns) are detected in {detected} of {len(optics)} (yield) "
            f"and {detected_time} of {len(optics)} (time). Nothing tests the sensitivity of the "
            "trigger comparison."
        ),
        (
            "- Sensitivity test, other comparisons: an offset is added to one final number "
            "(yield or yield ratio). This checks the comparison step only."
        ),
        (
            "- One telescope per comparison. The array trigger is treated in "
            "[performance](performance.md)."
        ),
        "- The file-format comparison uses obdeect only as a converter; no physics is replaced.",
        "",
        "Test names: " + names([c for c, _, _ in CHAINS] + [curv]) + ".",
        "",
        *sources(
            page,
            res,
            ["chain", "shower"],
            [
                "chain_optics.py",
                "chain_mode3.py",
                "atmosphere_chain.py",
                "chain_curvature.py",
            ],
        ),
    ]
    write_page(page, lines)
    inconclusive = sum(r["status"] == "UNDERPOWERED" for r in pe_all)
    status = (
        f"Trigger probability differs in {len(differs)} simtools-chain comparisons "
        f"({min(trigger_text):+.1f} to {max(trigger_text):+.1f} %); no photo-electron yield "
        f"differs, {inconclusive} of {len(pe_all)} are inconclusive."
        if differs and not failed_pe
        else f"{len(differs)} trigger and {len(failed_pe)} yield comparisons differ."
    )
    return ("End-to-end comparisons on air showers", "software/chain.md", status), [
        c for c, _, _ in CHAINS
    ] + [curv, "shower.corsika-pilot"]


# --------------------------------------------------------------------------- performance

CONFIGS = [
    ("reference", "sim_telarray, full optics, 1 thread"),
    ("candidate_threads1", "obdeect, separate steps, 1 thread"),
    ("candidate_threadsdefault", "obdeect, separate steps, all cores"),
    ("candidate_unthinned_threads1", "obdeect, piped, 1 thread"),
    ("candidate_envelope_threads1", "obdeect, piped + thinning, 1 thread"),
    ("candidate_envelope", "obdeect, piped + thinning, all cores"),
    ("candidate_native_camera_threads1", "obdeect incl. obdeect camera, 1 thread"),
]


def time_bars(path, panels, configs):
    """Wall and CPU time per configuration; bars: median, whiskers: range of the repetitions."""
    fig, axes = plt.subplots(
        len(panels),
        2,
        figsize=(9.6, 0.8 + (0.34 * len(configs) + 0.7) * len(panels)),
        sharey=True,
        squeeze=False,
    )
    y = np.arange(len(configs))
    for row, (title, metrics) in zip(axes, panels, strict=True):
        for axis, kind in zip(row, ("wall", "cpu"), strict=True):
            for i, (key, _) in enumerate(configs):
                value = metrics.get(f"{key}_{kind}_s")
                if value is None:
                    continue
                low = metrics.get(f"{key}_{kind}_s_min", value)
                high = metrics.get(f"{key}_{kind}_s_max", value)
                axis.barh(
                    i,
                    value,
                    color=SIM if key.startswith("reference") else OBD,
                    height=0.68,
                )
                if high > low:
                    axis.errorbar(
                        value,
                        i,
                        xerr=[[max(value - low, 0)], [max(high - value, 0)]],
                        color=INK,
                        lw=1,
                        capsize=2,
                    )
                axis.annotate(
                    f"{value:.0f} s",
                    (max(value, high), i),
                    xytext=(4, 0),
                    textcoords="offset points",
                    va="center",
                    fontsize=8,
                )
            axis.margins(x=0.16)
            axis.set_title(
                f"{title}: {'elapsed' if kind == 'wall' else 'CPU'} time", fontsize=9.5
            )
            axis.grid(axis="y", visible=False)
        row[0].set_yticks(y, [label for _, label in configs])
    axes[0][0].invert_yaxis()
    for axis in axes[-1]:
        axis.set_xlabel("seconds")
    fig.tight_layout()
    save(fig, path)


def stage_figure(path, stages, bottleneck):
    order = [
        ("from_corsika", "read CORSIKA"),
        ("propagation", "atmosphere"),
        ("propagation_envelope", "atmosphere + thinning"),
        ("compile_model", "build telescope model"),
        ("trace_stream", "ray tracing"),
        ("to_simtel", "write sim_telarray input"),
        ("simtel_direct", "sim_telarray, full optics"),
    ]
    pipe = [
        ("from_corsika", "read CORSIKA"),
        ("propagation", "atmosphere + thinning"),
        ("trace_stream", "ray tracing"),
        ("to_simtel", "write sim_telarray input"),
        ("sim_telarray", "sim_telarray camera"),
    ]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.0, 3.2))
    for axis, items, key, title in (
        (left, order, "{}_cpu_s_median", "CPU time of single steps"),
        (right, pipe, "bottleneck_{}_cpu_s", "CPU time inside the piped chain"),
    ):
        source = stages if axis is left else bottleneck
        value = [source.get(key.format(k), np.nan) for k, _ in items]
        colors = [SIM if "sim" in k and k != "to_simtel" else OBD for k, _ in items]
        axis.barh(range(len(items)), value, color=colors, height=0.68)
        for i, v in enumerate(value):
            axis.annotate(
                f"{v:.2g} s",
                (v, i),
                xytext=(4, 0),
                textcoords="offset points",
                va="center",
                fontsize=8,
            )
        axis.set_yticks(range(len(items)), [label for _, label in items])
        axis.invert_yaxis()
        axis.margins(x=0.18)
        axis.set_xlabel("CPU seconds")
        axis.set_title(title, fontsize=9.5)
        axis.grid(axis="y", visible=False)
    fig.tight_layout()
    save(fig, path)


def scaling_figure(path, details, metrics):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.6, 3.4))
    points = details["points"]
    showers = sorted(points, key=int)
    for (key, label), color, marker in zip(
        (
            ("trace_stream", "ray tracing"),
            ("from_corsika", "read CORSIKA"),
            ("propagation", "atmosphere"),
            ("to_simtel", "write sim_telarray input"),
        ),
        (OBD, SERIES[2], SERIES[3], SERIES[4]),
        ("s", "o", "^", "D"),
        strict=True,
    ):
        x = [int(n) for n in showers if key in points[n]["stages"]]
        left.plot(
            x,
            [points[str(n)]["stages"][key]["wall_s"] for n in x],
            color=color,
            marker=marker,
            label=label,
        )
    left.set_xlabel("showers")
    left.set_ylabel("elapsed time (s)")
    left.legend(fontsize=8)
    threads = [n for n in (1, 2, 4, 8) if f"trace_stream_threads{n}_speedup" in metrics]
    right.plot(
        threads,
        [metrics[f"trace_stream_threads{n}_speedup"] for n in threads],
        color=OBD,
        marker="s",
        label="measured",
    )
    right.plot(threads, threads, color=MODEL, ls="--", lw=1, label="ideal")
    right.set_xlabel("threads (ray tracing)")
    right.set_ylabel("speed-up")
    right.set_xticks(threads)
    right.legend(fontsize=8)
    fig.tight_layout()
    save(fig, path)


PERF_PHYSICS = [
    (
        "performance.air-shower",
        "physics_envelope_photoelectron_relative_bias",
        "1 LST, γ, thinned",
    ),
    (
        "performance.air-shower",
        "physics_unthinned_photoelectron_relative_bias",
        "1 LST, γ, not thinned",
    ),
    (
        "performance.air-shower-proton",
        "physics_envelope_photoelectron_relative_bias",
        "1 LST, p, thinned",
    ),
    (
        "performance.air-shower-proton",
        "physics_unthinned_photoelectron_relative_bias",
        "1 LST, p, not thinned",
    ),
]
ARRAY_TELS = ["LSTN-01", "LSTN-02", "LSTN-03", "LSTN-04", "MSTN-03", "MSTN-15"]


def performance_page(res, out):
    page = out / "software" / "performance.md"
    figs = out / "software" / "figures"
    gamma, proton = (res.json(f"performance.air-shower{s}") for s in ("", "-proton"))
    array = res.json("performance.air-shower-array")
    joint = res.json("performance.air-shower-array-joint")
    stages = res.json("performance.stages")
    bottleneck = res.json("performance.bottleneck")
    scaling = res.json("performance.scaling")
    scaling_details = res.json("performance.scaling", "details.json")

    time_bars(
        figs / "perf-single.png",
        [("LSTN-01, γ showers", gamma), ("LSTN-01, proton showers", proton)],
        CONFIGS,
    )
    array_configs = [
        ("reference", "sim_telarray, 1 process"),
        ("candidate_per_telescope", "obdeect, one pipe per telescope"),
        ("candidate_tee", "obdeect, shared atmosphere step"),
        ("candidate_tee_native", "same, obdeect camera"),
    ]
    both = {
        f"reference_{k}": joint.get(f"reference_mono_{k}") for k in ("wall_s", "cpu_s")
    }
    both |= {k: v for k, v in joint.items() if k.startswith("candidate")}
    both |= {
        f"reference_stereo_{k}": joint.get(f"reference_stereo_{k}")
        for k in ("wall_s", "cpu_s")
    }
    time_bars(
        figs / "perf-array.png",
        [("6 telescopes, separate outputs", array)],
        array_configs,
    )
    time_bars(
        figs / "perf-array-joint.png",
        [("6 telescopes, one output", both)],
        [
            ("reference", "sim_telarray, single-telescope trigger"),
            ("candidate_joint_mono", "obdeect, single-telescope trigger"),
            ("reference_stereo", "sim_telarray, 2-LST stereo trigger"),
            ("candidate_joint_stereo", "obdeect, 2-LST stereo trigger"),
        ],
    )
    stage_figure(figs / "perf-stages.png", stages, bottleneck)
    scaling_figure(figs / "perf-scaling.png", scaling_details, scaling)

    # physics agreement of the timed chains
    physics = [(label, res.check(c, m)) for c, m, label in PERF_PHYSICS]
    for k, tel in enumerate(ARRAY_TELS, 1):
        physics.append(
            (
                f"array, {tel}",
                res.check(
                    "performance.air-shower-array",
                    f"physics_tel{k}_photoelectron_relative_bias",
                ),
            )
        )
    for k, tel in enumerate(ARRAY_TELS, 1):
        physics.append(
            (
                f"array one output, {tel}",
                res.check(
                    "performance.air-shower-array-joint",
                    f"joint_mono_physics_tel{k}_photoelectron_relative_bias",
                ),
            )
        )
    # thinned/unthinned values without a recorded interval come from the metrics
    for i, (c, m, label) in enumerate(PERF_PHYSICS):
        if not physics[i][1]:
            metrics = res.json(c)
            value, se = metrics.get(m), metrics.get(m + "_se")
            if value is not None and se is not None:
                physics[i] = (
                    label,
                    {
                        "actual": value,
                        "lower": value - 1.645 * se,
                        "upper": value + 1.645 * se,
                        "status": "RECORDED",
                    },
                )
    forest(
        figs / "perf-physics.png",
        [p[0] for p in physics],
        [
            (
                "photo-electron difference (%)",
                1.0,
                [
                    (
                        "obdeect − sim_telarray",
                        OBD,
                        "s",
                        True,
                        [point(p[1], 100) for p in physics],
                    )
                ],
            )
        ],
        height=0.26,
    )

    def ratio(m, key, kind):
        return m[f"{key}_{kind}_s"] / m[f"reference_{kind}_s"]

    single_rows = [
        (
            label,
            *(
                f"{ratio(m, key, kind):.2f}"
                for m in (gamma, proton)
                for kind in ("wall", "cpu")
            ),
        )
        for key, label in CONFIGS[1:]
    ]
    host_rows = []
    for cid, label in (
        ("performance.air-shower", "1 LST, γ"),
        ("performance.air-shower-proton", "1 LST, proton"),
        ("performance.air-shower-array", "array"),
        ("performance.air-shower-array-joint", "array, one output"),
        ("performance.stages", "single steps"),
        ("performance.scaling", "scaling"),
        ("performance.point-source", "point source"),
        ("performance.flasher-dish", "flasher"),
    ):
        details = res.json(cid, "details.json")
        metrics = res.json(cid)
        host = details.get("host", {})
        load = metrics.get("host_loadavg_before")
        host_rows.append(
            (
                label,
                host.get("cpu_model", "—"),
                host.get("nproc", "—"),
                f"{load:.0f}" if load is not None else "—",
                details.get("settings", {}).get("reps", "—"),
            )
        )

    bias_rows = [(label, interval(r, 100), word(r)) for label, r in physics if r]
    worst = [(label, r) for label, r in physics if r.get("status") == "FAIL"]

    source_rows = []
    for cid, label in (
        ("performance.point-source", "point source"),
        ("performance.flasher-dish", "flasher on a diffuser disc"),
    ):
        m = res.json(cid)
        source_rows.append(
            (
                label,
                f"{m['reference_wall_s']:.2f}",
                f"{m['candidate_threads1_wall_s']:.2f}",
                f"{m['ratio_wall_threads1']:.2f}",
                f"{m['ratio_cpu_threads1']:.2f}",
            )
        )
    pipe = res.json("performance.stream-pipe")
    reg = res.json("performance.regression")
    prof = res.json("performance.profile", "details.json").get("profile", {})
    thinned = res.json("performance.stages")
    speed = max(
        n for n in (1, 2, 4, 8) if f"trace_stream_threads{n}_speedup" in scaling
    )
    native = (
        ratio(gamma, "candidate_native_camera_threads1", "cpu"),
        ratio(proton, "candidate_native_camera_threads1", "cpu"),
    )
    piped = (
        ratio(gamma, "candidate_envelope_threads1", "cpu"),
        ratio(proton, "candidate_envelope_threads1", "cpu"),
    )
    cpu_all = (
        ratio(gamma, "candidate_envelope", "cpu"),
        ratio(proton, "candidate_envelope", "cpu"),
    )
    tee = ratio(array, "candidate_tee", "wall"), ratio(array, "candidate_tee", "cpu")
    all_cores_wall = [
        100
        * (m["candidate_envelope_wall_s"] / m["candidate_envelope_threads1_wall_s"] - 1)
        for m in (gamma, proton)
    ]
    one_output = [
        (
            joint[f"candidate_joint_{v}_wall_s"] / joint[f"reference_{v}_wall_s"],
            joint[f"candidate_joint_{v}_cpu_s"] / joint[f"reference_{v}_cpu_s"],
        )
        for v in ("mono", "stereo")
    ]
    cores = res.json("performance.air-shower", "details.json")["host"]["nproc"]
    share = bottleneck["bottleneck_sim_telarray_wall_share"]
    findings = [
        (
            f"- With one thread and the sim_telarray camera, the piped and thinned obdeect chain needs "
            f"{piped[0]:.2f} (γ) and {piped[1]:.2f} (proton) times the CPU time of sim_telarray alone."
        ),
        (
            f"- The same chain on all {cores} cores costs {cpu_all[0]:.1f} (γ) and "
            f"{cpu_all[1]:.1f} (proton) times the reference CPU time. Its elapsed time changes by "
            f"{all_cores_wall[0]:+.1f} % and {all_cores_wall[1]:+.1f} % against one thread."
        ),
        (
            f"- With the obdeect camera instead of the sim_telarray camera the CPU ratio is "
            f"{native[0]:.2f} (γ) and {native[1]:.2f} (proton). This timing has no physics "
            "comparison in this test."
        ),
        (
            f"- Six telescopes: the shared-atmosphere layout takes {tee[0]:.2f} times the elapsed and "
            f"{tee[1]:.1f} times the CPU time of one sim_telarray process (which uses one core)."
        ),
        (
            f"- Six telescopes, one output: {one_output[0][0]:.2f} (single-telescope trigger) and "
            f"{one_output[1][0]:.2f} (stereo trigger) times the elapsed, {one_output[0][1]:.1f} and "
            f"{one_output[1][1]:.1f} times the CPU time of sim_telarray."
        ),
        (
            f"- The sim_telarray camera process is active for {100 * share:.0f} % of the elapsed "
            "time of the piped chain."
        ),
        (
            f"- Ray tracing reaches a speed-up of {scaling[f'trace_stream_threads{speed}_speedup']:.1f} "
            f"on {speed} threads."
        ),
    ]
    other = res.check(
        "performance.air-shower-array-joint",
        "joint_mono_physics_tel4_photoelectron_relative_bias",
    )
    for label, r in worst:
        findings.append(
            f"- **Photo-electron yield differs, {label}:** {100 * r['actual']:+.2f} % "
            f"[{100 * r['lower']:+.2f}, {100 * r['upper']:+.2f}]; the interval crosses the accepted "
            f"± {100 * r['equivalence']['margin']:.0f} %. LSTN-04 in the one-output layout: "
            f"{100 * other['actual']:+.2f} % ({word(other)}). Cause not investigated."
        )

    flags = [res.json(c).get("timing_unreliable") for c in PERF_IDS]
    flags = [f for f in flags if f is not None]
    unreliable, timed = int(sum(flags)), len(flags)
    lines = [
        "# Run time and throughput",
        "",
        "## Scope",
        "",
        (
            "Elapsed and CPU time of obdeect chains against sim_telarray with full optics on the same "
            "CORSIKA input (model 7.0.0, 20° zenith). No accepted range exists for run time; the "
            "values are measurements. Bars show the median of the repetitions, whiskers their range."
        ),
        "",
        "## Findings",
        "",
        *findings,
        "",
        "## One telescope",
        "",
        "![Run time per configuration](figures/perf-single.png)",
        "",
        "Ratio obdeect / sim_telarray:",
        "",
        *table(
            ["Configuration", "γ elapsed", "γ CPU", "proton elapsed", "proton CPU"],
            single_rows,
        ),
        "",
        "## Six-telescope array (4 LSTs, 2 MSTs)",
        "",
        "![Array run time, separate outputs](figures/perf-array.png)",
        "",
        "![Array run time, one output and array trigger](figures/perf-array-joint.png)",
        "",
        (
            f"One output, single-telescope trigger: {joint['joint_mono_events_common']} events in both, "
            f"the set of telescopes with data differs in {joint['joint_mono_events_telescope_set_differs']}, "
            f"the trigger pattern in {joint['joint_mono_events_trigger_pattern_differs']}; "
            f"{joint['joint_mono_telescope_images_reference']} images in sim_telarray, "
            f"{joint['joint_mono_telescope_images_candidate']} with obdeect. These counts have no "
            "accepted range and no reference self-test. With separate outputs the array trigger is "
            "not compared."
        ),
        "",
        "## Physics agreement of the timed chains",
        "",
        "![Photo-electron difference of the timed chains](figures/perf-physics.png)",
        "",
        *table(["Chain", "Photo-electrons (%)", "Result"], bias_rows),
        "",
        "Outcomes of the physics comparisons: "
        + "; ".join(
            f"`{c}` {res.outcome(c)}"
            for c in (
                "performance.air-shower",
                "performance.air-shower-proton",
                "performance.air-shower-array",
                "performance.air-shower-array-joint",
            )
        )
        + ".",
        "",
        "## Cost per processing step",
        "",
        "![CPU time per step](figures/perf-stages.png)",
        "",
        (
            f"Input: {stages['from_corsika_photons_in'] / 1e6:.0f} million photons (100 showers). "
            f"Throughput in million photons entering the step per second of elapsed time: "
            f"atmosphere {thinned['propagation_photons_per_s'] / 1e6:.0f}, ray tracing "
            f"{thinned['trace_stream_photons_per_s'] / 1e6:.1f}, sim_telarray with full optics "
            f"{thinned['simtel_direct_photons_per_s'] / 1e6:.1f} (including its camera). "
            f"The ray tracing receives the "
            f"{stages['trace_stream_photons_in'] / 1e6:.0f} million photons (weighted) that survive the "
            "atmosphere. The single ray-tracing step runs without thinning; in the piped chain "
            "thinning is on. Photon weights are conserved between steps "
            f"({res.outcome('performance.stages')})."
        ),
        "",
        "## Scaling with showers and threads",
        "",
        "![Scaling](figures/perf-scaling.png)",
        "",
        "## Light sources, file pipes, per-photon cost",
        "",
        *table(
            [
                "Light source",
                "sim_telarray chain (s)",
                "obdeect chain (s)",
                "Elapsed ratio",
                "CPU ratio",
            ],
            source_rows,
        ),
        "",
        (
            f"- Pipe throughput on the shower stream: {pipe['cat_tee_pipe_gb_per_s']:.2f} GB/s for a "
            f"plain copy, {pipe['to_simtel_pipe_gb_per_s']:.2f} GB/s for conversion to sim_telarray input."
        ),
        (
            f"- CPU time per photon (obdeect only, best of {reg['reps'] if 'reps' in reg else res.json('performance.regression', 'details.json')['settings']['reps']}): atmosphere "
            f"{reg['propagation_ns_per_photon']:.0f} ns, with single scattering "
            f"{reg['propagation_scattering_ns_per_photon']:.0f} ns, ray tracing "
            f"{reg['trace_stream_ns_per_photon']:.0f} ns, stream conversion "
            f"{reg['stream_ns_per_photon']:.0f} ns, flasher source {reg['flasher_dish_ns_per_photon']:.0f} ns."
        ),
        (
            f"- Regression against earlier builds: not evaluated. {reg['baseline_missing']} of "
            f"{reg['stages_completed']} steps have no stored reference for this machine."
        ),
        "- Profile: not produced ("
        + ", ".join(
            sorted({p.get("reason", "") for p in prof.values() if p.get("reason")})
        )
        + ").",
        "",
        "## Limits of these measurements",
        "",
        (
            f"- Shared batch nodes. The measuring tool marks {unreliable} of {timed} timing tests as "
            "unreliable (load before the run above its limit, or repetitions scattering by more "
            "than 5 %)."
        ),
        (
            "- Compare times within one test only: load and CPU model differ between tests (table)."
        ),
        (
            "- The one-output array test has one repetition (table). No uncertainty on any ratio "
            "is derived."
        ),
        "",
        *table(["Test", "CPU", "Cores", "Load", "Repetitions"], host_rows),
        "",
        "Test names: " + names(PERF_IDS) + ".",
        "",
        *sources(
            page,
            res,
            ["performance"],
            [
                "performance_chain.py",
                "performance_array.py",
                "performance_array_joint.py",
                "performance_scaling.py",
                "performance_bottleneck.py",
            ],
        ),
    ]
    write_page(page, lines)
    status = (
        f"Piped, thinned one-thread chain at {min(piped):.2f}–{max(piped):.2f} times the "
        "sim_telarray CPU time (timings on shared nodes)"
        + "".join(
            f"; photo-electron yield differs for {label} ({100 * r['actual']:+.2f} %)"
            for label, r in worst
        )
        + "."
    )
    return ("Run time and throughput", "software/performance.md", status), PERF_IDS


PERF_IDS = [
    f"performance.{n}"
    for n in (
        "air-shower",
        "air-shower-proton",
        "air-shower-array",
        "air-shower-array-joint",
        "stages",
        "bottleneck",
        "scaling",
        "point-source",
        "flasher-dish",
        "stream-pipe",
        "regression",
        "profile",
    )
]


# --------------------------------------------------------------------------- formats, robustness

FORMAT_GROUPS = [
    (
        "File format and conversion",
        [
            (
                "stream.corsika-roundtrip",
                "CORSIKA → obdeect → sim_telarray input: same bunches, same camera result",
            ),
            (
                "chain.stream-roundtrip-threshold",
                "same for showers near threshold (see [chain](chain.md))",
            ),
            (
                "stream.direction-roundtrip",
                "all photon directions survive a write/read cycle bit by bit",
            ),
            (
                "stream.corsika-photons3d",
                "CORSIKA 3-D bunches, compared row by row with an independent reader",
            ),
            (
                "stream.corsika-curved-flag",
                "curved-atmosphere flag is taken from the CORSIKA header",
            ),
            (
                "stream.matrix-inputs-headers",
                "shower input files: headers equal the steering cards",
            ),
            (
                "stream.led-eventio",
                "LED source written as sim_telarray input, read by an independent reader",
            ),
        ],
    ),
    (
        "Reproducibility",
        [
            (
                "determinism.photons",
                "same photons for any thread count, chunk size, file or pipe",
            ),
            ("determinism.golden-outputs", "outputs equal a stored earlier version"),
            (
                "fanout.tee-and-models",
                "one stream feeding several telescopes equals separate runs",
            ),
        ],
    ),
    (
        "Error handling",
        [
            ("robustness.event-numbers", "event numbers from 1 to 2³² − 1"),
            (
                "robustness.stream-damage",
                "truncated, corrupted and empty files are not accepted silently",
            ),
            ("robustness.stream-rejections", "invalid content is rejected"),
            (
                "ledger.efficiency-tamper",
                "an efficiency applied twice or left out is detected",
            ),
        ],
    ),
]


def formats_page(res, out):
    page = out / "software" / "formats-and-robustness.md"
    figs = out / "software" / "figures"
    pair_figure(
        res,
        figs / "formats-roundtrip.png",
        [
            ("stream.corsika-roundtrip", "100 GeV – 3 TeV"),
            ("chain.stream-roundtrip-threshold", "20 – 100 GeV"),
        ],
        size=8,
        alpha=0.7,
    )
    ids = [cid for _, group in FORMAT_GROUPS for cid, _ in group]
    lines = [
        "# File formats, reproducibility and error handling",
        "",
        "## Scope",
        "",
        (
            "Software behaviour of the obdeect photon stream and command line tools. Pass criteria are "
            "exact (zero differences), except the camera photo-electron yield (± 1 %) and numerical "
            "bounds such as the storage precision. The expectation is the input itself, an "
            "independent reader, or a stored earlier output."
        ),
        "",
        "## Summary",
        "",
    ]
    rows = []
    for title, group in FORMAT_GROUPS:
        for cid, label in group:
            checks = res.result(cid).get("metrics", [])
            gated = [c for c in checks if c.get("status") not in ("REC",)]
            bad = sum(c.get("status") != "PASS" for c in gated)
            rows.append(
                (title, label, f"{len(gated) - bad} of {len(gated)}", res.outcome(cid))
            )
    lines += table(["Group", "Requirement", "Conditions met", "Result"], rows)

    golden = res.json("determinism.golden-outputs", "details.json")
    outputs = golden.get("outputs", {})
    diff = {k: v for k, v in outputs.items() if v["verdict"] != "match"}
    base = golden.get("baseline", {})
    current = golden.get("current", {})
    changes = []
    for name, v in sorted(diff.items()):
        changes.append((f"`{name}`", differences_text(v["differences"])))
    version = lambda d: d.get("obdeect_version", ["unknown"])[0].split()[-1]
    lines += [
        "",
        "## Difference to the stored reference outputs",
        "",
        (
            f"**{len(diff)} of {len(outputs)} outputs differ** from the reference frozen on "
            f"{base.get('date', 'unknown')} with obdeect {version(base)}; this run used "
            f"{version(current)}. The test cannot tell an intended change from a regression. Each "
            "difference has to be explained before the reference is renewed. Cause not investigated."
        ),
        "",
        *table(["Output", "Difference"], changes),
    ]

    trip = res.json("stream.corsika-roundtrip")
    low = pairs(res, "chain.stream-roundtrip-threshold")
    moved = int(np.sum(low[:, 0] != low[:, 1]))
    threshold = res.json("chain.stream-roundtrip-threshold")
    p3d = res.json("stream.corsika-photons3d")
    mismatches = sum(
        res.check("determinism.photons", m)["actual"]
        for m in ("determinism_mismatch_total", "mixed_directions_mismatch_total")
    )
    seed_seen = all(
        res.check("determinism.photons", m)["actual"] == 1
        for m in (
            "control_seed_change_detected",
            "mixed_directions_control_seed_change_detected",
        )
    )
    pull = res.check("robustness.event-numbers", "detected_fraction_pull_max")
    lines += [
        "",
        "## Round trip through the obdeect format",
        "",
        "![Camera result after a round trip](figures/formats-roundtrip.png)",
        "",
        (
            f"- 100 GeV – 3 TeV: {trip['matched_event_telescope_samples']} images, photo-electron "
            f"difference {100 * trip['photoelectron_relative_bias']:.3f} %, bunch count difference "
            f"{trip['bunch_count_delta']}. Coded values stay within "
            f"{100 * trip['max_codec_normalized_error']:.0f} % of the storage precision bound."
        ),
        (
            f"- 20 – 100 GeV: {threshold['matched_event_telescope_samples']} images, difference "
            f"{100 * threshold['photoelectron_relative_bias']:.3f} %. Although photons and seeds are "
            f"identical, {moved} images differ in photo-electrons (figure, right). Largest summed "
            "pixel difference of one image: "
            f"{100 * threshold['max_image_relative_l1_difference']:.0f} % of its amplitude; largest "
            "mean arrival-time difference: "
            f"{threshold['max_mean_arrival_time_difference_ns']:.2f} ns. These have no accepted "
            "range. Cause not investigated."
        ),
        (
            f"- 3-D bunches: {p3d['row_count_obdeect']} rows compared, largest column difference "
            f"{p3d['max_column_ulp']:.0f} units of single precision. This sample is very small."
        ),
        "",
        "## Further numbers",
        "",
        (
            f"- Thread and chunk variations: {mismatches:.0f} mismatching photons. A changed seed "
            + ("changes" if seed_seen else "does not change")
            + " the result (control of the comparison)."
        ),
        (
            f"- Event numbers: the largest deviation of the detected fraction between event numbers is "
            f"{pull['actual']:.1f} standard deviations (limit {pull['atol']:.0f})."
        ),
        "",
        "## Limits of these tests",
        "",
        (
            "- No sensitivity test or reference self-test exists for these tests, except the "
            "seed-change control of the reproducibility test, the accepted control inputs of the "
            "error-handling tests and an offset test of the near-threshold round trip."
        ),
        "- Damaged and invalid inputs cover a fixed list of variants, not random corruption.",
        "- Reproducibility is shown on one platform (Linux x86_64).",
        "",
        "Test names: " + names(ids) + ".",
        "",
        *sources(
            page,
            res,
            ["stream", "determinism", "fanout", "robustness", "ledger"],
            [
                "stream_chain.py",
                "determinism_chain.py",
                "golden_outputs.py",
                "robustness_stream.py",
                "robustness_rejections.py",
                "ledger_tamper.py",
            ],
        ),
    ]
    write_page(page, lines)
    failed = [c for c in ids if res.result(c).get("status") != "PASS"]
    status = (
        f"All exact conditions met except the stored reference outputs ({len(diff)} of "
        f"{len(outputs)} differ)."
        if failed == ["determinism.golden-outputs"]
        else f"{len(failed)} of {len(ids)} tests not met."
    )
    return (
        "File formats, reproducibility, error handling",
        "software/formats-and-robustness.md",
        status,
    ), ids


# --------------------------------------------------------------------------- propagation

PROPAGATION = [
    (
        "propagation.sphere-geometry",
        "straight lines and refraction from the telescope sphere",
    ),
    (
        "propagation.sphere-extinction",
        "extinction from the sphere, incl. near-horizontal photons",
    ),
    ("propagation.upward-geometry", "upward photons: crossing point and time"),
    ("propagation.upward-refraction", "upward photons: refraction"),
    ("propagation.upward-extinction", "upward photons: extinction"),
    (
        "propagation.upward-lidar",
        "upward laser with single scattering against the lidar equation",
    ),
    (
        "propagation.corsika-to-sky-scattering",
        "CORSIKA shower → sky frame → single scattering: bookkeeping",
    ),
    (
        "propagation.refraction-curved-ray",
        "spherical refraction and delay against a numerical ray tracer",
    ),
    (
        "propagation.refraction-high-zenith",
        "plane-parallel refraction at 60–87° against Snell integration",
    ),
    (
        "propagation.curvature-geometry",
        "spherical geometry of emission altitude and arrival",
    ),
    (
        "propagation.curvature-corsika-geometry",
        "CORSIKA curved files: altitude, directions, headers",
    ),
    (
        "propagation.curvature-corsika-extinction",
        "extinction of curved CORSIKA photons",
    ),
    (
        "propagation.curvature-corsika-tables",
        "CORSIKA curved tables interpolate consistently",
    ),
    ("propagation.curvature-input-guards", "invalid curvature settings are refused"),
]


def refraction_figure(path, details):
    z = sorted(details["per_zenith"], key=float)
    data = [details["per_zenith"][k] for k in z]
    x = [float(k) for k in z]
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.4))
    for axis, key, corsika, limit, label in (
        (
            axes[0],
            "max_abs_dx_error_m",
            "max_corsika_abs_dx_error_m",
            "dx_gate_m",
            "largest position error (m)",
        ),
        (
            axes[1],
            "max_abs_t_error_ns",
            "max_corsika_abs_t_error_ns",
            "t_gate_ns",
            "largest time error (ns)",
        ),
    ):
        axis.semilogy(x, [d[key] for d in data], color=OBD, marker="s", label="obdeect")
        axis.semilogy(
            x,
            [d[corsika] for d in data],
            color=SIM,
            marker="o",
            label="CORSIKA (for comparison)",
        )
        axis.step(
            x,
            [d[limit] for d in data],
            where="mid",
            color=BAND,
            ls="--",
            label="accepted maximum",
        )
        axis.set_xlabel("zenith angle (deg)")
        axis.set_ylabel(label)
    fig.tight_layout()
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncols=3,
    )
    save(fig, path)


def lidar_figure(path, details):
    configs = details["configurations"]
    fig, axes = plt.subplots(
        2,
        len(configs),
        figsize=(10.0, 4.6),
        sharex="col",
        height_ratios=[2.4, 1.3],
        squeeze=False,
    )
    titles = {
        "up-100m": "upward, 100 m away",
        "up-1km": "upward, 1 km away",
        "down-100m": "downward, 100 m away",
    }
    for column, (name, cfg) in enumerate(configs.items()):
        edges = np.asarray(cfg["edges_ns"], float)
        obd = np.asarray(cfg["bins_obdeect"], float)
        ref = np.asarray(cfg["bins_reference"], float)
        keep = ref > ref.max() * 1e-4
        top, low = axes[0][column], axes[1][column]
        # the downward pulse arrives after the flight from 48 km: linear window in µs
        downward = name.startswith("down")
        t = edges / 1000
        top.stairs(ref, t, color=SIM, lw=2.4, label="lidar equation", baseline=None)
        top.stairs(obd, t, color=OBD, ls="--", label="obdeect", baseline=None)
        top.set_yscale("log")
        top.set_title(titles.get(name, name), fontsize=9.5)
        if downward:
            centre = 0.5 * (t[:-1] + t[1:])
            low.set_xlim(t[0], t[-1])
        else:
            centre = np.sqrt(np.maximum(t[:-1], 0.1) * t[1:])
            low.set_xscale("symlog", linthresh=1)
            low.set_xlim(0, t[-1])
        low.plot(
            centre[keep], 100 * (obd[keep] / ref[keep] - 1), "o", color=INK, ms=3.5
        )
        low.axhline(0, color=MODEL, lw=0.8)
        low.set_xlabel("arrival time (µs)")
    axes[0][0].set_ylabel("collected fraction")
    axes[1][0].set_ylabel("obdeect / eq. − 1 (%)", fontsize=8.5)
    axes[0][0].legend(fontsize=8)
    fig.tight_layout()
    save(fig, path)


def margin_figure(path, res):
    """Largest residual of each numerical check as a fraction of its accepted maximum."""
    rows, values = [], []
    for cid, label in PROPAGATION:
        ratios = [
            abs(c["actual"]) / c["atol"]
            for c in res.result(cid).get("metrics", [])
            if c.get("atol")
            and c.get("status") in ("PASS", "FAIL")
            and c.get("expected") == 0
        ]
        if ratios and max(ratios) > 0:
            rows.append(label)
            values.append(max(ratios))
    fig, axis = plt.subplots(figsize=(9.0, 0.9 + 0.32 * len(rows)))
    y = np.arange(len(rows))
    left = min(min(values) / 2, 1e-2)
    axis.axvspan(left, 1, color=BAND, alpha=0.10, lw=0)
    axis.axvline(1, color=BAND, lw=1.2)
    axis.scatter(
        values, y, c=[OBD if v <= 1 else "#c0392b" for v in values], s=30, zorder=3
    )
    axis.set_xscale("log")
    axis.set_xlim(left, max(values) * 2)
    axis.set_yticks(y, rows)
    axis.invert_yaxis()
    axis.set_xlabel("largest residual / accepted maximum (values above 1 differ)")
    save(fig, path)


def propagation_page(res, out):
    page = out / "software" / "propagation.md"
    figs = out / "software" / "figures"
    high = res.json("propagation.refraction-high-zenith", "details.json")
    refraction_figure(figs / "prop-refraction.png", high)
    lidar_figure(
        figs / "prop-lidar.png", res.json("propagation.upward-lidar", "details.json")
    )
    margin_figure(figs / "prop-margins.png", res)
    ids = [c for c, _ in PROPAGATION]
    rows = []
    for cid, label in PROPAGATION:
        checks = [
            c for c in res.result(cid).get("metrics", []) if c.get("status") != "REC"
        ]
        bad = sum(c.get("status") != "PASS" for c in checks)
        rows.append((label, f"{len(checks) - bad} of {len(checks)}", res.outcome(cid)))
    per = high["per_zenith"]
    over = [
        (float(z), d)
        for z, d in per.items()
        if d["max_abs_dx_error_m"] > d["dx_gate_m"]
    ]
    worst_z, worst = max(
        over, key=lambda t: t[1]["max_abs_dx_error_m"] / t[1]["dx_gate_m"]
    )
    t_bad = [z for z, d in per.items() if d["max_abs_t_error_ns"] > d["t_gate_ns"]]
    curved = "propagation.curvature-corsika-extinction"
    cr = res.check(curved, "curved_transmission_worst")
    shower_rows = []
    for s in res.json(curved, "details.json").get("showers", []):
        shower_rows.append(
            (
                f"{s['zenith_deg']}°",
                f"{s['observed_transmission']:.4f}",
                f"{s['curved_expectation']:.4f}",
                f"{s['plane_expectation']:.4f}",
                f"{s['difference']:+.4f}",
            )
        )
    lidar = res.json("propagation.upward-lidar")
    lidar_checks = res.checks("propagation.upward-lidar")
    pull_limit = lidar_checks["up_100m_total_yield_pull"]["atol"]
    bin_pull = max(
        v["actual"] for k, v in lidar_checks.items() if k.endswith("time_max_abs_pull")
    )
    scat = res.json("propagation.corsika-to-sky-scattering")
    lines = [
        "# Photon propagation: geometry, refraction, extinction",
        "",
        "## Scope",
        "",
        (
            "Numerical correctness of the obdeect atmosphere step for geometries beyond the standard "
            "downward, plane-parallel one. References are analytic expressions, independent numerical "
            "integrations or CORSIKA; sim_telarray is not involved. Tests with a site requirement "
            "identifier are on the atmosphere page."
        ),
        "",
        "## Summary",
        "",
        *table(["Test", "Conditions met", "Result"], rows),
        "",
        "![Residuals relative to the accepted maximum](figures/prop-margins.png)",
        "",
        "Tests with exact counts only, or without a residual, are not in the figure.",
        "",
        "## Refraction at large zenith angle",
        "",
        "![Refraction error against zenith angle](figures/prop-refraction.png)",
        "",
        f"**The position error exceeds the accepted maximum at {', '.join(f'{z:.0f}°' for z, _ in over)}.** "
        f"Largest error relative to the maximum: {worst['max_abs_dx_error_m'] * 1e6:.0f} µm at "
        f"{worst_z:.0f}° "
        f"(accepted {worst['dx_gate_m'] * 1e6:.0f} µm). "
        + (
            "The time error exceeds its maximum at " + ", ".join(t_bad) + "°."
            if t_bad
            else "The time error is within its maximum at all angles."
        )
        + " Reference: Snell ray integration. CORSIKA deviates from the same reference by "
        f"{worst['max_corsika_abs_dx_error_m']:.2g} m at {worst_z:.0f}°. "
        "Cause of the obdeect excess not investigated.",
        "",
        "## Upward laser light",
        "",
        "![Arrival-time distribution of scattered laser light](figures/prop-lidar.png)",
        "",
        (
            "Collected fraction per arrival-time bin. Total yield deviations in standard deviations: "
            f"{lidar['up_100m_total_yield_pull']:+.1f} (100 m), {lidar['up_1km_total_yield_pull']:+.1f} "
            f"(1 km), {lidar['down_100m_total_yield_pull']:+.1f} (downward). Largest deviation of "
            f"a single time bin: {bin_pull:.1f} standard deviations. Accepted: ± {pull_limit:.0f}."
        ),
        "",
        "## Extinction of curved CORSIKA showers",
        "",
        *table(
            [
                "Zenith",
                "obdeect transmission",
                "curved expectation",
                "plane-parallel",
                "obdeect − curved",
            ],
            shower_rows,
        ),
        "",
        (
            f"Result: {word(cr)}; worst difference {cr['actual']:+.4f} "
            f"[{cr['lower']:+.4f}, {cr['upper']:+.4f}] against ± {cr['equivalence']['margin']:.3f}."
            + (
                " The central value lies outside the accepted range."
                if abs(cr["actual"]) > cr["equivalence"]["margin"]
                else ""
            )
        ),
        "",
        "## Bookkeeping on a real shower",
        "",
        (
            f"{scat['to_sky_photons_in']:,} photons converted to the sky frame: "
            f"{scat['to_sky_dropped']:,} dropped, {scat['to_sky_expected_drops']:,} expected."
        ),
        "",
        "## Limits of these tests",
        "",
        (
            "- No reference self-test. The sensitivity test adds an offset to one final number per "
            "test, which checks the comparison step and not the computation."
        ),
        "- The effect of the refraction excess on photo-electrons or images is not evaluated.",
        "",
        "Test names: " + names(ids) + ".",
        "",
        *sources(
            page,
            res,
            ["propagation"],
            [
                "refraction_high_zenith.py",
                "upward_lidar.py",
                "sphere_geometry.py",
                "curvature_corsika_extinction.py",
                "refraction_curved_reference.py",
            ],
        ),
    ]
    write_page(page, lines)
    failed = [c for c in ids if res.result(c).get("status") == "FAIL"]
    under = [c for c in ids if res.result(c).get("status") == "UNDERPOWERED"]
    status = (
        f"{len(ids) - len(failed) - len(under)} of {len(ids)} tests agree; the plane-parallel "
        f"refraction position error exceeds its maximum at {over[0][0]:.0f}–{over[-1][0]:.0f}° "
        f"(up to {worst['max_abs_dx_error_m'] * 1e3:.1f} mm); {len(under)} inconclusive."
    )
    return ("Photon propagation geometry", "software/propagation.md", status), ids


# --------------------------------------------------------------------------- optics checks

OPTICS = [
    ("optics.lst-7.0.0", "LSTN-01, model 7.0.0: point source against sim_telarray"),
    (
        "optics.cumulative-psf-and-angles",
        "LSTN-01 D80 and SSTS-01 incidence angles, 3 seeds",
    ),
    (
        "optics.structure-shadowing-mstn01-8.0.0",
        "MSTN-01 shadow of the support structure",
    ),
    (
        "optics.structure-shadowing-msts01-8.0.0",
        "MSTS-01 shadow of the support structure",
    ),
    (
        "optics.structure-analytic-mstn01-8.0.0",
        "MSTN-01 photon balance of the shadowing elements",
    ),
    (
        "optics.structure-analytic-msts01-8.0.0",
        "MSTS-01 photon balance of the shadowing elements",
    ),
    (
        "optics.obscurer-analytic-sct-7.0.0",
        "SCT photon balance of the shadowing elements",
    ),
    ("optics.analytic-alignment-LSTN-design", "mirror alignment spread, LSTN-design"),
    (
        "optics.analytic-alignment-MSTx-FlashCam",
        "mirror alignment spread, MSTx-FlashCam",
    ),
    (
        "optics.analytic-transmission-MSTx-FlashCam",
        "telescope transmission formula, MSTx-FlashCam",
    ),
    (
        "optics.analytic-transmission-SSTS-design",
        "telescope transmission formula, SSTS-design",
    ),
    (
        "optics.sphere-vs-plane",
        "ray tracing from the telescope sphere equals from a plane",
    ),
    (
        "optics.upward-absorption",
        "light from below does not reach the camera by reflection",
    ),
    ("optics.sct-7.0.0", "SCT point source against sim_telarray"),
    (
        "optics.obscurer-shadowing-sct-7.0.0",
        "SCT baffle and structure shadow against sim_telarray",
    ),
    ("optics.lst-window-reference", "LST window study: without window"),
    ("optics.lst-window-fixed", "LST window study: with window"),
    ("optics.lst-window-focus-scan", "LST window study: focus scan"),
]


def error_text(res, cid):
    """The last meaningful message of a test that did not run."""
    path = res.dir(cid)
    found = []
    for log in sorted(path.rglob("*.err")) if path else []:
        lines = log.read_text(errors="replace").splitlines()
        found += [
            t.strip()
            for t in lines
            if "integer upper bound violation" in t
            or "pixel number out of range" in t
            or "Cannot configure camera" in t
        ]
        if found:
            break
    if not found and path:
        for log in sorted(path.rglob("*.stderr.log")):
            tail = [
                t for t in log.read_text(errors="replace").splitlines() if t.strip()
            ]
            if tail:
                found = [tail[-1]]
                break
    return list(dict.fromkeys(found))


def directions_figure(path, panels, getters, keys, difference, names, unit="%"):
    """Values and differences against off-axis angle, separately for the two offset directions."""
    fig, axes = plt.subplots(
        2,
        len(panels),
        figsize=(9.6, 4.8),
        sharex=True,
        height_ratios=[2.4, 1.3],
        squeeze=False,
    )
    directions = (("off_x_deg", "offset in x", "o"), ("off_y_deg", "offset in y", "^"))
    for column, ((label, rows), get) in enumerate(
        zip(panels.items(), getters, strict=True)
    ):
        top, low = axes[0][column], axes[1][column]
        for axis_key, direction, marker in directions:
            other = "off_y_deg" if axis_key == "off_x_deg" else "off_x_deg"
            part = sorted(
                (r for r in rows if r[other] == 0), key=lambda r: r["angle_deg"]
            )
            x = [r["angle_deg"] for r in part]
            for key, name, color in zip(keys, names, (SIM, OBD), strict=True):
                top.plot(
                    x,
                    [get(r)[key] for r in part],
                    marker=marker,
                    color=color,
                    ls="-" if key == keys[0] else "--",
                    ms=5.5,
                    mfc="white" if key == keys[1] else color,
                    label=f"{name}, {direction}",
                )
            value, error = zip(*(difference(r, get) for r in part), strict=True)
            low.errorbar(
                x,
                value,
                yerr=None if error[0] is None else error,
                fmt=marker,
                color=INK,
                ms=4,
                mfc=INK if marker == "o" else "white",
                label=direction,
            )
        low.axhspan(-2, 2, color=BAND, alpha=0.10, lw=0)
        low.axhline(0, color=MODEL, lw=0.8)
        low.set_ylim(-2.6, 2.6)
        low.set_xlabel("off-axis angle (deg)")
        top.set_title(label, fontsize=9.5)
    axes[1][0].set_ylabel(f"obdeect −\nsim_telarray ({unit})", fontsize=8.5)
    fig.tight_layout()
    fig.legend(
        *axes[0][0].get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncols=2,
        fontsize=8.5,
    )
    save(fig, path)


def optics_page(res, out):
    page = out / "software" / "optics-general.md"
    figs = out / "software" / "figures"
    lst = res.json("optics.lst-7.0.0", "details.json")
    rows7 = lst.get("rows", [])
    directions_figure(
        figs / "optics-lst7.png",
        {
            "D80 (cm)": rows7,
            "effective area (m²)": rows7,
        },
        [lambda r: r["psf_cm"], lambda r: r["eff_area"]],
        ("sim", "obd"),
        lambda r, key: (100 * key(r)["delta"], None),
        ("sim_telarray", "obdeect"),
    )
    ratios = {}
    for tel in ("mstn01", "msts01"):
        cid = f"optics.structure-shadowing-{tel}-8.0.0"
        data = res.json(cid, "compare/details.json") or res.json(cid, "details.json")
        ratios[tel] = data.get("rows", [])
    directions_figure(
        figs / "optics-structure.png",
        {
            f"{t[:4].upper()}-01: area with / without structure": v
            for t, v in ratios.items()
        },
        [lambda r: r["rho_structure"]] * 2,
        ("rho_sim_telarray_mean", "rho_obdeect_mean"),
        lambda r, key: (100 * key(r)["value"], 100 * key(r)["se"]),
        ("sim_telarray (transmission formula)", "obdeect (traced structure)"),
        unit="×100",
    )

    ids = [c for c, _ in OPTICS]
    psf_dir = res.json("optics.cumulative-psf-and-angles", "psf/details.json")
    ang = res.json("optics.cumulative-psf-and-angles", "angles/details.json")
    worst = {
        k: max(rows7, key=lambda r: abs(r[k]["delta"])) for k in ("psf_cm", "eff_area")
    }
    d80 = psf_dir.get("gate", {})
    summary = [(label, res.outcome(cid)) for cid, label in OPTICS]
    angle_rows = []
    for key in ("primary", "secondary", "focal"):
        sim = np.mean([v for v in ang["values_deg"]["sim_telarray"][key]])
        obd = np.mean([v for v in ang["values_deg"]["obdeect"][key]])
        gate = ang["gates"][key]
        angle_rows.append(
            (
                f"mean incidence angle, {key}",
                f"{sim:.3f}°",
                f"{obd:.3f}°",
                f"{gate['value']:+.4f} ± {gate['se']:.4f}°",
            )
        )
    errors = []
    for cid, label in OPTICS:
        if res.result(cid).get("status") == "ERROR":
            errors.append(
                f"- **{label}** (`{cid}`): "
                + " / ".join(f"`{t[-200:]}`" for t in error_text(res, cid))
            )
    shadow = [r["rho_structure"]["value"] for rows in ratios.values() for r in rows]
    twins = max(
        abs(a["rho_structure"]["value"] - b["rho_structure"]["value"])
        for a, b in zip(*ratios.values(), strict=True)
    )
    focal = res.check("optics.lst-7.0.0", "eff_flen_rel_worst")
    window = res.json("optics.lst-window-reference")
    failed_runs = {
        cid: " ".join(error_text(res, cid))
        for cid in ids
        if res.result(cid).get("status") == "ERROR"
    }
    too_many_pixels = [
        c for c, t in failed_runs.items() if "upper bound violation" in t
    ]
    no_parameter = [c for c, t in failed_runs.items() if "is missing" in t]
    lines = [
        "# Optics checks outside the telescope pages",
        "",
        "## Scope",
        "",
        (
            "Regression, analytic and software checks of the ray tracing. The point-source scans of "
            "the CTAO telescopes are on the telescope pages."
        ),
        "",
        "## Summary",
        "",
        *table(["Test", "Result"], summary),
        "",
        "## LSTN-01, model 7.0.0",
        "",
        "![D80 and effective area against off-axis angle](figures/optics-lst7.png)",
        "",
        (
            f"Largest differences: D80 {100 * worst['psf_cm']['psf_cm']['delta']:+.2f} % at "
            f"{worst['psf_cm']['angle_deg']:.0f}°, effective area "
            f"{100 * worst['eff_area']['eff_area']['delta']:+.2f} % at "
            f"{worst['eff_area']['angle_deg']:.0f}° (accepted ± 2 %). Effective focal length: "
            f"{100 * focal['actual']:+.3f} % (accepted ± {100 * focal['equivalence']['margin']:.2f} %). "
            "One random seed; no statistical errors for D80 and area."
        ),
        "",
        "## D80 and incidence angles, three seeds",
        "",
        (
            f"D80 on axis, LSTN-01: {100 * d80.get('value', 0):+.2f} ± {100 * d80.get('se', 0):.2f} % "
            "(accepted ± 2 %)."
        ),
        "",
        *table(
            ["SSTS-01 quantity, 1° off axis", "sim_telarray", "obdeect", "difference"],
            angle_rows,
        ),
        "",
        "## Shadow of the support structure",
        "",
        "sim_telarray uses a transmission formula; obdeect traces 3-D structure elements.",
        "",
        "![Shadowing against off-axis angle](figures/optics-structure.png)",
        "",
        (
            "Difference of the area ratio with / without structure (obdeect − sim_telarray): "
            f"{min(shadow):+.3f} to {max(shadow):+.3f} (accepted ± 0.02), mean of 3 seeds. "
            "The obdeect ratio depends on the offset direction; the sim_telarray ratio does not. "
            f"MSTN-01 and MSTS-01 agree within {twins:.4f} and are not independent evidence. "
            "The model values come from the development model set."
        ),
        "",
        "## Tests that did not run",
        "",
        *errors,
        "",
        (
            f"For {len(too_many_pixels)} SCT tests the messages are from sim_telarray: the camera has "
            "more pixels than the maximum of this sim_telarray build. No SCT comparison with "
            "sim_telarray exists."
        ),
        "",
        "## Window study",
        "",
        (
            f"Without window, on-axis D80 = {window.get('on_axis_d80_cm', float('nan')):.2f} cm "
            f"(reported, no limit). {len(no_parameter)} tests with window need a model parameter that "
            "the release model set does not contain."
        ),
        "",
        "## Limits of these tests",
        "",
        (
            "- Analytic and photon-balance tests use obdeect alone and check its internal consistency "
            "or a formula; the transmission formula is evaluated in Python, not in the C++ code used "
            "for tracing."
        ),
        (
            "- A reference self-test (second sim_telarray seed) exists for the model 7.0.0 comparison "
            "only. The structure-shadow tests have neither a self-test nor a sensitivity test; "
            "where other tests have one, it acts on the final number."
        ),
        "",
        "Test names: " + names(ids) + ".",
        "",
        *sources(
            page,
            res,
            ["optics", "elements"],
            [
                "simtools_validate_optics.py",
                "optics_psf_angles.py",
                "optics_obscurers.py",
                "optics_analytic.py",
                "optics_window_study.py",
            ],
        ),
    ]
    write_page(page, lines)
    counts = [res.result(c).get("status") for c in ids]
    status = (
        f"{counts.count('PASS')} of {len(ids)} tests agree; {counts.count('ERROR')} did not run "
        f"({len(too_many_pixels)} SCT: camera too large for this sim_telarray build; "
        f"{len(no_parameter)} window study: model parameter missing)."
    )
    return (
        "Optics checks outside the telescope pages",
        "software/optics-general.md",
        status,
    ), ids


def build(runs, out):
    res = Results(runs)
    index = []
    for builder in (
        performance_page,
        chain_page,
        formats_page,
        propagation_page,
        optics_page,
    ):
        res.used = set()
        row, _ = builder(res, out)
        index.append(row)
    return index
