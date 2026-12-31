"""SST (SSTS-01) review pages: reports/sst/{optics,camera,trigger,showers}.md.

Every number comes from the run output. Constants typed here are document values that no run
writes out; each names its source.
"""

from __future__ import annotations

import csv
import json
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from matplotlib.ticker import NullFormatter

from .common import (
    BAND,
    INK,
    MODEL,
    OBD,
    OUTCOME,
    REPO,
    SIM,
    comparison_figure,
    link,
    save,
    table,
    write_page,
)

sys.path.insert(0, str(REPO / "src"))

TEL = "SSTS-01"
#: One-sided 95 % normal quantile: half width of a 90 % interval in standard errors.
Z90 = 1.645
#: Document values (validation-plan/sst.md): prototype R80 and its uncertainty [deg], on-axis
#: effective area [m2], field of view fully covered by pixels [deg].
PROTOTYPE_R80_DEG, PROTOTYPE_R80_ERR_DEG = 0.090, 0.004
DOCUMENT_AREA_M2 = 7.913
#: Mirror transmission contained in DOCUMENT_AREA_M2 (validation-plan/sst.md).
DOCUMENT_AREA_TRANSMISSION = 0.912
#: sim_telarray commits known (from the source, common/sim_absorb.c) to use the corrected upper
#: envelope of 2-D reflectivity tables.
FIXED_ENVELOPE_COMMITS = ("86c5792b",)
ADAPTERS = "src/obdeect_validation/adapters"
ORANGES = ("#f4b08c", OBD, "#9c3f15")


# ---------------------------------------------------------------- reading


class Data:
    """Run results with the work directory taken from the same run as the recorded outcome."""

    def __init__(self, runs):
        self.runs = runs

    def dir(self, case):
        for run in reversed(self.runs.paths):
            top = run / "gate" / case
            if (top / "summary.json").is_file():
                return top / case if (top / case).is_dir() else None
        return None

    def read(self, case, name="metrics"):
        path = self.dir(case)
        path = path / f"{name}.json" if path else None
        return json.loads(path.read_text()) if path and path.is_file() else {}

    def both(self, case):
        """(metrics, details) of a case; ({}, {}) without a complete result."""
        metrics = self.read(case)
        return (metrics, self.read(case, "details")) if metrics else ({}, {})

    def checks(self, case):
        """{quantity: entry of summary.json with value, 90 % interval and limit}."""
        entries = self.runs.result(case).get("metrics", [])
        return {e["metric"]: e for e in entries}

    def limit(self, case, quantity, factor=1.0, default=None):
        entry = self.checks(case).get(quantity, {})
        margin = (entry.get("equivalence") or {}).get("margin")
        return default if margin is None else margin * factor

    def chunks(self, case):
        """Loaded chunk_data.npz of the chunk runs <case>-c0, -c1, ... (empty if none)."""
        out = []
        while True:
            path = self.dir(f"{case}-c{len(out)}")
            if path is None or not (path / "chunk_data.npz").is_file():
                return out
            out.append(np.load(path / "chunk_data.npz"))

    def self_test(self, case):
        status = self.runs.result(case, "null").get("status")
        words = {
            "PASS": "passed",
            "FAIL": "failed",
            "UNDERPOWERED": "inconclusive",
            "ERROR": "error",
        }
        return words.get(status, "none")

    def word(self, case, quantity):
        """Outcome of one checked quantity, in the words of OUTCOME."""
        status = self.checks(case).get(quantity, {}).get("status")
        return OUTCOME.get(status, "not run").strip("*")

    def sim_commit(self):
        """sim_telarray commit of the latest run directory that records one, or None."""
        for run in reversed(self.runs.paths):
            path = run / "container.json"
            if path.is_file():
                commit = json.loads(path.read_text()).get("sim_telarray_commit")
                if commit:
                    return commit
        return None

    def sensitivity(self, case):
        return self.runs.result(case, "injection").get("sensitivity", "none")

    def row(self, plan, name, case, outcome=None):
        return (
            plan,
            name,
            outcome or self.runs.outcome(case),
            self.self_test(case),
            self.sensitivity(case),
        )


def summary_table(rows):
    header = ("Plan", "Test", "Result", "Reference self-test", "Sensitivity test")
    return ["## Summary", "", *table(header, rows), ""]


def sources(page, data, entries):
    """Table of definition, code and run directory: entries (test, definition, code, ids)."""
    rows = [
        (
            test,
            link(page, f"cases/{definition}"),
            link(page, f"{ADAPTERS}/{code}"),
            ", ".join(f"`{i}`" for i in ids),
        )
        for test, definition, code, ids in entries
    ]
    runs = ", ".join(f"`{p}`" for p in data.runs.paths)
    return [
        "## Source files",
        "",
        *table(("Test", "Definition", "Analysis code", "Run directory name"), rows),
        "",
        f"Run output: {runs} (a later run replaces an earlier one per test).",
    ]


def interval_text(value, se, limit, factor=100.0):
    """Where the estimate and its 90 % interval lie relative to the accepted range."""
    value, se, limit = factor * value, factor * se, factor * limit
    if abs(value) + Z90 * se <= limit:
        return "90 % interval inside the range"
    if abs(value) <= limit:
        return "estimate inside the range, 90 % interval reaches beyond it"
    if abs(value) - Z90 * se <= limit:
        return "estimate outside the range, 90 % interval overlaps it"
    return "90 % interval outside the range"


def fig(name, caption):
    return [f"![{caption}](figures/{name}.png)", ""]


def pct(value, digits=2):
    return f"{100 * value:+.{digits}f} %"


# ---------------------------------------------------------------- figures


def intervals(path, rows, xlabel):
    """One line per comparison: difference, 90 % interval and accepted range.

    rows: (label, value, lower, upper, limit or None).
    """
    figure, axis = plt.subplots(figsize=(6.6, 0.33 * len(rows) + 1.0))
    for y, (_, value, lower, upper, limit) in enumerate(rows):
        if limit is not None:
            axis.fill_between(
                [-limit, limit], y - 0.38, y + 0.38, color=BAND, alpha=0.13, lw=0
            )
        outside = limit is not None and (lower < -limit or upper > limit)
        axis.errorbar(
            value,
            y,
            xerr=[[value - lower], [upper - value]],
            fmt="s" if outside else "o",
            color=OBD if outside else INK,
            capsize=2.5,
            lw=1.2,
        )
    axis.axvline(0, color=MODEL, lw=0.8)
    axis.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=8.5)
    axis.set_ylim(len(rows) - 0.4, -0.6)
    axis.set_xlabel(xlabel)
    axis.grid(axis="y", visible=False)
    save(figure, path)


INTERVAL_NOTE = (
    "Points: obdeect − sim_telarray with 90 % interval; green: accepted range; "
    "orange squares: interval reaches beyond the range."
)


def interval_row(label, value, se, limit, factor=100.0):
    return (
        label,
        factor * value,
        factor * (value - Z90 * se),
        factor * (value + Z90 * se),
        None if limit is None else factor * limit,
    )


# ---------------------------------------------------------------- optics


def scan_tables(data, case):
    """{tool: [table per seed]} of one optics scan, or None."""
    path = data.dir(case)
    if path is None:
        return None
    out = {}
    for tool in ("sim_telarray", "obdeect"):
        files = sorted(path.glob(f"scan/seed*/{tool}/results/*.ecsv"))
        if not files:
            return None
        out[tool] = [Table.read(f, format="ascii.ecsv") for f in files]
    return out


def scan_compare(scan, column, factor):
    """Angles, per tool values [seed, position], per position difference (%) and its error."""
    values = {
        tool: np.array([np.asarray(t[column], float) * factor for t in tables])
        for tool, tables in scan.items()
    }
    angle = np.round(np.asarray(scan["sim_telarray"][0]["off axis angle"], float), 3)
    sim, obd = values["sim_telarray"], values["obdeect"]
    keep = np.isfinite(sim).all(axis=0) & np.isfinite(obd).all(axis=0)
    ratio = 100 * (obd[:, keep] / sim[:, keep] - 1)
    return (
        angle[keep],
        sim[:, keep].mean(axis=0),
        obd[:, keep].mean(axis=0),
        ratio.mean(axis=0),
        ratio.std(axis=0, ddof=1) / np.sqrt(len(ratio)),
    )


SCAN = (
    # key, column, unit factor, axis label, figure name, check name
    ("d80", "psf_deg", 1.0, "PSF D80 (deg)", "d80", "psf_d80_rel_worst"),
    ("area", "eff_area", 1.0, "effective area (m²)", "area", "eff_area_rel_worst"),
    (
        "flen",
        "eff_flen",
        0.01,
        "effective focal length (m)",
        "flen",
        "eff_flen_rel_worst",
    ),
)


def scan_figures(data, figures):
    """Figures of the source-at-infinity scan and the text rows of both source distances."""
    lines, rows = [], []
    cases = (
        ("infinity", "optics.scan-ssts-01-inf"),
        ("10 km", "optics.scan-ssts-01-10km"),
    )
    for distance, case in cases:
        scan = scan_tables(data, case)
        if scan is None:
            rows.append((distance, "not run", "", ""))
            continue
        cells = []
        for key, column, factor, label, name, check in SCAN:
            angle, sim, obd, diff, err = scan_compare(scan, column, factor)
            i = int(np.argmax(np.abs(diff)))
            limit = data.limit(case, check, 100)
            cells.append(
                f"{diff[i]:+.{3 if key == 'flen' else 2}f} % at {angle[i]:.2f}° (±{limit:g} %)"
            )
            if distance != "infinity":
                continue
            radii = np.unique(angle)
            ring = [
                (
                    np.array([v[angle == r].mean() for r in radii]),
                    np.array([v[angle == r].std() for r in radii]),
                )
                for v in (sim, obd)
            ]
            model = None
            if key == "d80":
                model = (
                    2 * PROTOTYPE_R80_DEG,
                    f"prototype 2×R80 = {2 * PROTOTYPE_R80_DEG:.2f}°",
                )
            elif key == "flen":
                flen = data.read("sst.import.fov-ssts01").get(
                    "effective_focal_length_cm"
                )
                if flen:
                    model = (flen / 100, f"model value {flen / 100:.4f} m")
                ring = [mean for mean, _ in ring]
                far = sim[angle == radii[-1]]
                lines.append(
                    f"Effective focal length at {radii[-1]:g}° ranges from {far.min():.3f} to "
                    f"{far.max():.3f} m between directions, in both tools (diagonals differ most); "
                    "the figure shows the mean."
                )
                lines.append("")
            comparison_figure(
                figures / f"optics-{name}.png",
                (radii, angle),
                ring[0],
                ring[1],
                diff,
                err,
                limit,
                "off-axis angle (deg)",
                label,
                model=model,
            )
        rows.append((distance, *cells))
    if not any(r[1] != "not run" for r in rows):
        return ["No result in this run.", ""]
    lines += fig("optics-d80", "PSF D80 against off-axis angle")
    lines += fig("optics-area", "effective area against off-axis angle")
    lines += fig("optics-flen", "effective focal length against off-axis angle")
    lines += [
        (
            "Source at infinity. Upper panels: mean over the directions at each angle (band: their "
            "scatter; not drawn for the focal length). Lower panels: difference at every field position (bars: seed scatter)."
        ),
        "",
        "Largest difference obdeect − sim_telarray (accepted range):",
        "",
        *table(("Source distance", "PSF D80", "Effective area", "Focal length"), rows),
        "",
    ]
    return lines


def module_tilt(data, figures):
    """Pixel heights of the obdeect camera model against the model-file placement rule."""
    path = data.dir("sst.camera.pixel-assignment-ssts01")
    if path is None:
        return None
    try:
        from obdeect_validation.adapters.import_checks import _module_tilt_reference

        model = json.loads((path / f"camera-model-{TEL}.json").read_text())
        cfg_dir = next(path.glob("cfg/model/*/"))
        config = (cfg_dir / f"CTAO-{TEL}.cfg").read_text()
        coefficients = [
            float(v)
            for v in re.search(
                r"^focal_surface_parameters\s*=\s*(.+)$", config, re.MULTILINE
            )
            .group(1)
            .split()
        ]
        layout = Table.read(
            next(cfg_dir.glob("camera_pixel_layout-*.ecsv")), format="ascii.ecsv"
        )
    except OSError, StopIteration, AttributeError, ImportError:
        return None
    x, y = np.asarray(layout["x_cm"], float), np.asarray(layout["y_cm"], float)
    modules = np.asarray(layout["module"])
    _, _, z = _module_tilt_reference(coefficients, x, y, modules)
    z = 10 * (z + np.asarray(layout["z_offset_cm"], float))  # mm
    pixels = model["pixels"]
    order = np.argsort(pixels["id"])[np.argsort(np.argsort(layout["pixel_id"]))]
    z_obd = 1000 * np.asarray(pixels["z"], float)[order]
    error = z_obd - z
    radius = np.hypot(x, y)
    outer = modules[np.argmax(radius)]
    members = modules == outer
    along = (x * x[members].mean() + y * y[members].mean()) / np.hypot(
        x[members].mean(), y[members].mean()
    )
    figure, (left, right) = plt.subplots(
        1, 2, figsize=(8.4, 3.5), width_ratios=[1.25, 1], layout="constrained"
    )
    left.plot(
        along[members], z[members], "o", color=SIM, label="expected (inclined module)"
    )
    left.plot(
        along[members],
        z_obd[members],
        "s",
        color=OBD,
        mfc="white",
        label="obdeect camera model",
    )
    left.set_xlabel("radial position in an outer module (cm)")
    left.set_ylabel("pixel height (mm)")
    left.legend(loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=8.5)
    limit = np.abs(error).max()
    points = right.scatter(
        x, y, c=error, s=4.5, marker="s", cmap="RdBu_r", vmin=-limit, vmax=limit
    )
    right.set_aspect("equal")
    right.grid(False)
    right.set_xlabel("camera x (cm)")
    right.set_ylabel("camera y (cm)")
    figure.colorbar(points, ax=right, label="obdeect − expected height (mm)")
    save(figure, figures / "optics-module-tilt.png")
    spans = np.array([np.ptp(z_obd[modules == m]) for m in np.unique(modules)])
    expected = np.array([np.ptp(z[modules == m]) for m in np.unique(modules)])
    return float(np.abs(error).max()), float(spans.max()), float(expected.max())


def import_section(data, figures):
    lines = [
        "## Model import",
        "",
        (
            "The obdeect model and camera export are compared with the model parameter files "
            "(no sim_telarray run involved)."
        ),
        "",
    ]
    rows = []
    m = data.read("sst.import.surfaces-ssts01")
    if m:
        rows.append(
            (
                "Primary, secondary, focal-surface polynomials: largest height difference",
                f"{max(m['max_sag_difference_primary_cm'], m['max_sag_difference_secondary_frame_cm'], m['max_sag_difference_focal_surface_cm']):.1e} cm",
                "≤ 1e-4 cm; secondary after the importer's frame rotation",
            )
        )
    m = data.read("sst.import.segments-ssts01")
    if m:
        rows.append(
            (
                "Primary segments matched / largest position error",
                f"{m['unique_matches']} of {m['segments_file']} / {m['max_position_error_cm']:.1e} cm",
                (
                    f"segment 8 x = {m['segment_id8_x_cm']:.1f} cm, segment 15 (x, y) = "
                    f"({m['segment_id15_x_cm']:.1f}, {m['segment_id15_y_cm']:.1f}) cm "
                    "(IDs with reported document typos)"
                ),
            )
        )
    m, d = data.both("sst.import.obscurers-ssts01")
    if m:
        doc = d.get("plan_text_cm", {})
        rows.append(
            (
                "Obscurers vs model parameters: missing / largest length error",
                f"{m['obscurers_missing']} / {m['max_length_error_cm']:.1e} cm",
                (
                    "model vs design documents: camera body "
                    f"{m['camera_body_cm']:.0f} / {doc.get('camera_body', '?')} cm, depth "
                    f"{m['camera_depth_cm']:.0f} / {doc.get('camera_depth', '?')} cm, baffle z1 "
                    f"{m['baffle_z1_cm']:.1f} / {doc.get('baffle_z1', '?')} cm"
                ),
            )
        )
    m = data.read("sst.import.fov-ssts01")
    if m:
        rows.append(
            (
                "Field-of-view diameter (edge pixels)",
                f"{m['fov_obdeect_deg']:.4f}°",
                f"document {m['fov_documented_deg']}°; accepted ±0.01°",
            )
        )
    m = data.read("sst.import.fov-covered-ssts01")
    if m:
        rows.append(
            (
                "Field of view fully covered by pixels",
                f"{m['fully_covered_deg']:.3f}°",
                (
                    f"document {m['fully_covered_deg'] - m['fully_covered_error_deg']:.3f}°: "
                    f"**differs by {m['fully_covered_error_deg']:+.3f}°** (accepted ±0.01°)"
                ),
            )
        )
    m = data.read("sst.import.provenance-ssts01")
    if m:
        rows.append(
            (
                "Camera parameters ignored by the export",
                f"{m['ignored_count']} of {m['mapped_parameters'] + m['ignored_count']}",
                "",
            )
        )
    m = data.read("sst.import.camera-ssts01")
    if m:
        rows.append(
            (
                "Pixel positions (x, y) / module normals: largest error",
                f"{m['max_position_error_um']:.1e} µm / {m['max_normal_error']:.1e}",
                f"{m['pixels_model']} pixels",
            )
        )
        rows.append(
            (
                "Pixel height on the curved focal surface: largest error",
                f"**{m['max_z_error_um'] / 1000:.2f} mm**",
                "see figure",
            )
        )
    lines += table(("Quantity", "Result", "Reference or remark"), rows) + [""]
    tilt = module_tilt(data, figures)
    if tilt:
        error, flat, expected = tilt
        lines += fig("optics-module-tilt", "pixel heights of the camera modules")
        lines += [
            (
                f"**Finding:** the obdeect camera export has flat modules. All pixels of a module "
                f"have the same height (largest spread {flat:.2f} mm), while the sim_telarray placement "
                f"rule inclines each module along the focal surface (spread up to {expected:.2f} mm). "
                f"Module normals are exported correctly. Largest height error: {error:.2f} mm. "
                "The rule is that of sim_telarray (`sim_imaging.c`, `camera_setup_inclined_pixels`), "
                "applied to the layout and focal-surface parameters; heights were not read back from a "
                "sim_telarray run."
            ),
            "",
        ]
    return lines


def area_section(data, figures):
    case = "sst.req.area-map-ssts01"
    m, d = data.both(case)
    lines = [
        "## Geometric effective area across the field",
        "",
        (
            "Point sources on the axis and at five radii in x, y and diagonal directions; area without "
            "reflectivity, transmission or detection efficiency."
        ),
        "",
    ]
    if not m:
        return lines + ["No result in this run.", ""]
    rows = d["rows"]
    angle = np.array([np.hypot(*r["offset_deg"]) for r in rows])
    order = np.argsort(angle)
    rows = [rows[i] for i in order]
    angle = angle[order]
    radii = np.unique(np.round(angle, 2))

    def ring(key):
        v = np.array([r[key] for r in rows])
        sel = [np.round(angle, 2) == r for r in radii]
        return (
            np.array([v[s].mean() for s in sel]),
            np.array([v[s].std() for s in sel]),
        )

    limit = data.limit(case, "area_rel_worst", 100, 0.5)
    comparison_figure(
        figures / "optics-area-map.png",
        (radii, angle),
        ring("area_sim_m2"),
        ring("area_cand_m2"),
        100 * np.array([r["area_rel"] for r in rows]),
        100 * np.array([r["area_rel_se"] for r in rows]),
        limit,
        "off-axis angle (deg)",
        "geometric area (m²)",
    )
    lines += fig("optics-area-map", "geometric area against off-axis angle")
    lines += [
        (
            f"- Smallest area over the field: {m['area_min_sim_m2']:.2f} m² (sim_telarray), "
            f"{m['area_min_cand_m2']:.2f} m² (obdeect); requirement > 5 m²."
        ),
        (
            f"- Largest difference {pct(m['area_rel_worst'])} ± {100 * m['area_rel_worst_se']:.2f} % "
            f"(accepted ±{limit:g} %)."
        ),
        (
            f"- On axis: geometric area {m['area_axis_sim_m2']:.2f} m² (sim_telarray), "
            f"{m['area_axis_cand_m2']:.2f} m² (obdeect); effective area of the ray-tracing scan "
            f"{data.read('optics.scan-ssts-01-inf').get('area_on_axis_obd_m2', float('nan')):.2f} "
            f"m² (obdeect). The validation plan quotes {DOCUMENT_AREA_M2} m² from design documents "
            f"(with transmission {DOCUMENT_AREA_TRANSMISSION}). The definitions were not reconciled."
        ),
        "- Comparison with the ROBAST area map: not done (map not available as data).",
        "",
    ]
    return lines


def crosscheck_section(data, figures):
    lines = [
        "## Ray-tracing cross-checks",
        "",
        (
            "Identical photon sampling in both tools, no camera: point sources, flat field, "
            "sim_telarray-equivalent obscurers, and photon directions of a CORSIKA gamma-ray file."
        ),
        "",
    ]
    rows = []
    case = "sst.dbg.optics-point-flat-ssts01"
    for r in data.read(case, "details").get("rows", []):
        label = r["source"].replace(" deg", "°")
        for key, name in (("area_rel", "area"), ("d80_rel", "D80")):
            if key in r:
                limit = data.limit(case, f"{key}_worst", default=None)
                rows.append(
                    interval_row(f"{label}: {name}", r[key], r[f"{key}_se"], limit)
                )
    case = "sst.dbg.obscurers-ssts01"
    for r in data.read(case, "details").get("rows", []):
        rows.append(
            interval_row(
                f"equivalent obscurers, {r['direction'].replace('deg', '°')}: area",
                r["area_rel"],
                r["area_rel_se"],
                data.limit(case, "area_rel_worst"),
            )
        )
    case = "sst.dbg.optics-shower-directions-ssts01"
    m = data.read(case)
    if m:
        for key, name in (("area_rel", "area"), ("d80_rel", "image D80")):
            rows.append(
                interval_row(
                    f"shower directions: {name}",
                    m[key],
                    m[f"{key}_se"],
                    data.limit(case, key),
                )
            )
    if not rows:
        return lines + ["No result in this run.", ""]
    intervals(figures / "optics-crosschecks.png", rows, "difference (%)")
    lines += fig("optics-crosschecks", "differences of the ray-tracing cross-checks")
    lines += [INTERVAL_NOTE, ""]
    m = data.read("sst.dbg.obscurers-ssts01")
    if m:
        lines += [
            (
                "Size of the obscurers between the two mirrors in obdeect (camera back and side wall, "
                f"baffle): {pct(m['leg_obscurer_area_rel_axis'])} of the area on axis, up to "
                f"{pct(m['leg_obscurer_area_rel_worst'], 1)} at the largest of 0°, 2° and 4°. Explicit "
                "structure (masts, full geometry) was not tested: the model has none."
            ),
            "",
        ]
    return lines


def shadow_section(data, figures):
    front = data.read("sst.dbg.camera-front-ssts01", "details").get("rows", [])
    frame = data.read("sst.optics.window-frame-ssts01", "details").get("rows", [])
    lines = [
        "## Shadows absent from the reference configuration",
        "",
        (
            "Two effects neither compared configuration includes, quantified separately (no limits): "
            "the camera-front shadow (sim_telarray rebuilt with it enabled) and the camera window "
            "frame (obdeect only; frame height above the focal surface is not in the model)."
        ),
        "",
    ]
    if not front and not frame:
        return lines + ["No result in this run.", ""]
    figure, (left, right) = plt.subplots(1, 2, figsize=(8.2, 3.2), layout="constrained")
    left.plot(
        [r["offset_deg"] for r in front],
        [100 * r["area_rel"] for r in front],
        "o-",
        color=SIM,
    )
    left.set_title("camera front (sim_telarray build option)", fontsize=9)
    left.set_ylabel("area change (%)")
    left.set_xlabel("off-axis angle (deg)")
    heights = sorted({r["height_m"] for r in frame})
    for height, color in zip(heights, ORANGES, strict=False):
        sel = [r for r in frame if r["height_m"] == height]
        angle = np.array([np.hypot(*r["offset_deg"]) for r in sel])
        loss = np.array([-100 * r["area_loss"] for r in sel])
        radii = np.unique(np.round(angle, 2))
        right.plot(
            radii,
            [loss[np.round(angle, 2) == a].mean() for a in radii],
            "o-",
            color=color,
            label=f"frame at {100 * height:.0f} cm",
        )
    right.set_title("window frame (obdeect), mean over directions", fontsize=9)
    right.set_ylabel("area change (%)")
    right.set_xlabel("off-axis angle (deg)")
    right.legend(fontsize=8)
    save(figure, figures / "optics-shadows.png")
    lines += fig("optics-shadows", "area change by camera front and window frame")
    m = data.read("sst.dbg.camera-front-ssts01")
    w = data.read("sst.optics.window-frame-ssts01")
    if m and w:
        lines += [
            f"- Camera front: up to {pct(m['front_area_rel_worst'], 1)} of the geometric area.",
            (
                f"- Window frame at the field edge, largest over the directions: "
                f"{100 * w['area_loss_fov_edge_h2cm']:.0f} to "
                f"{100 * w['area_loss_fov_edge_h8cm']:.0f} % loss for the three assumed heights "
                f"(on axis at most {100 * w['area_loss_axis_max']:.1f} %)."
            ),
            "",
        ]
    return lines


def spectral_section(data, figures):
    lines = [
        "## Spectral and angular response",
        "",
        "Mirror reflectivity and camera filter are tables in wavelength and incidence angle.",
        "",
    ]
    m, d = data.both("sst.optics.analytic-envelope")
    t = data.read("optics.analytic-transmission-SSTS-design", "details")
    f = data.read("sst.req.detected-ssts-01", "details")
    if d and t and f:
        figure, axes = plt.subplots(1, 3, figsize=(9.6, 3.0), layout="constrained")
        theta = t["theta_deg"]
        axes[0].plot(
            theta,
            t["reference_values"],
            color=SIM,
            lw=3,
            alpha=0.6,
            label="sim_telarray formula",
        )
        axes[0].plot(theta, t["candidate_values"], color=OBD, ls="--", label="obdeect")
        axes[0].set_xlabel("off-axis angle (deg)")
        axes[0].set_ylabel("telescope transmission")
        axes[0].legend(fontsize=7.5)
        axes[1].plot(f["wavelength_nm"], f["fraction"], color=OBD, label="obdeect")
        axes[1].axhline(
            f["design_reference"],
            color=MODEL,
            ls="--",
            lw=1,
            label="design (incl. PDE)",
        )
        axes[1].set_xlabel("wavelength (nm)")
        axes[1].set_ylabel("fraction reaching focal surface")
        axes[1].set_ylim(0, 0.6)
        axes[1].legend(fontsize=7.5)
        inc = [r["incidence_deg"] for r in d["rows"]]
        axes[2].plot(
            inc,
            [100 * r["old_rel_error_mean"] for r in d["rows"]],
            "o-",
            color=INK,
            label="without fix",
        )
        axes[2].plot(
            inc,
            [100 * r["fixed_rel_error_mean"] for r in d["rows"]],
            "s--",
            color=MODEL,
            label="with fix",
        )
        axes[2].axhline(0, color=MODEL, lw=0.8)
        axes[2].set_xlabel("incidence angle (deg)")
        axes[2].set_ylabel("envelope / table − 1 (%)")
        axes[2].legend(fontsize=7.5)
        save(figure, figures / "optics-spectral.png")
        lines += fig(
            "optics-spectral", "transmission, detected fraction, reflectivity envelope"
        )
        commit = data.sim_commit() or ""
        build = (
            f"The sim_telarray build of the runs (commit {commit[:8]}) uses the corrected envelope."
            if commit.startswith(FIXED_ENVELOPE_COMMITS)
            else "Which envelope the sim_telarray build of the runs uses was not checked."
        )
        lines += [
            (
                f"- Detected light: {100 * f['fraction'][f['wavelength_nm'].index(400)]:.0f} % "
                "of the light reaches the focal surface at 400 nm, optical responses only "
                "(middle panel). The design value includes the photon detection efficiency and "
                "is not directly comparable."
            )
            if 400 in f["wavelength_nm"]
            else "- Middle panel: the design value includes the photon detection efficiency.",
            (
                f"- Transmission against off-axis angle: obdeect equals the sim_telarray formula "
                f"(largest difference {data.read('optics.analytic-transmission-SSTS-design')['max_abs_difference']:.1e}; "
                "the formula is re-implemented in the test, the compiled kernel is not called)."
            ),
            (
                "- Right panel: upper envelope of the 2-D reflectivity table without and with the "
                "correction of a known sim_telarray error, relative to the table. An envelope below "
                f"the table (negative values) is wrong. {build}"
            ),
        ]
    m = data.read("sst.optics.analytic-table-2d")
    if m:
        lines.append(
            f"- 2-D table lookup (reflectivity, filter) against bilinear interpolation: largest "
            f"difference {m['max_abs_difference']:.1e}. The per-photon C++ lookup is not exercised."
        )
    m = data.read("sst.req.uv-fraction-ssts01")
    if m:
        lines.append(
            f"- Muon images, fraction of p.e. from below 290 nm (requirement < 5 %): "
            f"{100 * m['uv_fraction_reference']:.2f} % sim_telarray, "
            f"{100 * m['uv_fraction_candidate']:.2f} % obdeect, difference "
            f"{100 * m['uv_fraction_diff']:+.2f} ± {100 * m['uv_fraction_diff_se']:.2f} points "
            "(accepted ±0.5)."
        )
    return lines + [""]


def recorded_section(data, figures):
    rows = []
    m = data.read("sst.optics.incidence-ssts-01")
    d = data.read("sst.optics.incidence-ssts-01", "details")
    if m:
        rows.append(
            (
                "Incidence angle on the focal surface, mean / RMS",
                f"{m['focal_inc_mean_deg']:.1f}° / {m['focal_inc_rms_deg']:.1f}°",
                (
                    f"document filter mean {d['sst_filter_reference_deg']:.0f}° (plan asks ±1°; "
                    f"difference {m['focal_inc_mean_deg'] - d['sst_filter_reference_deg']:+.1f}°)"
                ),
            )
        )
        rows.append(
            (
                "Mean incidence angle on primary / secondary",
                f"{m['primary_inc_mean_deg']:.1f}° / {m['secondary_inc_mean_deg']:.1f}°",
                "distributions not compared with sim_telarray",
            )
        )
    m = data.read("sst.optics.arrival-time-ssts01")
    if m:
        rows.append(
            (
                "Arrival-time RMS, point source 0–2° off axis",
                f"≤ {1000 * m['rms_max_ns']:.0f} ps",
                "obdeect only",
            )
        )
    m = data.read("sst.optics.loss-reasons-ssts-01")
    if m:
        rows.append(
            (
                "Photons on the sampled disc: detected / miss primary / blocked",
                (
                    f"{100 * m['frac_detected']:.1f} / {100 * m['frac_missed_primary']:.1f} / "
                    f"{100 * m['frac_blocked']:.1f} %"
                ),
                "obdeect only, on axis",
            )
        )
    m = data.read("sst.req.d68-ssts-01")
    if m:
        for angle in (0, 2):
            rows.append(
                (
                    f"D68 at {angle}°: around centroid / optimised centre",
                    (
                        f"{m[f'd68_centroid_{angle}deg_deg']:.4f}° / "
                        f"{m[f'd68_optimised_{angle}deg_deg']:.4f}°"
                    ),
                    "obdeect only",
                )
            )
    lines = ["## Quantities without a comparison", ""]
    lines += (
        table(("Quantity", "Value", "Remark"), rows) + [""]
        if rows
        else [
            "No result in this run.",
            "",
        ]
    )
    m, d = data.both("sst.optics.misalignment-ssts01")
    lines += [
        "## Primary segment misalignment",
        "",
        (
            "obdeect tilts the 18 primary segments individually (not available in sim_telarray). "
            "D80 is compared with a small-angle estimate; one random tilt realisation."
        ),
        "",
    ]
    if not m:
        return lines + ["No result in this run.", ""]
    sigma = [r["tilt_sigma_deg"] for r in d["rows"]]
    figure, axis = plt.subplots(figsize=(6.0, 3.2))
    axis.plot(sigma, [r["d80_cm"] for r in d["rows"]], "s-", color=OBD, label="obdeect")
    axis.plot(
        sigma,
        [r["d80_estimate_cm"] for r in d["rows"]],
        "^--",
        color=MODEL,
        label="small-angle estimate",
    )
    axis.axhline(
        m["d80_random_angle_cm"],
        color=INK,
        ls=":",
        lw=1,
        label="model Gaussian mirror scatter",
    )
    axis.set_xlabel("segment tilt, standard deviation per axis (deg)")
    axis.set_ylabel("D80 (cm)")
    axis.legend(fontsize=8.5)
    save(figure, figures / "optics-misalignment.png")
    lines += fig("optics-misalignment", "D80 against segment tilt")
    lines += [
        (
            f"obdeect and estimate agree within {100 * abs(m['d80_rel_estimate_worst']):.1f} %. The "
            "model's single Gaussian scatter angle gives the D80 of a segment tilt of "
            f"{m['tilt_sigma_equivalent_deg']:.4f}° standard deviation."
        ),
        "",
    ]
    return lines


def optics_page(data, out):
    page = out / "sst" / "optics.md"
    figures = page.parent / "figures"
    scan = "optics.scan-ssts-01-inf"
    rows = [
        data.row("IMP-01", "Surface polynomials", "sst.import.surfaces-ssts01"),
        data.row("IMP-02", "Primary segment positions", "sst.import.segments-ssts01"),
        data.row(
            "IMP-03", "Baffle, shadow plate, camera body", "sst.import.obscurers-ssts01"
        ),
        data.row(
            "IMP-04",
            "Pixel positions on the curved surface",
            "sst.import.camera-ssts01",
        ),
        data.row(
            "IMP-05", "Field of view fully covered", "sst.import.fov-covered-ssts01"
        ),
        data.row("OPT-01/02/03", "PSF, focal length, area; source at infinity", scan),
        data.row(
            "OPT-01/02/03", "The same; source at 10 km", "optics.scan-ssts-01-10km"
        ),
        data.row(
            "REQ-01", "Geometric area across the field", "sst.req.area-map-ssts01"
        ),
        data.row(
            "DBG-02",
            "Ray tracing, shower photon directions",
            "sst.dbg.optics-shower-directions-ssts01",
        ),
        data.row(
            "DBG-04",
            "Ray tracing, point sources and flat field",
            "sst.dbg.optics-point-flat-ssts01",
        ),
        data.row("DBG-05", "Equivalent obscurers", "sst.dbg.obscurers-ssts01"),
        data.row("DBG-06", "Camera-front shadow", "sst.dbg.camera-front-ssts01"),
        data.row("OPT-10", "Window frame", "sst.optics.window-frame-ssts01"),
        data.row("OPT-05", "2-D table lookup", "sst.optics.analytic-table-2d"),
        data.row("OPT-05", "Reflectivity envelope", "sst.optics.analytic-envelope"),
        data.row(
            "—",
            "Transmission against off-axis angle",
            "optics.analytic-transmission-SSTS-design",
        ),
        data.row("REQ-06", "UV fraction of muon images", "sst.req.uv-fraction-ssts01"),
        data.row("REQ-02", "Detected light fraction", "sst.req.detected-ssts-01"),
        data.row("REQ-08", "D68 and D80 definitions", "sst.req.d68-ssts-01"),
        data.row("OPT-04", "Incidence angles", "sst.optics.incidence-ssts-01"),
        data.row("OPT-06", "Photon loss reasons", "sst.optics.loss-reasons-ssts-01"),
        data.row(
            "OPT-07",
            "Secondary-mirror flasher, camera entrance (SSTS-12)",
            "sources.simtools-flasher-chain-sst",
        ),
        data.row("OPT-08", "Arrival-time spread", "sst.optics.arrival-time-ssts01"),
        data.row("OPT-09", "Segment misalignment", "sst.optics.misalignment-ssts01"),
    ]
    flash = data.read("sources.simtools-flasher-chain-sst")
    lines = [
        "# SST optics and model import",
        "",
        (
            f"{TEL}, simulation models 8.0.0: dual-mirror optics, curved focal surface. Reference: "
            "sim_telarray ray tracing unless stated."
        ),
        "",
        *summary_table(rows),
        *import_section(data, figures),
        "## PSF, effective area and focal length",
        "",
        (
            "Ray-tracing scan to 5° off axis in x, y and diagonal directions, 5 seeds, both tools "
            "analysed by simtools."
            + (
                f" The camera field ends at {fov['fov_obdeect_deg'] / 2:.1f}° off axis."
                if (fov := data.read("sst.import.fov-ssts01"))
                else ""
            )
        ),
        "",
        *scan_figures(data, figures),
    ]
    m = data.read(scan)
    if m:
        lines += [
            (
                f"- Source at infinity: PSF D80 {data.word(scan, 'psf_d80_rel_worst')}, effective "
                f"area {data.word(scan, 'eff_area_rel_worst')}, focal length "
                f"{data.word(scan, 'eff_flen_rel_worst')}: difference "
                f"{100 * m['eff_flen_rel_worst']:+.3f} ± {100 * m['eff_flen_rel_worst_se']:.3f} % "
                "at the deciding position"
                + (
                    "; the error exceeds a quarter of the accepted range."
                    if data.checks(scan).get("eff_flen_rel_worst", {}).get("status")
                    == "UNDERPOWERED"
                    else "."
                )
            ),
            (
                f"- Both tools differ from the model focal length by "
                f"{pct(m['f_eff_model_rel_sim'])} (sim_telarray) and {pct(m['f_eff_model_rel_obd'])} "
                "(obdeect). Cause not investigated."
            ),
            (
                f"- Prototype measurement R80 = {PROTOTYPE_R80_DEG:.3f} ± {PROTOTYPE_R80_ERR_DEG:.3f}° "
                "is shown as 2×R80; the simulated quantity is D80, which is not exactly 2×R80."
            ),
            (
                "- The sensitivity test scales the obdeect area and D80 results; it checks the "
                "comparison, not the ray tracing."
            ),
            "",
        ]
    lines += area_section(data, figures)
    lines += crosscheck_section(data, figures)
    if flash:
        lines += [
            (
                f"Secondary-mirror flasher (10 events): p.e. ratio obdeect/sim_telarray "
                f"{flash['pe_ratio']:.4f} ± {flash['pe_ratio_se']:.4f}, pixel image χ²/ndf "
                f"{flash['image_reduced_chi2']:.2f}. Its self-test and sensitivity test act on the "
                "result numbers only"
                + (
                    "; the self-test failed (sim_telarray against itself differs in the pixel "
                    "image)."
                    if data.self_test("sources.simtools-flasher-chain-sst") == "failed"
                    else "."
                )
                + " Emission and beam tests: calibration report."
            ),
            "",
        ]
    lines += shadow_section(data, figures)
    lines += spectral_section(data, figures)
    lines += recorded_section(data, figures)
    lines += sources(
        page,
        data,
        [
            (
                "Import",
                "sst/import-surfaces-ssts01.json",
                "import_checks.py",
                [
                    "sst.import.surfaces-ssts01",
                    "sst.import.segments-ssts01",
                    "sst.import.camera-ssts01",
                ],
            ),
            (
                "Obscurers, field of view",
                "sst/import-obscurers-ssts01.json",
                "sst_design.py",
                ["sst.import.obscurers-ssts01", "sst.import.fov-covered-ssts01"],
            ),
            (
                "Scans",
                "optics/scan-sst.json",
                "optics_scan.py",
                ["optics.scan-ssts-01-inf", "optics.scan-ssts-01-10km"],
            ),
            (
                "Area, cross-checks, shadows",
                "sst/req-area-map-ssts01.json",
                "sst_optics.py",
                [
                    "sst.req.area-map-ssts01",
                    "sst.dbg.optics-point-flat-ssts01",
                    "sst.dbg.obscurers-ssts01",
                    "sst.dbg.camera-front-ssts01",
                ],
            ),
            (
                "Spectral, recorded values",
                "sst/optics-analytic-envelope.json",
                "optics_details.py",
                ["sst.optics.incidence-ssts-01", "sst.req.detected-ssts-01"],
            ),
        ],
    )
    write_page(page, lines)
    return page


# ---------------------------------------------------------------- camera


def flasher_section(data, figures):
    lines = [
        "## Flat-field response",
        "",
        (
            "LED flasher light, identical photons for both camera simulations: five light levels of "
            "600 events (response test) and a 200-event run at one level. The read-out of the five "
            "levels is forced."
        ),
        "",
    ]
    case = "cal.flasher.response-ssts01"
    m = data.read(case)
    if not m:
        return lines + ["No result in this run.", ""]
    levels = sorted(
        int(k[3:].split("_")[0]) for k in m if re.fullmatch(r"lin\d+_pe_bias", k)
    )
    quantities = (
        ("pe_bias", "photoelectrons", data.limit(case, "lin1_pe_bias", 100, 1.0), "o"),
        (
            "charge_bias",
            "integrated charge",
            data.limit(case, "lin_charge_bias_worst", 100, 1.0),
            "s",
        ),
        (
            "resolution_rel_diff",
            "charge resolution",
            data.limit(case, "lin_resolution_rel_worst", 100),
            "^",
        ),
    )
    figure, axes = plt.subplots(1, 3, figsize=(9.4, 3.0), layout="constrained")
    x = [m[f"lin{k}_pe_sim_mean"] for k in levels]
    for axis, (key, name, limit, marker) in zip(axes, quantities, strict=True):
        y = np.array([100 * m[f"lin{k}_{key}"] for k in levels])
        err = np.array([100 * Z90 * m.get(f"lin{k}_{key}_se", 0) for k in levels])
        if limit is not None:
            axis.axhspan(-limit, limit, color=BAND, alpha=0.12, lw=0)
        axis.axhline(0, color=MODEL, lw=0.8)
        axis.errorbar(x, y, err, fmt=marker, color=INK, capsize=2)
        axis.set_xscale("log")
        axis.set_title(name if limit is not None else f"{name} (no limit)", fontsize=9)
        axis.set_xlabel("light level (p.e. per pixel)")
        span = 1.25 * max(np.abs(y + np.sign(y) * err).max(), limit or 0)
        axis.set_ylim(-span, span)
    axes[0].set_ylabel("obdeect − sim_telarray (%)")
    save(figure, figures / "camera-response.png")
    lines += fig("camera-response", "camera response differences against light level")
    charge_limit = data.limit(case, "lin_charge_bias_worst", 100, 1.0)
    beyond = [
        f"{pct(m[f'lin{k}_charge_bias'])} ± {100 * m[f'lin{k}_charge_bias_se']:.2f} % at {k} p.e."
        for k in levels
        if 100 * (abs(m[f"lin{k}_charge_bias"]) + Z90 * m[f"lin{k}_charge_bias_se"])
        > charge_limit
    ]
    pe = [100 * m[f"lin{k}_pe_bias"] for k in levels]
    lines += [
        (
            f"- Photoelectrons: {min(pe):+.2f} to {max(pe):+.2f} % over the levels "
            f"(accepted ±{data.limit(case, 'lin1_pe_bias', 100, 1.0):g} %)."
        ),
        (
            "- Integrated charge, levels with a 90 % interval reaching beyond "
            f"±{charge_limit:g} %: {'; '.join(beyond) if beyond else 'none'}"
            + ("" if beyond else ".")
        ),
        (
            "- Trigger times of this test are not compared: with forced read-out sim_telarray "
            "reports the median photoelectron time, not a trigger time. See the trigger page."
        ),
    ]
    f = data.read("camera.flasher-ssts01-8.0.0")
    if f:
        lines.append(
            f"- 200-event run: p.e. {pct(f['pe_bias'])}, charge {pct(f['charge_bias'])}, pulse "
            f"width {pct(f['pulse_fwhm_bias'])} (accepted ±1, ±1, ±3 %)."
        )
    return lines + [""]


def range_section(data, figures):
    lines = [
        "## Large signals",
        "",
        "Charge from 1 to 5000 p.e. per pixel (pulse shape deformation is modelled by neither tool).",
        "",
    ]
    case = "sst.camera.range-ssts01"
    m, d = data.both(case)
    if m:
        rows = d["table"]
        x = [r["level_pe"] for r in rows]
        limit = data.limit(case, "range_charge_bias_worst", 100, 1.0)
        figure, axis = plt.subplots(figsize=(6.0, 2.6))
        axis.axhspan(-limit, limit, color=BAND, alpha=0.12, lw=0)
        axis.axhline(0, color=MODEL, lw=0.8)
        axis.plot(x, [100 * r["bias"] for r in rows], "o-", color=INK)
        axis.set_xscale("log")
        axis.set_xlabel("p.e. per pixel")
        axis.set_ylabel("charge difference (%)")
        save(figure, figures / "camera-range.png")
        lines += fig("camera-range", "charge difference up to 5000 p.e.")
        worst = max(rows, key=lambda r: abs(r["bias"]))["level_pe"]
        lines += [
            (
                f"- Largest difference {pct(m['range_charge_bias_worst'])} ± "
                f"{100 * m['range_charge_bias_worst_se']:.2f} % at {worst:g} p.e. (accepted "
                f"±{limit:g} %): "
                f"{interval_text(m['range_charge_bias_worst'], m['range_charge_bias_worst_se'], limit / 100)}."
            ),
            (
                f"- Limit of the test: the largest ADC sample is {m['max_sample_cand']} (obdeect) and "
                f"{m['max_sample_sim']} (sim_telarray), below the clipping value 65535; "
                "**clipping is not tested**."
            ),
        ]
    else:
        lines.append("No result in this run.")
    chunk = data.runs.result("camera.linearity-ssts01-8.0.0-c0")
    if chunk.get("status") == "ERROR" and "MAX_PHOTOELECTRONS" in str(
        chunk.get("metric_error")
    ):
        lines.append(
            "- **Cell saturation, linearity and transfer function (CAM-03): no result.** The test "
            "did not run: its highest light level exceeds the sim_telarray limit of photoelectrons "
            "per event, so the test definition has to be changed."
        )
    elif chunk.get("status") == "ERROR":
        lines.append(
            "- **Cell saturation, linearity and transfer function (CAM-03): no result.** The test "
            "did not run."
        )
    return lines + [""]


def single_pe_section(data, figures):
    case = "camera.single-pe-ssts01-8.0.0"
    lines = [
        "## Single photoelectron spectrum",
        "",
        "Flat illumination, 10000 events; charge of every pixel and event.",
        "",
    ]
    m = data.read(case)
    chunks = data.chunks(case)
    if not m or not chunks:
        return lines + ["No result in this run.", ""]
    low, high = np.percentile(chunks[0]["q_sim"], [0.01, 99.9])
    edges = np.linspace(low, high, 90)
    counts = {
        k: sum(np.histogram(c[f"q_{k}"], edges)[0] for c in chunks)
        for k in ("sim", "native")
    }
    centres = 0.5 * (edges[1:] + edges[:-1])
    use = (counts["sim"] > 200) & (counts["native"] > 200)
    sim, obd = counts["sim"][use].astype(float), counts["native"][use].astype(float)
    ratio = obd / sim
    comparison_figure(
        figures / "camera-spe.png",
        centres[use],
        sim,
        obd,
        100 * (ratio - 1),
        100 * ratio * np.sqrt(1 / sim + 1 / obd),
        None,
        "integrated charge (ADC counts)",
        "pixel entries",
        logy=True,
    )
    light = np.mean([c["pe_sim"].mean() for c in chunks])
    lines += fig("camera-spe", "single photoelectron charge spectrum")
    limit = data.limit(case, "spe_charge_bias", 100, 1.0)
    missed = data.sensitivity(case) == "missed"
    lines += [
        f"- Mean light level: {light:.2f} p.e. per pixel and event (sim_telarray).",
        (
            f"- **Mean charge {data.word(case, 'spe_charge_bias')}: "
            f"{pct(m['spe_charge_bias'])} ± "
            f"{100 * m['spe_charge_bias_se']:.2f} %** (accepted ±{limit:g} %). Cause not investigated."
        ),
        (
            f"- Spectrum shape: smallest corrected p-value {m['spe_spectrum_holm_min_p']:.3f} "
            f"(limit 0.001: {data.word(case, 'spe_spectrum_holm_min_p')})."
        ),
        (
            f"- Gain from photon statistics: {pct(m['spe_photostat_rel_diff'])} "
            f"(accepted ±1 %: {data.word(case, 'spe_photostat_rel_diff')}). Gain from the spectrum fit: "
            f"{pct(m['spe_gain_rel_diff'], 1)} ± {100 * m['spe_gain_rel_diff_se']:.1f} % "
            f"(result: {data.word(case, 'spe_gain_rel_diff')})."
        ),
    ]
    if missed:
        lines.append(
            "- The sensitivity test (obdeect charge × 0.98) was **missed** by the mean-charge "
            "check: the injected error reduced the measured difference into the accepted range."
        )
    return lines + [""]


def resolution_timing_section(data, figures):
    lines = [
        "## Intensity and time resolution",
        "",
        (
            "Flasher light of fixed intensity with night-sky background (NSB) of 40 and 750 MHz; "
            "resolution is the standard deviation over the mean of the pixel charge."
        ),
        "",
    ]
    case = "sst.req.intensity-resolution-ssts01"
    m, d = data.both(case)
    if m:
        rows = d["table"]
        figure, (top, low) = plt.subplots(
            2, 1, figsize=(6.4, 4.6), sharex=True, height_ratios=[2.4, 1.3]
        )
        limit = data.limit(case, "resolution_rel_worst", 100, 3.0)
        low.axhspan(-limit, limit, color=BAND, alpha=0.12, lw=0)
        low.axhline(0, color=MODEL, lw=0.8)
        for nsb, ls in (("40MHz", "-"), ("750MHz", "--")):
            sel = [r for r in rows if r["nsb"] == nsb]
            x = [r["photons"] for r in sel]
            sim = np.array([r["resolution_sim"] for r in sel])
            cand = np.array([r["resolution_cand"] for r in sel])
            label = nsb.replace("MHz", " MHz")
            top.plot(x, sim, "o", ls=ls, color=SIM, label=f"sim_telarray, {label}")
            top.plot(
                x, cand, "s", ls=ls, color=OBD, mfc="white", label=f"obdeect, {label}"
            )
            low.plot(
                x,
                100 * (cand / sim - 1),
                "o" if nsb == "40MHz" else "D",
                ls=ls,
                color=INK,
                label=label,
            )
        top.set_yscale("log")
        low.set_xscale("log")
        top.legend(fontsize=8, ncols=2, handlelength=4)
        low.legend(fontsize=7.5, ncols=2, handlelength=4)
        top.set_ylabel("charge resolution")
        low.set_ylabel("difference (%)")
        low.set_ylim(-1.4 * limit, 1.4 * limit)
        low.set_xlabel("photons per pixel")
        save(figure, figures / "camera-resolution.png")
        lines += fig(
            "camera-resolution", "intensity resolution against photons per pixel"
        )
        lines += [
            (
                f"- Resolution: largest difference {pct(m['resolution_rel_worst'])} ± "
                f"{100 * m['resolution_rel_worst_se']:.2f} % (accepted ±{limit:g} %): "
                f"{interval_text(m['resolution_rel_worst'], m['resolution_rel_worst_se'], limit / 100)}."
            ),
            (
                f"- Mean charge: largest difference {pct(m['charge_bias_worst'])} ± "
                f"{100 * m['charge_bias_worst_se']:.2f} % (accepted "
                f"±{data.limit(case, 'charge_bias_worst', 100, 1.0):g} %): "
                f"{interval_text(m['charge_bias_worst'], m['charge_bias_worst_se'], data.limit(case, 'charge_bias_worst', 1, 0.01))}."
            ),
            (
                "- 40 events per condition and one realisation of the channel-to-channel spreads "
                "per tool; the quoted errors do not include the realisation-to-realisation scatter."
            ),
            "",
        ]
    rows = []
    for case, names in (
        (
            "sst.req.time-resolution-ssts01",
            {
                "pe5": "5 p.e. with NSB",
                "ph20": "20 photons",
                "ph200": "200 photons",
                "ph2000": "2000 photons",
            },
        ),
        ("sst.camera.timing-flasher-ssts01", {"flash": "100 p.e. flash"}),
    ):
        m, d = data.both(case)
        if not m:
            continue
        limit = data.limit(case, "time_spread_rel_worst", default=0.03)
        for r in d["relative"]:
            key = r["condition"]
            label = (
                f"{names.get(key, key)} ({m[f'time_spread_sim_{key}_ns']:.3f} / "
                f"{m[f'time_spread_cand_{key}_ns']:.3f} ns)"
            )
            rows.append(interval_row(label, r["value"], r["se"], limit))
    if rows:
        intervals(
            figures / "camera-timing.png",
            rows,
            "difference of the pulse-time spread (%)",
        )
        lines += fig("camera-timing", "pulse time spread differences")
        lines += [
            INTERVAL_NOTE + " Labels: spread of sim_telarray / obdeect.",
            "",
        ]
        case = "sst.req.time-resolution-ssts01"
        m, d = data.both(case)
        if m:
            limit = data.limit(case, "time_spread_rel_worst", default=0.03)
            others = [r for r in d["relative"] if r["condition"] != "pe5"]
            rest = all(abs(r["value"]) + Z90 * r["se"] <= limit for r in others)
            met = max(m["time_spread_cand_pe5_ns"], m["time_spread_sim_pe5_ns"]) < 2
            lines += [
                (
                    f"**At 5 p.e. the pulse-time spread differs: "
                    f"{m['time_spread_cand_pe5_ns']:.2f} ns (obdeect) against "
                    f"{m['time_spread_sim_pe5_ns']:.2f} ns.** "
                    + ("Both meet the requirement of < 2 ns. " if met else "")
                    + ("Higher light levels agree. " if rest else "")
                    + "Cause not investigated."
                ),
                "",
            ]
    return lines


def pedestal_section(data, figures):
    case = "camera.pedestal-nsb-ssts01-8.0.0"
    lines = [
        "## Pedestal and night-sky background",
        "",
        "Forced read-out without signal light at NSB 0, ×1, ×5 and ×20 of the nominal rate.",
        "",
    ]
    chunks, i = [], 0
    while data.read(f"{case}-c{i}"):
        chunks.append(data.read(f"{case}-c{i}"))
        i += 1
    if chunks:
        levels = [("off", "0"), ("nsb1", "×1"), ("nsb5", "×5"), ("nsb20", "×20")]
        x = np.array([name for _, name in levels])

        def stat(key):
            v = np.array([[c[key.format(tag)] for c in chunks] for tag, _ in levels])
            return v.mean(axis=1), v.std(axis=1, ddof=1) / np.sqrt(v.shape[1])

        sim = stat("pedestal_{}_rms_sim_adc")
        obd = stat("pedestal_{}_rms_native_adc")
        diff = stat("pedestal_{}_rms_ratio_minus_one")
        mean = stat("pedestal_{}_mean_diff_adc")
        comparison_figure(
            figures / "camera-pedestal.png",
            x,
            sim[0],
            obd[0],
            100 * diff[0],
            100 * Z90 * diff[1],
            data.limit(case, "pedestal_nsb1_rms_ratio_minus_one", 100, 2.0),
            "NSB rate (× nominal)",
            "pedestal RMS (ADC counts)",
        )
        lines += fig("camera-pedestal", "pedestal RMS against NSB level")
        ticks = ", ".join(n for _, n in levels)
        lines += [
            (
                f"Pedestal RMS: largest difference {100 * np.abs(diff[0]).max():.2f} % "
                f"(accepted ±{data.limit(case, 'pedestal_nsb1_rms_ratio_minus_one', 100, 2.0):g} %)."
            ),
            "",
            (
                f"Pedestal mean differences at NSB {ticks} (ADC counts, accepted ±0.5): "
                f"{', '.join(f'{v:+.2f}' for v in mean[0])}."
            ),
        ]
        merged = data.runs.result(case).get("status")
        if merged == "ERROR":
            lines.append(
                f"**No formal result:** combining the {len(chunks)} parts timed out. The numbers "
                "and figure are the mean over the parts."
            )
        lines.append("")
    else:
        lines += ["No result in this run.", ""]
    checks = data.checks("site.nsb.moon-levels-ssts01")
    accidental = [
        f"×{level}: {pct(e['actual'], 1)} ± {100 * e['se']:.1f} %"
        for level in (5, 20)
        if (e := checks.get(f"bias_worst_ratio_minus_1_x{level}")) and e.get("se")
    ]
    if accidental:
        lines += [
            (
                "Accidental trigger rate at moonlight NSB, worst threshold, obdeect − sim_telarray "
                f"(accepted ±10 %): {'; '.join(accidental)}. "
                + " ".join(
                    f"×{level}: {data.word('site.nsb.moon-levels-ssts01', f'bias_worst_ratio_minus_1_x{level}')}."
                    for level in (5, 20)
                )
            ),
            "",
        ]
    rows = []
    for case, label in (
        ("site.nsb.pixel-rate-ssts01", ""),
        ("site.nsb.zenith-ssts01", ""),
        ("site.nsb.moon-levels-ssts01", "moonlight "),
    ):
        m = data.read(case)
        for key in m:
            match = re.fullmatch(r"(nsb(\d+)_z(\d+))_rate_ratio_minus_one", key)
            if not match or (case.startswith("site.nsb.zenith") and match[3] == "20"):
                continue
            rows.append(
                interval_row(
                    f"{label}NSB ×{match[2]}, zenith {match[3]}°: pixel p.e. rate",
                    m[key],
                    m[f"{key}_se"],
                    data.limit(case, key, default=0.02),
                )
            )
    if rows:
        intervals(figures / "camera-nsb-rate.png", rows, "difference (%)")
        lines += fig("camera-nsb-rate", "NSB pixel rate differences")
        lines += [
            INTERVAL_NOTE
            + " Rate derived from the pedestal variance; band ±2 % where the run "
            "states no range for a line.",
            "",
            (
                "The dark/moon ratio and reference-spectrum folding tests compare two simtools "
                "calculations and do not involve obdeect: see the atmosphere and site report."
            ),
            "",
        ]
    return lines


def baseline_section(data):
    case = "sst.camera.ac-baseline-ssts01"
    m = data.read(case)
    lines = [
        "## Baseline around a bright flash (AC coupling)",
        "",
        (
            "About 500 p.e. per pixel at NSB ×20; baseline shift against no NSB, before the pulse and "
            "after it."
        ),
        "",
    ]
    if not m:
        return lines + ["No result in this run.", ""]
    limit = data.limit(case, "baseline_pre_diff_adc", default=0.5)
    rows = [
        (
            name,
            f"{m[f'baseline_{key}_shift_sim_adc']:+.2f}",
            f"{m[f'baseline_{key}_shift_cand_adc']:+.2f}",
            f"{m[f'baseline_{key}_diff_adc']:+.2f} ± {m[f'baseline_{key}_diff_adc_se']:.2f}",
        )
        for key, name in (("pre", "before the pulse"), ("tail", "after the pulse"))
    ]
    lines += table(
        ("Window", "sim_telarray (ADC)", "obdeect (ADC)", "Difference (ADC)"), rows
    )
    return lines + [
        "",
        (
            (
                f"**Both differences exceed ±{limit:g} ADC counts.** "
                if min(
                    abs(m["baseline_pre_diff_adc"]), abs(m["baseline_tail_diff_adc"])
                )
                > limit
                else f"Accepted difference: ±{limit:g} ADC counts. "
            )
            + f"Before the pulse the shift is {m['baseline_pre_shift_sim_adc']:+.2f} ADC counts in "
            f"sim_telarray and {m['baseline_pre_shift_cand_adc']:+.2f} in obdeect (zero expected "
            "with AC coupling). Cause not investigated. The reference self-test applies the same "
            f"±{limit:g} limit to the shift itself, which sim_telarray does not meet."
        ),
        "",
    ]


def moon_section(data, figures):
    case = "sst.camera.moon-ssts01"
    lines = [
        "## Moonlight operation (NSB ×1, ×5, ×20)",
        "",
        (
            "Pedestal, accidental trigger rate and flash trigger fraction, threshold raised per level. "
            "Trigger runs set the random gain, efficiency, threshold and discriminator-width spreads to zero in both "
            "tools."
        ),
        "",
    ]
    m = data.read(case)
    levels = sorted(
        float(k.split("_x")[1])
        for k in m
        if re.fullmatch(r"trigger_fraction_diff_x[\d.]+", k)
    )
    if not levels:
        return lines + [
            "**Not run:** this test has no result in the runs used here.",
            "",
        ]
    rows = []
    for level in (f"{x:g}" for x in levels):
        for key, name, default, factor in (
            (f"pedestal_nsb{level}_rms_ratio_minus_one", "pedestal RMS (%)", 0.02, 100),
            (f"rate_ratio_minus_one_x{level}", "accidental rate (%)", 0.1, 100),
            (f"trigger_fraction_diff_x{level}", "trigger fraction (points)", 0.02, 100),
        ):
            if key in m:
                rows.append(
                    interval_row(
                        f"×{level}: {name}",
                        m[key],
                        m[f"{key}_se"],
                        data.limit(case, key, default=default),
                        factor,
                    )
                )
    intervals(figures / "camera-moon.png", rows, "difference (unit of each line)")
    lines += fig("camera-moon", "moonlight differences per NSB level")
    checks = data.checks(case)
    open_ = []
    for name, entry in checks.items():
        match = re.fullmatch(r"pedestal_nsb(\d+)_rms_ratio_minus_one", name)
        if match and entry.get("status") != "PASS":
            open_.append(
                f"pedestal RMS at ×{match[1]} {data.word(case, name)}, "
                f"{pct(entry['actual'])} ± {100 * entry['se']:.2f} %"
            )
    others = [
        e["status"]
        for n, e in checks.items()
        if not n.endswith("rms_ratio_minus_one") and e.get("status") != "REC"
    ]
    lines += [INTERVAL_NOTE, ""]
    if others and all(x == "PASS" for x in others):
        lines += [
            (
                "Trigger fraction, accidental rate and pedestal mean agree at all levels. "
                + (
                    f"Not agreed: {'; '.join(open_)}."
                    if open_
                    else "Pedestal RMS agrees."
                )
            ),
            "",
        ]
    return lines


def camera_page(data, out):
    page = out / "sst" / "camera.md"
    figures = page.parent / "figures"
    linearity = "camera.linearity-ssts01-8.0.0-c0"
    rows = [
        data.row(
            "CAL-FL-04",
            "Flat-field response at five levels",
            "cal.flasher.response-ssts01",
        ),
        data.row("CAM-02", "Flasher events", "camera.flasher-ssts01-8.0.0"),
        data.row("CAM-05", "Charge up to 5000 p.e.", "sst.camera.range-ssts01"),
        data.row("CAM-03", "Saturation and linearity", linearity),
        data.row("CAM-01", "Single p.e. spectrum", "camera.single-pe-ssts01-8.0.0"),
        data.row(
            "REQ-04", "Intensity resolution", "sst.req.intensity-resolution-ssts01"
        ),
        data.row("REQ-05", "Time resolution", "sst.req.time-resolution-ssts01"),
        data.row(
            "CAM-06", "Pulse-time spread, flash", "sst.camera.timing-flasher-ssts01"
        ),
        data.row("CAM-02", "Pedestal with NSB", "camera.pedestal-nsb-ssts01-8.0.0"),
        data.row("—", "NSB pixel rate", "site.nsb.pixel-rate-ssts01"),
        data.row("—", "NSB pixel rate against zenith angle", "site.nsb.zenith-ssts01"),
        data.row(
            "—",
            "NSB ×5, ×20: pedestal and accidental rate",
            "site.nsb.moon-levels-ssts01",
        ),
        data.row(
            "CAM-04", "Baseline with AC coupling", "sst.camera.ac-baseline-ssts01"
        ),
        data.row("CAM-08", "Moonlight operation", "sst.camera.moon-ssts01"),
        data.row(
            "CAM-07", "Pixel of each photon", "sst.camera.pixel-assignment-ssts01"
        ),
    ]
    lines = [
        "# SST camera",
        "",
        (
            f"{TEL}, simulation models 8.0.0. Reference: the sim_telarray camera simulation fed with "
            "the same photons; candidate: the obdeect camera."
        ),
        "",
        *summary_table(rows),
        *flasher_section(data, figures),
        *range_section(data, figures),
        *single_pe_section(data, figures),
        *resolution_timing_section(data, figures),
        *pedestal_section(data, figures),
        *baseline_section(data),
        *moon_section(data, figures),
        "## Pixel of each photon on the curved focal surface",
        "",
    ]
    m = data.read("sst.camera.pixel-assignment-ssts01")
    if m:
        lines += [
            "Same photon hits located by obdeect and sim_telarray, mirror scatter off.",
            "",
            (
                f"**{m['pixel_mismatches']} of {m['photons_compared']} photons "
                f"({100 * m['pixel_mismatch_fraction']:.1f} %) are assigned differently** (accepted "
                f"0.001 %). Not traced by obdeect: {m['not_traced_by_obdeect_fraction']:.1e} (accepted "
                "1e-5), which also fails the reference self-test. The obdeect camera model used here "
                "has flat modules (see [optics page](optics.md#model-import)); whether this causes the "
                "mismatch has not been tested."
            ),
            "",
        ]
    else:
        lines += ["No result in this run.", ""]
    lines += [
        "## Not simulated by either tool",
        "",
        (
            "Electrical and window-reflected cross talk, SiPM gain and efficiency drop under high NSB, "
            "recovery above saturation, angle dependence of the photon detection efficiency, pulse "
            "shape deformation. Agreement here says nothing about these effects; no test exists."
        ),
        "",
        *sources(
            page,
            data,
            [
                (
                    "Flat field",
                    "cal/flasher-response.json",
                    "camera_stimuli.py",
                    ["cal.flasher.response-ssts01"],
                ),
                (
                    "Flasher, single p.e., pedestal",
                    "camera/single-pe-8.0.0.json",
                    "camera_stimuli.py",
                    [
                        "camera.flasher-ssts01-8.0.0",
                        "camera.single-pe-ssts01-8.0.0",
                        "camera.pedestal-nsb-ssts01-8.0.0-c*",
                    ],
                ),
                (
                    "Linearity",
                    "camera/linearity-8.0.0.json",
                    "camera_stimuli.py",
                    ["camera.linearity-ssts01-8.0.0-c*"],
                ),
                (
                    "Range, resolution, timing, baseline, moonlight",
                    "sst/camera-moon-ssts01.json",
                    "sst_camera.py",
                    [
                        "sst.camera.range-ssts01",
                        "sst.req.intensity-resolution-ssts01",
                        "sst.req.time-resolution-ssts01",
                        "sst.camera.ac-baseline-ssts01",
                        "sst.camera.moon-ssts01",
                    ],
                ),
                (
                    "NSB rates",
                    "site/nsb-pixel-rate.json",
                    "site_nsb_rate.py",
                    ["site.nsb.pixel-rate-ssts01", "site.nsb.zenith-ssts01"],
                ),
                (
                    "Pixel assignment",
                    "sst/camera-pixel-assignment-ssts01.json",
                    "sst_optics.py",
                    ["sst.camera.pixel-assignment-ssts01"],
                ),
            ],
        ),
    ]
    write_page(page, lines)
    return page


# ---------------------------------------------------------------- trigger


def topology_section(data, figures):
    case = "sst.trg.topology-design-ssts01"
    m = data.read(case)
    lines = [
        "## Trigger topology",
        "",
        (
            "Design: analog sum of 4 neighbouring pixels, coincidence of 2 neighbouring 4-pixel "
            "patches. Both model descriptions are compared group by group."
        ),
        "",
    ]
    path = data.dir(case)
    if not m or path is None:
        return lines + ["No result in this run.", ""]
    model_file = path / "trigger-model.json"
    if model_file.is_file():
        model = json.loads(model_file.read_text())
        x = 100 * np.asarray(model["pixels"]["x"])
        y = 100 * np.asarray(model["pixels"]["y"])
        groups = model["trigger"]["groups"]
        size = 100 * model["pixel_size"]
        figure, axis = plt.subplots(figsize=(4.6, 4.2))
        near = (np.abs(x) < 6) & (np.abs(y) < 6)
        axis.scatter(x[near], y[near], s=12, color="#cccccc", marker="s")
        middle = np.hypot(x, y)
        ordered = sorted(groups, key=lambda g: middle[g["pixels"]].sum())
        shown, used = [], set()
        for group in ordered:
            members = [
                [p, *extra]
                for p, extra in zip(group["pixels"], group["presum_from"], strict=True)
            ]
            flat = {p for patch in members for p in patch}
            if flat & used or any(abs(x[p]) > 5 or abs(y[p]) > 5 for p in flat):
                continue
            used |= flat
            shown.append(members)
            if len(shown) == 3:
                break
        for members, color in zip(shown, (SIM, OBD, "#1baf7a"), strict=False):
            for i, patch in enumerate(members):
                axis.scatter(
                    x[patch],
                    y[patch],
                    s=75,
                    marker="s",
                    color=color,
                    alpha=1.0 if i == 0 else 0.45,
                )
        axis.set_aspect("equal")
        axis.set_xlim(-6, 6)
        axis.set_ylim(-6, 6)
        axis.set_xlabel("camera x (cm)")
        axis.set_ylabel("camera y (cm)")
        axis.set_title(
            f"three example trigger groups (pixel {size:.1f} cm)", fontsize=9
        )
        save(figure, figures / "trigger-topology.png")
        lines += fig(
            "trigger-topology", "example trigger groups, two 4-pixel patches each"
        )
        lines.append("Each colour is one group: two patches (dark and light shade).")
        lines.append("")
    return lines + [
        (
            f"{m['topology_obdeect_groups']} groups in obdeect, {m['topology_config_groups']} in the "
            f"sim_telarray camera file; unmatched: {m['topology_unmatched_groups']}; groups not of the "
            f"design shape: {m['design_group_size_mismatches'] + m['design_patch_shape_mismatches']}; "
            f"non-neighbouring: {m['design_non_neighbour_groups']}."
        ),
        "",
    ]


def turnon_section(data, figures):
    case = "camera.trigger-ssts01-8.0.0"
    lines = [
        "## Turn-on, full-camera flasher",
        "",
        (
            "Trigger fraction against flasher intensity, 2000 events per intensity, all channel "
            "spreads on."
        ),
        "",
    ]
    m = data.read(case)
    chunks = data.chunks(case)
    if m and chunks:
        keys = sorted(
            (k[: -len("__ref")] for k in chunks[0].files if k.endswith("__ref")),
            key=lambda k: int(k[1:]),
        )
        x = np.array([int(k[1:]) for k in keys])
        flags = {
            tool: [np.concatenate([c[f"{k}__{tool}"] for c in chunks]) for k in keys]
            for tool in ("ref", "cand")
        }
        sim = np.array([f.mean() for f in flags["ref"]])
        obd = np.array([f.mean() for f in flags["cand"]])
        diff = [
            c.astype(float) - r
            for r, c in zip(flags["ref"], flags["cand"], strict=True)
        ]
        comparison_figure(
            figures / "trigger-turnon.png",
            x,
            sim,
            obd,
            100 * (obd - sim),
            np.array([100 * Z90 * v.std(ddof=1) / np.sqrt(v.size) for v in diff]),
            data.limit(case, "trigger_fraction_diff_worst", 100, 2.0),
            "LED photons per pixel",
            "trigger fraction",
            difference_label="difference (points)",
        )
        lines += fig("trigger-turnon", "trigger fraction against flasher intensity")
        lines += [
            (
                f"- Worst difference {100 * m['trigger_fraction_diff_worst']:+.1f} ± "
                f"{100 * m['trigger_fraction_diff_worst_se']:.1f} points (accepted "
                f"±{data.limit(case, 'trigger_fraction_diff_worst', 100, 2.0):g}): "
                f"{data.word(case, 'trigger_fraction_diff_worst')}."
            ),
            (
                f"- **Weak test:** only {m['turnon_transition_points']} intensity lies between 0 and "
                f"100 %, so the turn-on shape and 50 % point are not measured. About "
                f"{m['trigger_fraction_events_required']} events would be needed for the accepted "
                "range."
            ),
            "",
        ]
    else:
        lines += ["No result in this run.", ""]
    case = "sst.trg.turnon-image-ssts01"
    lines += [
        "## Turn-on and 50 % point, compact image",
        "",
        (
            "A few neighbouring pixels are illuminated; design: 50 % efficiency below 200 photons. "
            "Random gain, efficiency, threshold and discriminator-width spreads are set to zero in "
            "both tools, so that one random realisation per tool does not shift the turn-on."
        ),
        "",
    ]
    m, d = data.both(case)
    if "points" in d:
        points = d["points"]
        x = np.array([p["photons_per_pixel"] * d["image_pixels"] for p in points])
        comparison_figure(
            figures / "trigger-turnon-image.png",
            x,
            np.array([p["fraction_sim"] for p in points]),
            np.array([p["fraction_native"] for p in points]),
            np.array([100 * p["fraction_diff"] for p in points]),
            np.array([100 * Z90 * p["fraction_diff_se"] for p in points]),
            data.limit(case, "trigger_fraction_diff_worst", 100, 2.0),
            "photons in the image",
            "trigger fraction",
            difference_label="difference (points)",
        )
        lines += fig("trigger-turnon-image", "turn-on of a compact image")
        lines += [
            (
                f"- 50 % point: {m['half_point_sim_photons']:.1f} photons (sim_telarray), "
                f"{m['half_point_cand_photons']:.1f} (obdeect), difference {pct(m['half_point_rel'])} "
                f"± {100 * m['half_point_rel_se']:.2f} % (accepted ±1 %)."
                + (
                    " Both meet the design value."
                    if max(m["half_point_sim_photons"], m["half_point_cand_photons"])
                    < 200
                    else ""
                )
            ),
            (
                "- Trigger fraction: largest difference "
                f"{100 * m['trigger_fraction_diff_worst']:+.1f} ± "
                f"{100 * m['trigger_fraction_diff_worst_se']:.1f} points (accepted "
                f"±{data.limit(case, 'trigger_fraction_diff_worst', 100, 2.0):g}): "
                f"{data.word(case, 'trigger_fraction_diff_worst')}."
            ),
            "",
        ]
    else:
        lines += ["**Not run:** this test has no result in the runs used here.", ""]
    return lines


def bias_section(data, figures):
    case = "sst.trg.bias-curve-ssts01"
    lines = [
        "## Accidental trigger rate (NSB only)",
        "",
        (
            "Trigger rate against discriminator threshold without signal light, at nominal and 5 times "
            "nominal NSB; 2 ms exposure per point."
        ),
        "",
    ]
    m, d = data.both(case)
    if not m:
        return lines + ["No result in this run.", ""]
    analysis = d["details_analysis"]["levels"]
    thresholds = np.array(d["table"]["thresholds"], float)
    exposure = d["table"]["exposure_s"]
    figure, axis = plt.subplots(figsize=(6.2, 3.6))
    for level, ls in (("1", "-"), ("5", "--")):
        for key, color, marker, name, shift in (
            ("rate_reference_hz", SIM, "o", "sim_telarray", -0.02),
            ("rate_native_hz", OBD, "s", "obdeect", 0.02),
        ):
            rate = np.array(analysis[level][key])
            seen = rate > 0
            axis.errorbar(
                thresholds[seen] + shift,
                rate[seen],
                np.sqrt(rate[seen] / exposure),
                color=color,
                marker=marker,
                ls=ls,
                mfc="white" if color == OBD else color,
                label=f"{name}, NSB ×{level}",
            )
    axis.set_yscale("log")
    axis.set_xlabel("discriminator threshold (model units)")
    axis.set_ylabel("accidental trigger rate (Hz)")
    axis.legend(fontsize=8)
    save(figure, figures / "trigger-bias.png")
    lines += fig("trigger-bias", "accidental trigger rate against threshold")
    for level in ("1", "5"):
        lines.append(
            f"- NSB ×{level}: worst rate difference "
            f"{pct(m[f'bias_worst_ratio_minus_1_x{level}'], 0)} ± "
            f"{100 * m[f'bias_worst_se_x{level}']:.0f} % (accepted ±10 %): "
            f"{data.word(case, f'bias_worst_ratio_minus_1_x{level}')}."
        )
    triggering = sum(
        a > 0 or b > 0
        for a, b in zip(
            analysis["1"]["rate_reference_hz"],
            analysis["1"]["rate_native_hz"],
            strict=True,
        )
    )
    model_file = data.dir(case) / "model.json"
    model_threshold = (
        json.loads(model_file.read_text())["trigger"].get("threshold")
        if model_file.is_file()
        else None
    )
    measured = ""
    if model_threshold is not None:
        index = np.flatnonzero(np.array(analysis["1"]["rate_reference_hz"]) > 0)
        if not index.size or thresholds[index].max() < model_threshold:
            measured = f", so the rate at the model threshold ({model_threshold:g}) is not measured"
    return lines + [
        (
            f"- **Weak test:** at nominal NSB only {triggering} of {len(thresholds)} thresholds "
            f"give any trigger{measured}. A safe threshold was not derived."
        ),
        "- NSB ×20: see the pedestal and moonlight sections of the [camera page](camera.md).",
        "",
    ]


def underestimated(data):
    """True if the run-to-run scatter of the trigger time leaves the accepted range."""
    case = "camera.timing-ssts01-8.0.0"
    chunks = data.chunks(case)
    limit = data.limit(case, "trigger_time_diff_ns")
    if len(chunks) < 2 or limit is None or data.runs.outcome(case) != "agrees":
        return False
    means = np.array([(c["native"] - c["sim"]).mean() for c in chunks])
    error = means.std(ddof=1) / np.sqrt(len(means))
    return abs(means.mean()) + Z90 * error > limit


def trigger_time_section(data, figures):
    case = "camera.timing-ssts01-8.0.0"
    lines = [
        "## Trigger time",
        "",
        "Camera trigger time for flasher events, 4040 events in 10 independent runs.",
        "",
    ]
    m = data.read(case)
    chunks = data.chunks(case)
    if not m or not chunks:
        return lines + ["No result in this run.", ""]
    diff = [c["native"] - c["sim"] for c in chunks]
    means = np.array([d.mean() for d in diff])
    spread = means.std(ddof=1)
    error = spread / np.sqrt(len(means))
    limit = data.limit(case, "trigger_time_diff_ns", default=0.1)
    figure, (left, right) = plt.subplots(1, 2, figsize=(8.2, 3.1), layout="constrained")
    values = {k: np.concatenate([c[k] for c in chunks]) for k in ("sim", "native")}
    edges = np.linspace(*np.percentile(values["sim"], [0.1, 99.9]), 40)
    left.hist(
        values["sim"], edges, histtype="step", color=SIM, lw=1.6, label="sim_telarray"
    )
    left.hist(
        values["native"], edges, histtype="step", color=OBD, lw=1.6, label="obdeect"
    )
    left.set_xlabel("trigger time (ns)")
    left.set_ylabel("events")
    left.legend(fontsize=8)
    right.axhspan(-limit, limit, color=BAND, alpha=0.12, lw=0)
    right.axhline(0, color=MODEL, lw=0.8)
    right.plot(np.arange(1, len(means) + 1), means, "o", color=INK)
    right.set_xlabel("run number")
    right.set_ylabel("mean obdeect − sim_telarray (ns)")
    span = 1.25 * max(np.abs(means).max(), limit)
    right.set_ylim(-span, span)
    save(figure, figures / "trigger-time.png")
    lines += fig("trigger-time", "trigger time distribution and difference per run")
    lines += [
        (
            f"- Recorded result: {m['trigger_time_diff_ns']:+.3f} ± "
            f"{m['trigger_time_diff_ns_se']:.3f} ns (accepted ±{limit:g} ns), standard deviation "
            f"{m['trigger_time_sd_sim_ns']:.2f} ns (sim_telarray), "
            f"{m['trigger_time_sd_native_ns']:.2f} ns (obdeect)."
        ),
    ]
    if underestimated(data):
        lines.append(
            f"- **The recorded error is too small:** the run means scatter from {means.min():+.2f} "
            f"to {means.max():+.2f} ns. With the error from that scatter ({error:.3f} ns) the 90 % "
            f"interval is [{means.mean() - Z90 * error:+.2f}, {means.mean() + Z90 * error:+.2f}] "
            "ns and does not lie inside the accepted range. The agreement is not established."
        )
    return lines + [""]


def trigger_page(data, out):
    page = out / "sst" / "trigger.md"
    figures = page.parent / "figures"
    rows = [
        data.row(
            "TRG-01", "Topology against camera design", "sst.trg.topology-design-ssts01"
        ),
        data.row(
            "TRG-01",
            "Topology against camera file",
            "camera.trigger-topology-ssts01-8.0.0",
        ),
        data.row("TRG-02", "Turn-on, flasher", "camera.trigger-ssts01-8.0.0"),
        data.row(
            "TRG-02, REQ-03",
            "Turn-on and 50 % point, compact image",
            "sst.trg.turnon-image-ssts01",
        ),
        data.row(
            "TRG-03", "Accidental rate against threshold", "sst.trg.bias-curve-ssts01"
        ),
        data.row(
            "TRG-04",
            "Trigger time",
            "camera.timing-ssts01-8.0.0",
            "agreement not established" if underestimated(data) else None,
        ),
        ("REQ-07", "Safe threshold", "not derived (no proton rate)", "none", "none"),
    ]
    lines = [
        "# SST trigger",
        "",
        (
            f"{TEL}, simulation models 8.0.0: majority trigger on super pixels. Reference: the "
            "sim_telarray camera fed with the same photons."
        ),
        "",
        *summary_table(rows),
        *topology_section(data, figures),
        *turnon_section(data, figures),
        *bias_section(data, figures),
        *trigger_time_section(data, figures),
        *sources(
            page,
            data,
            [
                (
                    "Topology",
                    "sst/trg-topology-design-ssts01.json",
                    "sst_design.py",
                    [
                        "sst.trg.topology-design-ssts01",
                        "camera.trigger-topology-ssts01-8.0.0",
                    ],
                ),
                (
                    "Flasher turn-on",
                    "camera/trigger-8.0.0.json",
                    "camera_trigger.py",
                    ["camera.trigger-ssts01-8.0.0"],
                ),
                (
                    "Compact image",
                    "sst/trg-turnon-image-ssts01.json",
                    "sst_camera.py",
                    ["sst.trg.turnon-image-ssts01"],
                ),
                (
                    "Accidental rate",
                    "sst/sst.trg.bias-curve-ssts01.json",
                    "trigger_bias_run.py",
                    ["sst.trg.bias-curve-ssts01"],
                ),
                (
                    "Trigger time",
                    "camera/timing-8.0.0.json",
                    "camera_timing.py",
                    ["camera.timing-ssts01-8.0.0"],
                ),
            ],
        ),
    ]
    write_page(page, lines)
    return page


# ---------------------------------------------------------------- showers


def chain_section(data, figures):
    case = "chain.optics-bypass1-ssts01-8.0.0"
    lines = [
        "## Photoelectrons per shower image",
        "",
        (
            "CORSIKA gamma rays, 0.1–3 TeV, zenith 20°: obdeect ray tracing followed by the "
            "sim_telarray camera, against sim_telarray alone. No atmospheric absorption in either."
        ),
        "",
    ]
    m, d = data.both(case)
    path = data.dir(case)
    if not m or path is None or not (path / "paired-photoelectrons.csv").is_file():
        return lines + ["No result in this run.", ""]
    with (path / "paired-photoelectrons.csv").open() as handle:
        pairs = list(csv.DictReader(handle))
    ref = np.array([float(p["reference"]) for p in pairs])
    cand = np.array([float(p["candidate"]) for p in pairs])
    showers = len({int(float(p["event"])) // 100 for p in pairs})
    # bins of the mean of both chains: binning by one chain alone would bias the ratio
    both = 0.5 * (ref + cand)
    edges = np.quantile(both, np.linspace(0, 1, 9))
    index = np.clip(np.searchsorted(edges, both, side="right") - 1, 0, 7)
    x, ratio, err = [], [], []
    for i in range(8):
        sel = index == i
        r = cand[sel].sum() / ref[sel].sum()
        x.append(np.median(both[sel]))
        ratio.append(100 * (r - 1))
        err.append(
            100
            * Z90
            * np.std(cand[sel] - r * ref[sel], ddof=1)
            / np.sqrt(sel.sum())
            / ref[sel].mean()
        )
    limit = data.limit(case, "chain_pe_bias", 100, 1.0)
    figure, (left, right) = plt.subplots(1, 2, figsize=(8.4, 3.5), layout="constrained")
    left.plot(ref, cand, ".", color=OBD, ms=3, alpha=0.5)
    ends = [ref.min(), ref.max()]
    left.plot(ends, ends, color=MODEL, lw=0.9, ls="--")
    left.set_xscale("log")
    left.set_yscale("log")
    left.set_xlabel("p.e., sim_telarray")
    left.set_ylabel("p.e., obdeect optics")
    right.axhspan(-limit, limit, color=BAND, alpha=0.12, lw=0)
    right.axhline(0, color=MODEL, lw=0.8)
    right.errorbar(x, ratio, err, fmt="o", color=INK, capsize=2)
    right.set_xscale("log")
    right.set_xticks([50, 100, 200, 500], ["50", "100", "200", "500"])
    right.xaxis.set_minor_formatter(NullFormatter())
    right.set_xlabel("mean p.e. of both chains (8 bins of equal population)")
    right.set_ylabel("difference of summed p.e. (%)")
    save(figure, figures / "showers-pe.png")
    lines += fig("showers-pe", "photoelectrons per image, both chains")
    trigger = d["trigger_probability_per_telescope"]["1"]
    return lines + [
        (
            f"- p.e. per image: {pct(m['chain_pe_bias'])} ± {100 * m['chain_pe_bias_se']:.2f} % "
            f"(accepted ±{limit:g} %): {data.word(case, 'chain_pe_bias')}"
            + (
                "; the error exceeds a quarter of the range."
                if data.checks(case).get("chain_pe_bias", {}).get("status")
                == "UNDERPOWERED"
                else "."
            )
        ),
        (
            f"- Mean arrival time: {m['chain_time_bias_ns']:+.3f} ± {m['chain_time_bias_ns_se']:.3f} ns "
            f"(accepted ±0.1). Pixel image χ²/ndf {m['chain_image_chi2']:.3f} (loose limit 2, not "
            "derived from a self-comparison)."
        ),
        (
            f"- Trigger probability: {100 * trigger['difference']:+.1f} ± {100 * trigger['se']:.1f} "
            f"points ({trigger['n']} events, {trigger['both']} trigger in both; accepted ±2): "
            f"{data.word(case, 'chain_trigger_prob_diff_worst')}."
        ),
        (
            f"- {m['matched_event_telescope_samples']} paired images from {showers} distinct showers "
            "(showers are reused at several core positions). The plan asks for at least 3000 showers."
        ),
        f"- Reference self-test: {data.self_test(case)}.",
        "",
    ]


HILLAS_SETS = (
    ("gamma20", "gamma, zenith 20°"),
    ("gamma40", "gamma, zenith 40°"),
    ("proton20", "proton, zenith 20°"),
)


def hillas_section(data, figures):
    lines = [
        "## Image parameters",
        "",
        (
            "The same two chains; Hillas parameters of images after tail-cut cleaning (8 / 4 p.e., not "
            "tuned for this camera), paired by event."
        ),
        "",
    ]
    rows, gradient = [], []
    for key, label in HILLAS_SETS:
        case = f"sst.shw.hillas-ssts01-{key}-8.0.0"
        m = data.read(case)
        if not m:
            continue
        for name in ("size", "width", "length", "distance"):
            rows.append(
                interval_row(
                    f"{label}: {name} (n = {m[f'hillas_{name}_n']})",
                    m[f"hillas_{name}_rel"],
                    m[f"hillas_{name}_rel_se"],
                    data.limit(case, f"hillas_{name}_rel"),
                )
            )
        gradient.append(
            f"{label} {m['hillas_time_gradient_diff']:+.2f} ± "
            f"{m['hillas_time_gradient_diff_se']:.2f}"
        )
    if not rows:
        return lines + ["No result in this run.", ""]
    intervals(figures / "showers-hillas.png", rows, "difference of the mean (%)")
    lines += fig("showers-hillas", "image parameter differences")
    lines += [
        INTERVAL_NOTE + " No band: no accepted range.",
        "",
        (
            f"Time gradient, mean difference in ns/deg (provisional range ±0.12): "
            f"{'; '.join(gradient)}."
        ),
        "",
    ]
    chunks = data.chunks("sst.shw.hillas-ssts01-gamma20-8.0.0")
    if chunks:
        names = (
            ("size", "size (integrated signal)"),
            ("length", "length (deg)"),
            ("width", "width (deg)"),
        )
        figure, axes = plt.subplots(1, 3, figsize=(9.4, 2.9), layout="constrained")
        for axis, (name, label) in zip(axes, names, strict=True):
            values = {
                t: np.concatenate([c[f"{t}__{name}"] for c in chunks])
                for t in ("ref", "cand")
            }
            low, high = np.percentile(values["ref"], [0.5, 99])
            edges = (
                np.geomspace(low, high, 30)
                if name == "size"
                else np.linspace(low, high, 30)
            )
            axis.hist(
                values["ref"],
                edges,
                histtype="step",
                color=SIM,
                lw=1.6,
                label="sim_telarray",
            )
            axis.hist(
                values["cand"],
                edges,
                histtype="step",
                color=OBD,
                lw=1.4,
                label="obdeect optics",
            )
            if name == "size":
                axis.set_xscale("log")
            axis.set_xlabel(label)
        axes[0].set_ylabel("images")
        axes[2].legend(fontsize=8)
        save(figure, figures / "showers-distributions.png")
        lines += fig(
            "showers-distributions", "Hillas distributions, gamma rays at 20 degrees"
        )
    case = "sst.shw.hillas-ssts01-gamma20-8.0.0"
    m = data.read(case)
    c = data.read("chain.optics-bypass1-ssts01-8.0.0")
    if m and c:
        names = ("size", "width", "length", "distance")
        lines.append(
            "- **Gamma rays at 20°:** "
            + "; ".join(
                f"{name} {pct(m[f'hillas_{name}_rel'])} ± "
                f"{100 * m[f'hillas_{name}_rel_se']:.2f} %, "
                f"{data.word(case, f'hillas_{name}_rel') if f'hillas_{name}_rel' in data.checks(case) else 'no accepted range'}"
                for name in names
            )
            + f" (accepted ±{data.limit(case, 'hillas_size_rel', 100, 1.0):g} % where a range "
            "applies). "
            "Cause not investigated."
        )
        opposite = m["hillas_size_rel"] * c["chain_pe_bias"] < 0
        lines += [
            (
                "- The photoelectron test above, on the same shower file, gives "
                f"{pct(c['chain_pe_bias'])}"
                + (", the opposite sign to the size difference." if opposite else ".")
                + " It counts simulated p.e. per image; this test sums the cleaned pixel signal. "
                "The two have not been reconciled."
            ),
        ]
        others = [
            f"{label}: {data.runs.outcome(f'sst.shw.hillas-ssts01-{key}-8.0.0')}"
            for key, label in HILLAS_SETS[1:]
        ]
        selftests = sorted(
            {
                data.self_test(f"sst.shw.hillas-ssts01-{key}-8.0.0")
                for key, _ in HILLAS_SETS
            }
        )
        lines += [
            f"- Other samples: {'; '.join(others)}.",
            f"- Reference self-test of the three samples: {', '.join(selftests)}.",
            "",
        ]
    return lines


def factors_section(data):
    case = "sst.dbg.bookkeeping-ssts01"
    m = data.read(case)
    lines = [
        "## Efficiency factors in the combined chain",
        "",
        (
            "Each factor is halved in the configuration; response = p.e. ratio to the unchanged run. "
            "A factor applied once gives 0.5 in the chain that owns it."
        ),
        "",
    ]
    if not m:
        return lines + ["No result in this run.", ""]

    def value(key):
        return f"{m[key]:.3f}" if key in m else "—"

    rows = [
        (
            "telescope transmission",
            value("direct_response_telescope_transmission"),
            value("candidate_response_telescope_transmission"),
            "applied by obdeect ray tracing",
        ),
        (
            "degraded mirror reflection",
            value("direct_response_mirror_degraded"),
            value("candidate_response_mirror_degraded"),
            "applied by obdeect ray tracing",
        ),
        (
            "camera transmission",
            "—",
            value("candidate_response_camera_transmission"),
            "applied by the sim_telarray camera",
        ),
    ]
    lines += table(
        (
            "Halved sim_telarray setting",
            "sim_telarray alone",
            "Combined chain",
            "Owner in the chain",
        ),
        rows,
    )
    return lines + [
        "",
        (
            f"A value of 1.000 in the combined chain means sim_telarray ignores its own setting there, "
            f"so the factor is not applied twice. Halving the same factors inside obdeect gives "
            f"{m['obdeect_weight_response']:.3f} (both together). Camera filter: response differs "
            f"between the chains by {pct(m['filter_response_ratio_minus_one'])} ± "
            f"{100 * m['filter_response_ratio_minus_one_se']:.2f} %."
        ),
        "",
    ]


def showers_page(data, out):
    page = out / "sst" / "showers.md"
    figures = page.parent / "figures"
    rows = [
        data.row(
            "DBG-01, SHW",
            "p.e., time, image shape, trigger",
            "chain.optics-bypass1-ssts01-8.0.0",
        ),
        data.row("DBG-03", "Efficiency factors", "sst.dbg.bookkeeping-ssts01"),
        *(
            data.row(
                "SHW",
                f"Image parameters, {label}",
                f"sst.shw.hillas-ssts01-{key}-8.0.0",
            )
            for key, label in HILLAS_SETS
        ),
        ("SHW", "Zenith 60°", "no test", "none", "none"),
        (
            "SHW",
            "Large impact distance, images cut at the camera edge",
            "no test",
            "none",
            "none",
        ),
        (
            "SHW",
            "Array trigger, effective area against energy",
            "no test",
            "none",
            "none",
        ),
    ]
    lines = [
        "# SST air showers",
        "",
        (
            f"{TEL}, simulation models 8.0.0. **These tests exercise the obdeect optics only:** both "
            "chains use the sim_telarray camera. The obdeect camera has no shower test for the SST."
        ),
        "",
        *summary_table(rows),
        *chain_section(data, figures),
        *hillas_section(data, figures),
        *factors_section(data),
        *sources(
            page,
            data,
            [
                (
                    "p.e. and trigger",
                    "chain/optics-bypass1.json",
                    "chain_optics.py",
                    ["chain.optics-bypass1-ssts01-8.0.0"],
                ),
                (
                    "Image parameters",
                    "sst/hillas-8.0.0.json",
                    "shower_chain_params.py",
                    [f"sst.shw.hillas-ssts01-{key}-8.0.0" for key, _ in HILLAS_SETS],
                ),
                (
                    "Efficiency factors",
                    "sst/dbg-bookkeeping-ssts01.json",
                    "sst_bookkeeping.py",
                    ["sst.dbg.bookkeeping-ssts01"],
                ),
            ],
        ),
    ]
    write_page(page, lines)
    return page


# ---------------------------------------------------------------- index


def status(page):
    """One sentence: outcome counts of the summary table of a written page."""
    counts = {}
    inside = False
    for line in page.read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            inside = line == "## Summary"
        elif inside and line.startswith("| ") and not line.startswith("| Plan"):
            outcome = line.split("|")[3].strip().strip("*")
            counts[outcome] = counts.get(outcome, 0) + 1
    order = sorted(counts.items(), key=lambda item: -item[1])
    return "; ".join(f"{n} {name}" for name, n in order) + "."


def build(runs, out):
    data = Data(runs)
    pages = (
        ("SST optics and model import", optics_page),
        ("SST camera", camera_page),
        ("SST trigger", trigger_page),
        ("SST air showers", showers_page),
    )
    index = []
    for title, make in pages:
        page = make(data, out)
        index.append((title, f"sst/{page.name}", status(page)))
    return index
