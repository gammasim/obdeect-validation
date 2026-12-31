"""MST optics page: model import, telescope structure and ray tracing."""

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from .common import BAND, INK, MODEL, OBD, OUTCOME, SERIES, SIM, save
from .mst import Page, number

MODEL_FLEN_M = 16.4451
# field of view diameter [deg] (validation plan mst-structure.md)
FOV_DEG = {"NectarCam": 7.703, "FlashCam": 7.501}
DISTANCES = (("10km", "source at 10 km"), ("inf", "source at infinity"))
D80_REQUIREMENT_DEG = 0.18
AREA_REQUIREMENT_M2 = 88.0
TOOLS = (("sim_telarray", SIM, "o", -0.02), ("obdeect", OBD, "s", 0.02))


def scan_tables(runs, case):
    """{tool: [table per seed]} of one optics scan, or {}."""
    work = runs.dir(case)
    if work is None:
        return {}
    out = {}
    for tool, *_ in TOOLS:
        out[tool] = [
            Table.read(
                next((seed / tool / "results").glob("*.ecsv")), format="ascii.ecsv"
            )
            for seed in sorted((work / "scan").glob("seed*"))
        ]
    return out


def column(tables, name, factor=1.0):
    """Mean over the seeds at every field position."""
    return np.mean([np.asarray(t[name], float) for t in tables], axis=0) * factor


def positions(table):
    x, y = (np.asarray(table[k], float) for k in ("off_x", "off_y"))
    return x, y, np.hypot(x, y)


def differences(runs, case, key):
    """Field angle, obdeect/sim_telarray - 1 [%] and its standard error per position."""
    rows = runs.json(case, "details").get("rows", [])
    rows = [r for r in rows if r.get(f"{key}_mean") is not None]
    angle = np.array([r["angle_deg"] for r in rows], float)
    value = np.array([r[f"{key}_mean"] for r in rows], float) * 100
    error = np.array([r[f"{key}_se"] for r in rows], float) * 100
    return angle, value, error


def averaged(x, y):
    """Mean, lower and upper extent of y at every distinct x."""
    radii = np.unique(x)
    groups = [y[(x == r) & np.isfinite(y)] for r in radii]
    keep = np.array([len(g) > 0 for g in groups], dtype=bool)
    groups = [g for g in groups if len(g)]
    mean = np.array([g.mean() for g in groups])
    low = mean - np.array([g.min() for g in groups])
    high = np.array([g.max() for g in groups]) - mean
    return radii[keep], mean, [low, high]


def scan_figure(page, path, key, name, ylabel, factor, band):
    """Quantity against field angle for both tools and source distances, with differences."""
    camera = page.camera
    fig, axes = plt.subplots(
        2, 2, figsize=(9.6, 5.4), sharex=True, height_ratios=[2.5, 1.4], sharey="row"
    )
    fov = FOV_DEG[camera.name] / 2
    for i, (distance, title) in enumerate(DISTANCES):
        case = f"optics.scan-{camera.tel.lower()}-{distance}"
        scan = scan_tables(page.runs, case)
        top, low = axes[0, i], axes[1, i]
        top.set_title(title, fontsize=10)
        for tool, color, marker, shift in TOOLS:
            x, y, radius = positions(scan[tool][0])
            values = column(scan[tool], name, factor)
            if key == "eff_flen":
                for axis, line, along in (("x", "-", y == 0), ("y", "--", x == 0)):
                    keep = along & (radius > 0)
                    r, mean, spread = averaged(radius[keep], values[keep])
                    top.errorbar(
                        r,
                        mean,
                        yerr=spread,
                        color=color,
                        marker=marker,
                        ls=line,
                        ms=3.5,
                        lw=1.2,
                        label=f"{tool}, {axis} axis",
                    )
            else:
                r, mean, spread = averaged(radius, values)
                top.errorbar(
                    r + shift,
                    mean,
                    yerr=spread,
                    color=color,
                    marker=marker,
                    ms=3.5,
                    lw=1.3,
                    label=tool,
                    mfc="white" if color == OBD else color,
                )
        if key == "psf_d80":
            top.axhline(
                D80_REQUIREMENT_DEG,
                color=MODEL,
                ls=":",
                lw=1.2,
                label="requirement 0.18°",
            )
        if key == "eff_area":
            top.axhline(
                AREA_REQUIREMENT_M2,
                color=MODEL,
                ls=":",
                lw=1.2,
                label="requirement 88 m²",
            )
        if key == "eff_flen":
            top.axhline(MODEL_FLEN_M, color=MODEL, lw=1, ls=":", label="model 16.445 m")
            top.axhspan(
                MODEL_FLEN_M * 0.999,
                MODEL_FLEN_M * 1.001,
                color=MODEL,
                alpha=0.10,
                lw=0,
                label="model ± 0.1 %",
            )
        angle, diff, error = differences(page.runs, case, key)
        low.axhspan(-band, band, color=BAND, alpha=0.10, lw=0)
        low.axhline(0, color=MODEL, lw=0.8)
        low.errorbar(angle, diff, yerr=error, fmt="o", color=INK, ms=2.5, lw=0.8)
        span = max(1.6 * band, 1.15 * np.max(np.abs(diff) + error))
        low.set_ylim(-span, span)
        low.set_xlabel("Field angle (deg)")
        for axis in (top, low):
            axis.axvline(fov, color="#aaaaaa", lw=0.8, ls="-.")
    axes[0, 0].set_ylabel(ylabel)
    axes[1, 0].set_ylabel("obdeect − sim_telarray (%)", fontsize=8.5)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.97),
        ncols=3,
        fontsize=8.5,
    )
    fig.subplots_adjust(hspace=0.08, wspace=0.05)
    save(fig, path)


def identical_twins(page):
    """Twin telescopes whose scan tables equal those of the shown telescope."""
    same = []
    for twin in page.camera.twins:
        equal = True
        for distance, _ in DISTANCES:
            a = scan_tables(
                page.runs, f"optics.scan-{page.camera.tel.lower()}-{distance}"
            )
            b = scan_tables(page.runs, f"optics.scan-{twin.lower()}-{distance}")
            if not b:
                equal = False
                break
            for tool, *_ in TOOLS:
                for name in ("psf_deg", "eff_area", "eff_flen"):
                    equal &= bool(
                        np.allclose(
                            column(a[tool], name),
                            column(b[tool], name),
                            rtol=1e-9,
                            atol=0,
                            equal_nan=True,
                        )
                    )
        if equal:
            same.append(twin)
    return same


def scan_grid(page, telescope):
    """Table of the optics scans of one telescope: one column per source distance."""
    for metric, label, unit in (
        ("psf_d80_rel_worst", "D80, worst field position", "%"),
        ("theta80_rel", "Largest D80 within 80 % of the field of view", "%"),
        ("eff_area_rel_worst", "Effective area, worst field position", "%"),
        ("eff_flen_rel_worst", "Effective focal length, worst field position", "%3"),
        (
            "f_eff_model_rel_obd",
            "obdeect mean focal length minus model (16.445 m)",
            "%3",
        ),
    ):
        cells = []
        for distance, title in DISTANCES:
            case = f"optics.scan-{telescope.lower()}-{distance}"
            value, limit, outcome = page.cell(
                case,
                metric,
                f"ray-tracing scans, {label if label.startswith('D80') else label[0].lower() + label[1:]}",
                unit,
                reliability=metric != "f_eff_model_rel_obd",
            )
            page.outcomes.append(outcome)
            cells.append(f"{value}: {outcome}")
        page.sections[-1]["rows"].append((label, limit, *cells))


def ray_tracing(page):
    camera, runs = page.camera, page.runs
    fov = FOV_DEG[camera.name] / 2
    page.section(
        "Ray tracing",
        f"Point source, zenith angle 20°, {camera.tel}, model 8.0.0, field angles along both "
        "camera axes, several random seeds, the same simtools analysis for both tools. "
        "Table: obdeect − sim_telarray (90 % interval), except the last row. Figures: upper "
        "panels, mean over the four directions (bars: range); lower panels, every field "
        "position (bars: standard error over seeds), accepted range shaded. Dash-dotted line: "
        f"field of view radius {fov:.2f}°. The PSF requirement applies within 80 % of this "
        f"radius (field angle ≤ {0.8 * fov:.2f}°).",
        header=("Quantity", "Accepted", *(t.capitalize() for _, t in DISTANCES)),
    )
    scan_grid(page, camera.tel)
    single = f"optics.scan-{camera.tel.lower()}-10km"
    scan = scan_tables(runs, single)
    if not scan:
        page.text("No result of the optics scans in the run directories.")
        return
    for key, name, ylabel, factor, band, stem, caption in (
        (
            "psf_d80",
            "psf_deg",
            "PSF diameter D80 (deg)",
            1.0,
            2.0,
            "d80",
            "PSF diameter (80 % containment) against field angle",
        ),
        (
            "eff_area",
            "eff_area",
            "Effective optical area (m²)",
            1.0,
            0.5,
            "area",
            "Effective optical area against field angle",
        ),
        (
            "eff_flen",
            "eff_flen",
            "Effective focal length (m)",
            0.01,
            0.05,
            "flen",
            "Effective focal length against field angle, x and y axes separately",
        ),
    ):
        scan_figure(page, page.figures / f"{stem}.png", key, name, ylabel, factor, band)
        page.figure(f"{stem}.png", caption)
    page.text(
        f"- Scan: {len(scan['obdeect'])} random seeds, field angles 0 to "
        f"{positions(scan['obdeect'][0])[2].max():g}°."
    )
    findings, theta, area_min, mean_flen, axis_flen = [], [], [], [], {}
    for distance, _ in DISTANCES:
        case = f"optics.scan-{camera.tel.lower()}-{distance}"
        m = runs.json(case)
        tables = scan_tables(runs, case)
        for tool, *_ in TOOLS:
            x, y, radius = positions(tables[tool][0])
            area_min.append(column(tables[tool], "eff_area")[radius <= fov].min())
            flen = column(tables[tool], "eff_flen", 0.01)
            for axis, along in (("x", y == 0), ("y", x == 0)):
                axis_flen.setdefault(axis, []).extend(
                    flen[along & (radius > 0) & (radius <= fov)]
                )
        theta += [m["theta80_deg_sim"], m["theta80_deg_obd"]]
        mean_flen += [100 * m["f_eff_model_rel_sim"], 100 * m["f_eff_model_rel_obd"]]
    if min(theta) > D80_REQUIREMENT_DEG:
        page.finding(
            f"**{camera.tel} does not meet the PSF requirement in either tool:** largest D80 "
            f"within 80 % of the field of view (field angle ≤ {0.8 * fov:.2f}°) "
            f"{min(theta):.3f}–{max(theta):.3f}° against "
            "< 0.18° (B-MST-0130)."
        )
    if min(mean_flen) > 0.1:
        page.finding(
            f"**The effective focal length of both tools is outside the model value ± 0.1 %:** "
            f"mean over off-axis positions {min(mean_flen):+.3f} to {max(mean_flen):+.3f} %."
        )
    findings.append(
        f"- Inside the field of view the focal length is {min(axis_flen['x']):.3f}–"
        f"{max(axis_flen['x']):.3f} m along the x axis and {min(axis_flen['y']):.3f}–"
        f"{max(axis_flen['y']):.3f} m along the y axis, in both tools. Cause not investigated."
    )
    findings.append(
        f"- Smallest effective area inside the field of view: {min(area_min):.2f} m² "
        f"(requirement > {AREA_REQUIREMENT_M2:g} m², B-MST-0110)."
    )
    same = identical_twins(page)
    if same:
        findings.append(
            f"- **The results of {', '.join(same)} are identical to those of {camera.tel} in each tool.** "
            f"The {len(same) + 1} telescopes are one test, not independent tests of different "
            "facet realisations."
        )
        page.finding(
            f"The ray-tracing results of {', '.join((camera.tel, *same))} are identical; they are "
            "not independent tests."
        )
    for telescope in (t for t in camera.twins if t not in same):
        for distance, title in DISTANCES:
            case = f"optics.scan-{telescope.lower()}-{distance}"
            page.metric(case, "psf_d80_rel_worst", f"{telescope}: D80, {title}")
            page.metric(
                case, "eff_area_rel_worst", f"{telescope}: effective area, {title}"
            )
    page.text(*findings, "")
    page.text(
        "Limits of the test: D80 about a fixed centroid only; D95 is not measured, and arrival "
        "times are compared only in the time-spread test below. The introduced error rescales the obdeect D80 (×1.1) and area (×0.98) "
        "after simulation: it tests the comparison, not the ray tracing, and leaves the focal "
        "length unchanged. The planned sensitivity tests (mirror scatter ×1.1, one facet "
        "removed, facet focal spread ×1.5) were not run.",
    )
    page.source(
        "cases/optics/scan-mst.json", "src/obdeect_validation/adapters/optics_scan.py"
    )


def import_tests(page):
    """Model import: one row per quantity, all telescopes of the type."""
    runs, camera = page.runs, page.camera
    telescopes = [camera.tel, "MSTN-03" if camera.tel == "MSTN-02" else "MSTS-03"]
    page.section(
        "Model import",
        f"Compiled obdeect model against the model parameter files, {' and '.join(telescopes)} "
        "(largest deviation of the two). These are checks of the import; sim_telarray is not "
        "involved.",
        header=("Quantity", "Difference or value", "Accepted", "Result"),
    )
    tests = (
        (
            "mirrors",
            "Facet positions, diameters, focal lengths vs mirror list",
            "max_position_error_um",
            "largest position difference {:.1g} µm",
            "≤ 1 µm",
        ),
        (
            "area",
            "Total facet area vs mirror list",
            "hexagon_area_rel_error",
            "relative difference {:.1g}",
            "≤ 1e-9",
        ),
        (
            "focus",
            "Focus offset vs model",
            "compiled_minus_model_mm",
            "difference {:.1g} mm",
            "≤ 1 mm",
        ),
        (
            "alignment",
            "Spread of the facet alignment distance (2 cm)",
            "sigma_rel_error",
            "relative difference of σ {:+.3f}",
            "± 0.05, Anderson-Darling p ≥ 0.001",
        ),
        (
            "random-focal",
            "Spread of the random facet focal lengths",
            "sigma_rel_error",
            "relative difference of σ {:+.3f}",
            "± 0.05, Anderson-Darling p ≥ 0.001",
        ),
        (
            "camera",
            "Camera pixel positions, size, groups vs layout",
            "max_position_error_um",
            "largest position difference {:.1g} µm",
            "≤ 1 µm",
        ),
        (
            "fov",
            "Camera field of view and edge radius",
            "fov_obdeect_minus_documented_deg",
            "difference to documented {:+.4f}°",
            "± 0.01°, ± 1 mm",
        ),
        (
            "obscurer",
            "Camera body size",
            "camera_body_diameter_error_cm",
            "difference {:.1g} cm",
            "exact",
        ),
        (
            "provenance",
            "Model parameters ignored by the camera import",
            "ignored_count",
            "{:.0f} ignored",
            "0",
        ),
    )
    for stem, label, metric, text, accepted in tests:
        cases = [f"mst.import.{stem}-{t.lower().replace('-', '')}" for t in telescopes]
        values = [runs.json(c).get(metric) for c in cases]
        statuses = [runs.result(c).get("status") for c in cases]
        worst = max((v for v in values if v is not None), key=abs, default=None)
        outcome = next(
            (s for s in ("ERROR", "FAIL", "UNDERPOWERED", None) if s in statuses),
            "PASS",
        )
        page.row(
            label,
            "no result" if worst is None else text.format(worst),
            accepted,
            OUTCOME.get(outcome, "not run"),
        )
    page.source(
        "cases/elements/import-mirrors.json",
        "cases/elements/import-camera.json",
        "cases/mst/import-alignment.json",
        "cases/mst/import-random-focal.json",
        "src/obdeect_validation/adapters/import_checks.py",
    )


def structure(page):
    """Telescope structure: import, shadowing and explicit structure."""
    camera, runs, tag = page.camera, page.runs, page.camera.tag
    one = camera.tel[:4] + "-01"
    page.section(
        "Telescope structure",
        "Development simulation models with an explicit structure table. The explicit "
        f"structure of {camera.tel} is traced by obdeect only (source at 10 km, 60° "
        "elevation) and compared with the camera support structure design study.",
    )
    case = f"mst.import.structure-{tag}"
    m = runs.json(case)
    page.row(
        "Structure elements in obdeect vs the model structure table",
        f"{number(m.get('rows_table'), 4)} elements, {number(m.get('unmatched'))} unmatched",
        "exact",
        runs.outcome(case),
    )
    mass = f"optics.structure-analytic-{one.lower().replace('-', '')}-8.0.0"
    page.metric(
        mass,
        "analytic_max_abs_residual",
        f"Area lost against photons counted on the structure ({one})",
        "raw",
        "≤ 1e-6",
        reliability=False,
    )
    shade = f"optics.structure-shadowing-{one.lower().replace('-', '')}-8.0.0"
    page.metric(
        shade,
        "structure_ratio_diff_worst",
        f"Shadowing: obdeect structure vs sim_telarray transmission parameter ({one})",
    )
    rows = runs.json(shade, "compare/details").get("rows", [])
    explicit = f"mst.optics.explicit-structure-{tag}"
    checks = {c["metric"]: c for c in runs.result(explicit).get("metrics", [])}
    for metric, label, unit, digits in (
        ("area_0_m2", "Area with structure, on axis", " m²", 2),
        ("area_2p8_m2", "Area with structure, 2.8°", " m²", 2),
        (
            "area_min_fov_m2",
            "Smallest area with structure in the field of view",
            " m²",
            2,
        ),
        ("d80_free_0_deg", "D80 without structure, on axis", "°", 4),
        ("d80_free_2p8_deg", "D80 without structure, 2.8°", "°", 4),
        ("d80_shadowed_0_deg", "D80 with structure, on axis", "°", 4),
        ("d80_shadowed_2p8_deg", "D80 with structure, 2.8°", "°", 4),
    ):
        c = checks[metric]
        accepted = (
            f"{c['expected']:g} ± {c['atol']:.2g}{unit}"
            if "atol" in c
            else f"≥ {c['min']:g}{unit}"
        )
        page.row(
            f"{label} (obdeect vs design study)",
            f"{c['actual']:.{digits}f}{unit}",
            accepted,
            OUTCOME[c["status"]],
        )

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3))
    ax = axes[0]
    angle = np.array([r["angle_deg"] for r in rows])
    for tool, color, marker, shift in TOOLS:
        key = f"rho_{tool}_mean"
        y = np.array([r["rho_structure"][key] for r in rows])
        r, mean, spread = averaged(angle, y)
        ax.errorbar(
            r + shift, mean, yerr=spread, color=color, marker=marker, label=tool
        )
    ax.set_xlabel("Field angle (deg)")
    ax.set_ylabel("Area with / without structure")
    ax.set_title(f"Shadowing, {one}", fontsize=10)
    ax.legend(loc="lower left")
    values = runs.json(explicit, "details").get("values", {})
    angles = [0.0, 2.8, 4.0]
    keys = ["0", "2p8", "4"]
    checks = {c["metric"]: c for c in runs.result(explicit).get("metrics", [])}
    for ax, quantity, unit_key, ylabel in (
        (axes[1], "area", "area_m2", "Effective mirror area (m²)"),
        (axes[2], "d80", "d80_deg", "D80 (deg)"),
    ):
        ax.plot(
            angles,
            [values[f"shadowed_{k}"][unit_key] for k in keys],
            color=OBD,
            marker="s",
            label="obdeect, with structure",
        )
        if quantity == "d80":
            ax.plot(
                angles,
                [values[f"free_{k}"][unit_key] for k in keys],
                color=SERIES[2],
                marker="^",
                ls="--",
                label="obdeect, without",
            )
            names = (
                ("d80_shadowed", "study, with", "o"),
                ("d80_free", "study, without", "D"),
            )
        else:
            names = (("area", "design study", "o"),)
        for stem, label, marker in names:
            ref = [
                checks[f"{stem}_{k}" + ("_m2" if quantity == "area" else "_deg")]
                for k in ("0", "2p8")
            ]
            ax.errorbar(
                [0.0, 2.8],
                [c["expected"] for c in ref],
                yerr=[c["atol"] for c in ref],
                fmt=marker,
                color=INK,
                capsize=3,
                ms=4,
                mfc="white",
                label=label,
            )
        ax.set_xlabel("Field angle (deg)")
        ax.set_ylabel(ylabel)
        ax.set_title(f"Explicit structure, {camera.tel}", fontsize=10)
    axes[1].axhline(AREA_REQUIREMENT_M2, color=MODEL, ls=":", label="requirement 88 m²")
    axes[1].set_ylim(86.5, 93.5)
    axes[1].legend(fontsize=7.5)
    axes[2].legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, page.figures / "structure.png")

    diff = [100 * r["rho_structure"]["value"] for r in rows]
    area0 = values["shadowed_0"]["area_m2"]
    free = values["free_0"]["d80_deg"]
    free_ref = checks["d80_free_0_deg"]["expected"]
    page.figure("structure.png", "Structure shadowing and explicit-structure optics")
    page.text(
        f"- Left figure: ratio of effective area with and without structure for {one} (bars: "
        f"range over directions). obdeect − sim_telarray lies between {min(diff):+.2f} % and "
        f"{max(diff):+.2f} % of the unshadowed area over {len(rows)} field positions.",
        (
            "- **The explicit structure differs from the design study in every compared value.** "
            if all(
                c.get("status") != "PASS"
                for c in checks.values()
                if "status" in c and c["status"] != "REC"
            )
            else "- **The explicit structure differs from the design study.** "
        )
        + f"Area on axis {area0:.2f} m² against {checks['area_0_m2']['expected']:g} m². D80 "
        f"without any structure is already {free:.4f}° against {free_ref:g}° "
        f"({100 * (free / free_ref - 1):+.0f} %). Cause not investigated.",
        "- The introduced error of this comparison adds 3 m² to the computed area; it checks "
        "the limit only.",
    )
    page.finding(
        f"**The explicit structure model of obdeect differs from the design study:** area on "
        f"axis {area0:.2f} m² ({checks['area_0_m2']['expected']:g} m²), D80 without structure "
        f"{free:.4f}° ({free_ref:g}°). Reference is the design study, not sim_telarray."
    )
    page.source(
        "cases/mst/explicit-structure.json",
        "cases/mst/import-structure.json",
        "cases/optics/optics-structure-shadowing.json",
        "cases/optics/optics-structure-analytic.json",
        "src/obdeect_validation/adapters/structure_checks.py",
    )


def structure_comparisons(page):
    """Facet number, time spread and cylinder structure against sim_telarray."""
    tag = page.camera.tag
    facets = f"mst.optics.facet-number-{tag}"
    spread = f"mst.req.time-spread-{tag}"
    rods = f"mst.optics.structure-rods-{tag}"
    page.section(
        "Facet number, time spread and cylinder structure",
        "Point source at 10 km, zenith angle 20°, field angles up to 3° along both camera axes, "
        "five random seeds, the same image analysis for both tools. Facet number: the same "
        "modified mirror lists in both tools. Cylinder structure: sim_telarray built to trace "
        "the structure cylinders; no telescope transmission factor. "
        "Table: obdeect − sim_telarray (90 % interval) at the worst position.",
    )
    for case, metric, label in (
        (facets, "d80_rel_worst", "D80 with 84, 86, 88 and 90 facets"),
        (spread, "time_rms_rel_worst", "Optical time spread (rms)"),
        (rods, "area_rel_worst", "Effective area with cylinder structure"),
        (rods, "d80_rel_worst", "D80 with cylinder structure"),
    ):
        page.metric(case, metric, label)
        item = page.check(case, metric)
        if item.get("status") == "FAIL":
            page.finding(
                f"**{label} differs:** {100 * item['actual']:+.1f} % "
                f"({100 * item['lower']:+.1f} to {100 * item['upper']:+.1f}), accepted "
                f"±{100 * item['equivalence']['margin']:g} %"
                + (
                    "; the interval crosses the limit."
                    if label in page.crossing
                    else "."
                )
            )
    m = page.runs.json(spread)
    if "time_rms_max_sim_ns" in m:
        page.row(
            "Largest rms time spread, sim_telarray and obdeect (requirement < 0.8 ns)",
            f"{m['time_rms_max_sim_ns']:.3f} and {m['time_rms_max_obd_ns']:.3f} ns",
            "no limit",
            OUTCOME["RECORDED"],
        )
    rod_counts = page.runs.json(rods)
    dropped = page.runs.json(rods, "details").get("polyhedra_dropped")
    if rod_counts:
        page.text(
            f"- Cylinder comparison: {rod_counts['rods_in_table']} cylinders in both tools; "
            f"{dropped} polyhedral elements are removed from both, because sim_telarray cannot "
            "trace them."
        )
    rows = page.runs.json(spread, "details").get("rows", [])
    if rows:
        page.text(
            "- The effective area is not compared in the facet-number and time-spread tests. "
            f"In the time-spread runs it is {rows[0]['sim_area_m2']:.1f} m² (sim_telarray) and "
            f"{rows[0]['cand_area_m2']:.1f} m² (obdeect) on axis, unlike the agreement in the "
            "ray-tracing scans above. Cause not investigated."
        )
    page.source(
        "cases/mst/facet-number.json",
        "cases/mst/time-spread.json",
        "cases/mst/structure-rods.json",
    )


def element_tests(page):
    """Single-element optics: transmission chain, facet, roughness, angle parametrisations."""
    camera, runs, tag = page.camera, page.runs, page.camera.tag
    page.section(
        "Optical elements",
        "Single elements of the light path. Apart from the analytic expectations, these are "
        "obdeect values without a sim_telarray reference.",
    )
    chain = f"mst.optics.chain-{tag}"
    page.metric(
        chain,
        "response_vs_table_max_abs_rel",
        "Wavelength transmission chain of obdeect vs product of model tables",
        "%3",
        reliability=False,
    )
    refl = f"mst.optics.reflectivity-{tag}"
    mean = runs.json(refl).get("refl_mean_300_550")
    page.row(
        "Mirror reflectivity of the model table, mean 300–550 nm",
        "no result"
        if mean is None
        else f"{mean:.3f} (measured mirrors 0.886 and 0.914; their site assignment is "
        "unconfirmed)",
        "no limit",
        runs.outcome(refl),
    )
    eff = f"mst.req.efficiency-{tag}"
    total = runs.json(eff).get("total_efficiency_300_550")
    reference = runs.json(eff, "details").get("reference")
    if total is not None:
        page.row(
            "**Total optical and photodetection efficiency 300–550 nm, obdeect only**",
            f"**{total:.3f} against reference value {reference:.3f}**",
            "no limit",
            runs.outcome(eff),
        )
    else:
        page.row(
            "Total efficiency 300–550 nm", "no test for this camera", "", "not run"
        )
    rough = "mst.optics.analytic-roughness"
    page.metric(
        rough,
        "max_relative_difference",
        "D80 of one rough facet vs analytic expectation (generic MST facet)",
        "%3",
        reliability=False,
    )
    if camera.name == "FlashCam":
        page.metric(
            "optics.analytic-transmission-MSTx-FlashCam",
            "max_abs_difference",
            "Telescope transmission vs off-axis angle vs sim_telarray formula",
            "raw",
            "≤ 1e-6",
            reliability=False,
        )
        page.metric(
            "optics.analytic-alignment-MSTx-FlashCam",
            "max_formula_abs_difference_deg",
            "Mirror alignment spread vs zenith angle vs sim_telarray formula (deg)",
            "raw",
            "≤ 1e-9",
            reliability=False,
        )
    else:
        page.row(
            "Transmission and alignment formulae",
            "tested with the FlashCam model only",
            "",
            "not run",
        )
    facet = f"mst.optics.single-facet-2f-{tag}"
    m2f = runs.json(facet)
    page.row(
        "Single facet, source at twice the focal length: median D80, obdeect only",
        f"{number(m2f.get('d80_median_mm'), 4)} mm (measured 9.9–18.7 mm and 8.9–11.0 mm)",
        "no limit",
        runs.outcome(facet),
    )
    arrival = f"mst.optics.arrival-time-{tag}"
    a = runs.json(arrival)
    page.row(
        "Arrival-time spread (rms) at 0° and 2° field angle, obdeect only",
        f"{number(a.get('rms_0deg_ns'), 3)} and {number(a.get('rms_2deg_ns'), 3)} ns",
        "no limit",
        runs.outcome(arrival),
    )
    incidence = f"mst.optics.incidence-{tag}"
    i = runs.json(incidence)
    page.row(
        "Incidence angle on the focal plane, obdeect only",
        f"mean {number(i.get('focal_inc_mean_deg'), 3)}°, rms "
        f"{number(i.get('focal_inc_rms_deg'), 3)}°",
        "no limit",
        runs.outcome(incidence),
    )
    page.row(
        "Centroid of each facet image on axis (< 0.1 mm)",
        "not implemented",
        "",
        "not run",
    )
    page.row("D80 about a free centroid", "not implemented", "", "not run")
    page.row(
        "Lost-photon map of the structure on the dish", "not implemented", "", "not run"
    )
    page.row(
        "Transmission formula with the Prod5 parameter values",
        "not implemented",
        "",
        "not run",
    )

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3))
    ax = axes[0]
    details = runs.json(chain, "details")
    wavelength = np.array(details["wavelength_bins_nm"])
    bins = details["bins"]["0deg"]
    for color, (key, label) in zip(
        SERIES,
        (
            ("optics", "mirror and structure"),
            ("filter", "camera window"),
            ("qe", "quantum efficiency"),
            ("lightguide", "light guide"),
            ("chain", "product"),
        ),
        strict=True,
    ):
        values = np.array(bins[key], float)
        n = min(len(values), len(wavelength))
        ax.plot(wavelength[:n], values[:n], color=color, label=label)
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Efficiency (obdeect)")
    ax.set_ylim(0, 1.45)
    ax.legend(fontsize=7, ncols=2, loc="upper center")
    ax = axes[1]
    rows = runs.json(rough, "details")["rows"]
    sigma = [r["sigma_mrad"] for r in rows]
    ax.plot(
        sigma,
        [r["d80_analytic_mm"] for r in rows],
        color=MODEL,
        ls="--",
        label="analytic",
    )
    ax.plot(
        sigma,
        [r["d80_obdeect_mm"] for r in rows],
        color=OBD,
        marker="s",
        ls="none",
        label="obdeect",
    )
    ax.set_xlabel("Surface roughness σ (mrad)")
    ax.set_ylabel("Single-facet D80 (mm)")
    ax.legend()
    ax = axes[2]
    facets = runs.json(facet, "details")["facets"]
    ax.plot(
        [f["facet_index"] for f in facets],
        [f["d80_mm"] for f in facets],
        color=OBD,
        marker="s",
        ls="none",
        label="obdeect",
    )
    for (low, high), color, label in (
        ((9.9, 18.7), SERIES[2], "measured, MLT"),
        ((8.9, 11.0), SERIES[3], "measured, DESY"),
    ):
        ax.axhspan(low, high, color=color, alpha=0.18, lw=0, label=label)
    ax.set_xlabel("Facet index")
    ax.set_ylabel("D80 at twice focal length (mm)")
    ax.set_ylim(5, 24)
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, page.figures / "elements.png")
    page.figure("elements.png", "Transmission chain and single-facet tests")
    page.text(
        "Figure: efficiency of each element on axis (left); D80 of one facet against surface "
        "roughness (middle); D80 of single facets with the source at twice the focal length, "
        "with ranges measured on other facets (right).",
        "",
    )
    lines = [
        (
            "Limits of the tests: no element efficiency, facet image, arrival time or incidence "
            "angle of this section is compared with sim_telarray. The roughness test uses a parallel beam instead of a source "
            "at twice the focal length, and the measured relation between roughness and D80 is not "
            "reproduced."
        ),
    ]
    if total is not None:
        page.finding(
            f"**Total efficiency of obdeect {total:.3f} against the reference value "
            f"{reference:.3f}** "
            "(no sim_telarray run, definitions not compared)."
        )
        share = total / reference
        lines.append(
            f"\n**The total efficiency of obdeect is {100 * share:.0f} % of the reference "
            "value.** "
            "The two definitions were not compared and sim_telarray was not run for this "
            "quantity. Cause not investigated."
        )
        eff_details = runs.json(eff, "details")
        fig, ax = plt.subplots(figsize=(5.6, 3.0))
        ax.plot(
            eff_details["wavelength_nm"],
            eff_details["efficiency"],
            color=OBD,
            label="obdeect",
        )
        ax.axhline(
            eff_details["reference"],
            color=MODEL,
            ls="--",
            label="reference value (300–550 nm)",
        )
        ax.set_xlabel("Wavelength (nm)")
        ax.set_ylabel("Total efficiency")
        ax.set_ylim(0, 0.65)
        ax.legend()
        save(fig, page.figures / "efficiency.png")
        lines += ["", "![Total efficiency of obdeect](figures/efficiency.png)"]
    page.text(*lines, "")
    page.source(
        "cases/elements/optics-chain.json",
        "cases/elements/single-facet-2f.json",
        "cases/mst/optics-analytic-roughness.json",
        "cases/mst/reflectivity.json",
        "cases/elements/arrival-time.json",
        "cases/mst/incidence.json",
    )
    if total is not None:
        page.source("cases/elements/efficiency.json")


def build(runs, out, camera):
    page = Page(runs, out, camera, "optics.md", f"MST {camera.name}: optics")
    page.scope = [
        (
            f"Telescope {camera.tel} ({camera.model}), simulation models 8.0.0: model import, "
            "ray tracing, telescope structure and single optical elements. Also run: "
            f"{', '.join(camera.twins)}. Reference is sim_telarray unless stated."
        ),
    ]
    ray_tracing(page)
    structure(page)
    structure_comparisons(page)
    element_tests(page)
    import_tests(page)
    return page.write()
