"""Review pages of the large-sized telescopes: optics, camera, trigger and showers (reports/lst/)."""

import itertools
import json
import sys

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

from review.common import (
    BAND,
    MODEL,
    OBD,
    OUTCOME,
    REPO,
    SERIES,
    SIM,
    link,
    save,
    table,
    write_page,
)

sys.path.insert(0, str(REPO / "src"))
from obdeect_validation.runner import load_case_file

TEL = ("LSTN-01", "LSTN-02", "LSTS-01")
ID = {"LSTN-01": "lstn01", "LSTN-02": "lstn02", "LSTS-01": "lsts01"}
ALL_LST = ("lstn01", "lstn02", "lstn03", "lstn04", "lsts01")
# telescope colours, distinct from the two tool colours
TC = dict(zip(TEL, SERIES[2:5], strict=True))
TM = {"LSTN-01": "o", "LSTN-02": "s", "LSTS-01": "^"}
TOOLS = (("sim", "sim_telarray", SIM, "o"), ("native", "obdeect", OBD, "s"))
Z90 = 1.645


# -------------------------------------------------------------------------- reading


def entry(runs, cid, name, variant="gate"):
    """One quantity of a test as listed in summary.json (value, limit, interval, status)."""
    for item in runs.result(cid, variant).get("metrics", []):
        if item["metric"] == name:
            return item
    return {}


def num(runs, cid, name, source="metrics"):
    value = runs.json(cid, source).get(name)
    return np.nan if value in (None, "null") else float(value)


def margin_of(item):
    return (item.get("equivalence") or {}).get("margin")


def word(item):
    """Outcome of one quantity; marks a difference whose interval still overlaps the range."""
    if not item:
        return "not run"
    margin, low, high = margin_of(item), item.get("lower"), item.get("upper")
    crosses = margin and low is not None and low <= margin and high >= -margin
    if item["status"] == "FAIL" and crosses:
        if abs(item["actual"]) <= margin:
            return "**differs** (value inside the limit, interval crosses it)"
        return "**differs** (interval crosses the limit)"
    return OUTCOME.get(item["status"], item["status"])


def differs(runs, cid, name):
    return entry(runs, cid, name).get("status") == "FAIL"


def p_value(value):
    """Anderson–Darling p-value; the runner stores 0 for one at or below 0.001."""
    return "≤ 0.001" if value == 0 else f"{value:.4f}"


def names(items):
    """'A', 'A and B' or 'A, B and C'."""
    items = list(items)
    if len(items) < 2:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def span(values, digits=2):
    """'low to high' of signed values, one value if they print alike."""
    low, high = f"{min(values):+.{digits}f}", f"{max(values):+.{digits}f}"
    return low if low == high else f"{low} to {high}"


def diff(runs, cid, name, scale=100.0, unit=" %", digits=2):
    """'value unit, outcome' of one quantity."""
    item = entry(runs, cid, name)
    if not item:
        return runs.outcome(cid)
    return f"{item['actual'] * scale:+.{digits}f}{unit}, {word(item)}"


def limit(runs, cid, name, scale=100.0, unit=" %"):
    margin = margin_of(entry(runs, cid, name))
    return "none" if margin is None else f"± {margin * scale:g}{unit}"


def ci(item, scale=100.0, digits=2):
    if item.get("lower") is None:
        return "–"
    return f"{item['lower'] * scale:+.{digits}f} to {item['upper'] * scale:+.{digits}f}"


def self_test(runs, cid):
    """What the sim_telarray self-comparison of a test says."""
    null = runs.result(cid, "null")
    if not null:
        return "not run"

    def values(variant):
        return [
            (i["actual"], i["status"])
            for i in runs.result(cid, variant).get("metrics", [])
            if i.get("equivalence")
        ]

    own, gate = values("null"), values("gate")
    if not own:
        return OUTCOME.get(null["status"], null["status"])
    if all(v == 0 for v, _ in own):
        return "exactly zero (identical runs): no information"
    if own == gate:
        return "repeats the obdeect numbers: not a self-comparison"
    states = [s for _, s in own]
    for state in ("FAIL", "ERROR", "UNDERPOWERED"):
        if state in states:
            return OUTCOME[state]
    return OUTCOME["PASS"]


def injection(runs, cid, flag):
    """Size of the deliberate error (test settings) and whether it was detected."""
    argv = next(
        (v for case in CASES.values() if case["id"] == cid
         for v in case["variants"]["injection"]["append_argv"].values()),
        [],
    )  # fmt: skip
    size = argv[argv.index(flag) + 1] if flag in argv else ""
    found = {"detected": "detected", "missed": "**not detected**"}.get(
        runs.result(cid, "injection").get("sensitivity"), "not run"
    )
    return size, found


def self_tests(runs, cids, names=TEL):
    """Reference self-test of several telescopes, merged when they say the same."""
    said = [self_test(runs, c) for c in cids]
    if len(set(said)) == 1:
        return said[0]
    return "; ".join(f"{n} {t}" for n, t in zip(names, said, strict=True))


def injections(runs, cids):
    """'detected' or the telescopes where the deliberate error was missed."""
    missed = [
        c for c in cids if runs.result(c, "injection").get("sensitivity") != "detected"
    ]
    if not missed:
        return "detected in all runs"
    return "**not detected** in " + ", ".join(f"`{c}`" for c in missed)


def chunk_files(runs, cid):
    """Per-event data files of a test (its parts if it was split), newest run first."""
    for run in reversed(runs.paths):
        parts = sorted(
            run.glob(f"gate/{cid}-c*/{cid}-c*/chunk_data.npz"),
            key=lambda p: int(p.parent.name.rsplit("-c", 1)[1]),
        )
        if parts:
            return parts
        whole = run / "gate" / cid / cid / "chunk_data.npz"
        if whole.is_file():
            return [whole]
    return []


def pooled(runs, cid, keys):
    out = {key: [] for key in keys}
    for path in chunk_files(runs, cid):
        with np.load(path) as data:
            for key in keys:
                out[key].append(data[key])
    return {key: np.concatenate(v) for key, v in out.items() if v}


def load_cases():
    files, cases = {}, {}
    for path in sorted((REPO / "cases").rglob("*.json")):
        for case in load_case_file(path):
            files[case["id"]] = str(path.relative_to(REPO))
            cases[case["id"]] = case
    return files, cases


FILES, CASES = load_cases()


def sources(page, runs, cids, adapters):
    by_file = {}
    for cid in dict.fromkeys(cids):
        if cid in FILES:
            by_file.setdefault(FILES[cid], []).append(cid)
    roots = ", ".join(f"`{p}`" for p in runs.paths)
    lines = [
        "## Source files",
        "",
        f"Run output under {roots}: `gate/<test>/<test>/` (comparison), `null/` (reference self-test),",
        "`injection/` (sensitivity test). Figures and tables are built by "
        + link(page, "scripts/review/lst.py")
        + ".",
        "",
        "Analysis code: "
        + ", ".join(
            link(page, f"src/obdeect_validation/adapters/{a}.py") for a in adapters
        )
        + ".",
        "",
        "Settings, limits and test names:",
        "",
    ]
    for name, tests in sorted(by_file.items()):
        lines.append(f"- {link(page, name)}: " + ", ".join(f"`{t}`" for t in tests))
    return lines


def status_line(runs, cids):
    states = [runs.result(c).get("status") for c in cids]
    parts = []
    for state, text in (
        ("FAIL", "differ"),
        ("ERROR", "did not run"),
        ("UNDERPOWERED", "inconclusive"),
        ("PASS", "agree"),
        ("RECORDED", "without limit"),
    ):
        if states.count(state):
            parts.append(f"{states.count(state)} {text}")
    if None in states:
        parts.append(f"{states.count(None)} without output")
    return f"{len(cids)} tests: " + ", ".join(parts)


def image(name, alt):
    return f"![{alt}](figures/{name})"


def panels(ncols, ratios=(2.6, 1.3), width=3.3, height=4.4, sharey="row"):
    fig, axes = plt.subplots(
        len(ratios),
        ncols,
        figsize=(width * ncols, height),
        sharex="col",
        sharey=sharey,
        height_ratios=ratios,
        squeeze=False,
        layout="constrained",
    )
    return fig, axes


def band(axis, half):
    axis.axhspan(-half, half, color=BAND, alpha=0.10, lw=0)
    axis.axhline(0, color=MODEL, lw=0.8)


def top_legend(fig, axis, ncols=4):
    handles, labels = axis.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=ncols)


def two_panel(
    path, x, sim, obd, difference, error, margin, xlabel, ylabel, model=None, logy=False
):
    """Both tools above, their difference below. The lower range holds every interval.

    ``x`` is one array or (x of the upper panel, x of the lower panel).
    """
    x_top, x_low = x if isinstance(x, tuple) else (x, x)
    fig, (top, low) = plt.subplots(
        2,
        1,
        figsize=(6.4, 5.0),
        sharex=True,
        height_ratios=[2.6, 1.4],
        layout="constrained",
    )
    for y, (_, name, color, marker) in zip((sim, obd), TOOLS, strict=True):
        top.plot(x_top, y, color=color, marker=marker, label=name,
                 mfc="white" if color == OBD else color)  # fmt: skip
    if model is not None:
        top.plot(
            x_top,
            np.full(len(x_top), model),
            color=MODEL,
            ls="--",
            lw=1,
            label="model value",
        )
    if logy:
        top.set_yscale("log")
    band(low, margin)
    low.errorbar(x_low, difference, error, fmt="o", color="#222222", ms=3, lw=1)
    span = 1.1 * max(np.nanmax(np.abs(difference) + error), 1.3 * margin)
    low.set_ylim(-span, span)
    top.set_ylabel(ylabel)
    low.set_ylabel("obdeect − sim (%)", fontsize=9)
    low.set_xlabel(xlabel)
    top_legend(fig, top)
    save(fig, path)


# ========================================================================== optics

QUANT = {
    "d80": ("psf_deg", "psf_d80_rel_worst", "PSF D80 (deg)", 1.0, "psf_d80"),
    "area": ("eff_area", "eff_area_rel_worst", "Effective area (m²)", 1.0, "eff_area"),
    "flen": (
        "eff_flen",
        "eff_flen_rel_worst",
        "Effective focal length (m)",
        0.01,
        "eff_flen",
    ),
}


def scan_id(tel, distance):
    return f"optics.scan-{tel.lower()}-{distance}"


def scan(runs, cid):
    root = runs.dir(cid) / "scan"
    return {
        tool: [
            Table.read(
                next((seed / tool / "results").glob("*.ecsv")), format="ascii.ecsv"
            )
            for seed in sorted(root.glob("seed*"))
        ]
        for tool in ("sim_telarray", "obdeect")
    }


def scan_compare(data, column, factor):
    """Field angle per position, seed-mean values of both tools and their difference (%)."""
    values = {
        tool: np.array([np.asarray(t[column], float) * factor for t in tables])
        for tool, tables in data.items()
    }
    angle = np.asarray(data["sim_telarray"][0]["off axis angle"], float)
    keep = np.all([np.isfinite(v).all(axis=0) for v in values.values()], axis=0)
    sim, obd = values["sim_telarray"][:, keep], values["obdeect"][:, keep]
    ratio = (obd / sim - 1) * 100
    # Student t, 90 %, len(seeds) - 1 degrees of freedom
    t90 = {3: 2.920, 5: 2.132}.get(len(ratio), Z90)
    error = t90 * ratio.std(axis=0, ddof=1) / np.sqrt(len(ratio))
    return angle[keep], sim.mean(axis=0), obd.mean(axis=0), ratio.mean(axis=0), error


def by_radius(angle, values):
    radii = np.unique(np.round(angle, 3))
    groups = [values[np.isclose(angle, r, atol=2e-3)] for r in radii]
    mean = np.array([g.mean() for g in groups])
    spread = np.array(
        [mean - [g.min() for g in groups], [g.max() for g in groups] - mean]
    )
    return radii, mean, np.clip(spread, 0, None)


def figure_scan(runs, figures, fov_radius):
    data = scan(runs, scan_id("LSTN-01", "10km"))
    for key, (column, name, label, factor, _) in QUANT.items():
        angle, sim, obd, delta, error = scan_compare(data, column, factor)
        radii, sim_r, _ = by_radius(angle, sim)
        margin = margin_of(entry(runs, scan_id("LSTN-01", "10km"), name)) * 100
        model = None
        if key == "flen":
            rel = num(runs, scan_id("LSTN-01", "10km"), "f_eff_model_rel_sim")
            model = np.average(sim[angle > 0]) / (1 + rel)
        two_panel(
            figures / f"optics-{key}.png",
            (radii, angle),
            sim_r,
            by_radius(angle, obd)[1],
            delta,
            error,
            margin,
            "Field angle (deg)",
            label,
            model=model,
        )
    # all telescopes and both source distances
    fig, axes = plt.subplots(
        3, 2, figsize=(8.4, 7.2), sharex=True, sharey="row", layout="constrained"
    )
    for col, (distance, title) in enumerate(
        (("10km", "source at 10 km"), ("inf", "source at infinity"))
    ):
        for n, tel in enumerate(TEL):
            data = scan(runs, scan_id(tel, distance))
            for row, (column, name, _, factor, _) in enumerate(QUANT.values()):
                angle, _, _, delta, _ = scan_compare(data, column, factor)
                radii, mean, spread = by_radius(angle, delta)
                axes[row, col].errorbar(
                    radii + 0.035 * (n - 1),
                    mean,
                    yerr=spread,
                    color=TC[tel],
                    marker=TM[tel],
                    ms=3.5,
                    lw=0.9,
                    label=tel,
                )
        axes[0, col].set_title(title, fontsize=10)
        axes[2, col].set_xlabel("Field angle (deg)")
    for row, (label, name) in enumerate(
        (
            ("PSF D80", "psf_d80_rel_worst"),
            ("Effective area", "eff_area_rel_worst"),
            ("Focal length", "eff_flen_rel_worst"),
        )
    ):
        margin = margin_of(entry(runs, scan_id("LSTN-01", "10km"), name)) * 100
        for col in (0, 1):
            band(axes[row, col], margin)
            axes[row, col].axvline(fov_radius, color=MODEL, lw=0.8, ls=":")
        axes[row, 0].set_ylabel(f"{label}\nobdeect − sim_telarray (%)", fontsize=9)
    axes[0, 1].annotate(
        "camera edge", (fov_radius, 0.04), xycoords=("data", "axes fraction"),
        fontsize=8, color=MODEL, rotation=90, ha="right", va="bottom",
    )  # fmt: skip
    top_legend(fig, axes[0, 0])
    save(fig, figures / "optics-telescopes.png")


def figure_cumulative(runs, figures):
    detail = runs.json("lst.optics.psf-cumulative-lstn-01", "details")
    fig, axis = plt.subplots(figsize=(5.6, 3.4), layout="constrained")
    axis.plot(
        detail["radii_cm"], detail["cumulative_fraction"], color=OBD, label="obdeect"
    )
    for name, value in (
        ("R50", "cum_r50_cm"),
        ("R80", "cum_r80_cm"),
        ("R95", "cum_r95_cm"),
    ):
        r = num(runs, "lst.optics.psf-cumulative-lstn-01", value)
        axis.axvline(r, color=MODEL, ls=":", lw=1)
        axis.annotate(f"{name} = {r:.2f} cm", (r, 0.05), rotation=90, fontsize=8,
                      color=MODEL, ha="right", va="bottom")  # fmt: skip
    axis.set_xlabel("Radius around the centroid (cm)")
    axis.set_ylabel("Contained fraction")
    axis.legend(loc="center right")
    save(fig, figures / "optics-cumulative.png")


def figure_transmission(runs, figures):
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.4, 3.4), layout="constrained")
    for tel in TEL:
        chain = runs.json(f"lst.optics.chain-{ID[tel]}", "details")
        wavelength = chain["wavelength_bins_nm"]
        optics = chain["bins"]["0deg"]["optics"]
        left.plot(wavelength, optics, color=TC[tel], marker=TM[tel],
                  ms=3, label=tel)  # fmt: skip
        eff = runs.json(f"lst.req.efficiency-{ID[tel]}", "details")
        right.plot(eff["wavelength_nm"], eff["efficiency"], color=TC[tel], label=tel)
    left.set_ylabel("Mirror and telescope transmission")
    right.set_ylabel("Total detection efficiency")
    for axis in (left, right):
        axis.set_xlabel("Wavelength (nm)")
        axis.set_ylim(0, None)
    top_legend(fig, left)
    save(fig, figures / "optics-transmission.png")


def figure_time_and_facets(runs, figures):
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.4, 3.4), layout="constrained")
    for n, tel in enumerate(TEL):
        cid = f"lst.optics.arrival-time-{ID[tel]}"
        rms = [num(runs, cid, f"rms_{a}deg_ns") * 1000 for a in (0, 1, 2)]
        left.plot([0, 1, 2], rms, color=TC[tel], marker=TM[tel], label=tel)
        facets = runs.json(f"lst.optics.single-facet-2f-{ID[tel]}", "details")["facets"]
        right.plot(
            [f["radius_of_curvature_m"] + 0.04 * (n - 1) for f in facets],
            [f["d80_mm"] for f in facets],
            TM[tel],
            color=TC[tel],
        )
    ranges = runs.json("lst.optics.single-facet-2f-lstn01", "details")
    for (name, (low, high)), hatch in zip(
        ranges["measurement_ranges_mm"].items(), ("", "///"), strict=False
    ):
        right.axhspan(low, high, color=MODEL, alpha=0.15, hatch=hatch, lw=0)
        right.annotate(
            f"measured range, {name}", (0.02, (low + high) / 2),
            xycoords=("axes fraction", "data"), fontsize=7.5, va="center",
        )  # fmt: skip
    left.set_xlabel("Field angle (deg)")
    left.set_xticks([0, 1, 2])
    left.set_ylabel("Arrival-time spread, RMS (ps)")
    right.set_xlabel("Facet radius of curvature (m)")
    right.set_ylabel("Single-facet spot D80 at 2f (mm)")
    right.set_ylim(0, None)
    top_legend(fig, left)
    save(fig, figures / "optics-time-facets.png")


def import_table(runs):
    def cell(kind, tel, text):
        cid = f"lst.import.{kind}-{tel}"
        if kind == "area" and tel == "lstn01":
            cid = "lst.import.area-projected-lstn01"
        if not runs.result(cid):
            return "not run"
        return f"{text(cid)}; {runs.outcome(cid)}"

    n = lambda c, k: num(runs, c, k)
    rows = [
        ("Mirror facets: number; largest position error against the mirror list", "mirrors",
         lambda c: f"{n(c, 'mirrors_model'):.0f}; {n(c, 'max_position_error_um'):.1g} µm"),
        ("Projected mirror area (m²)", "area",
         lambda c: f"{n(c, 'projected_area_m2'):.1f}"),
        ("Compiled focal plane minus model focus offset", "focus-analytic",
         lambda c: f"{n(c, 'compiled_minus_model_mm'):.1g} mm"),
        ("Camera body diameter minus model value", "obscurer",
         lambda c: f"{n(c, 'camera_body_diameter_error_cm'):.1g} cm"),
        ("Pixels; largest position error against the camera file", "camera",
         lambda c: f"{n(c, 'pixels_model'):.0f}; {n(c, 'max_position_error_um'):.1g} µm"),
        ("Camera field of view (deg)", "fov", lambda c: f"{n(c, 'fov_obdeect_deg'):.3f}"),
        ("Camera settings of the model that obdeect ignores", "provenance",
         lambda c: f"{n(c, 'ignored_count'):.0f}"),
    ]  # fmt: skip
    return table(
        ["Imported quantity"] + [f"{t[:4].upper()}-{t[4:]}" for t in ALL_LST],
        [[label] + [cell(kind, t, f) for t in ALL_LST] for label, kind, f in rows],
    )


def optics_page(runs, out):
    page = out / "lst" / "optics.md"
    figures = out / "lst" / "figures"
    main = scan_id("LSTN-01", "10km")
    fov_radius = num(runs, "lst.import.fov-lstn01", "fov_obdeect_deg") / 2
    figure_scan(runs, figures, fov_radius)
    figure_cumulative(runs, figures)
    figure_transmission(runs, figures)
    figure_time_and_facets(runs, figures)

    data = scan(runs, main)

    def worst(column, factor):
        angle, _, _, delta, _ = scan_compare(data, column, factor)
        i = int(np.argmax(np.abs(delta)))
        return delta[i], angle[i]

    scans = [scan_id(t, d) for t in TEL for d in ("10km", "inf")]
    rows = []
    for tel in TEL:
        for distance, name in (("10km", "10 km"), ("inf", "infinity")):
            c = scan_id(tel, distance)
            rows.append(
                [tel, name]
                + [
                    diff(runs, c, q[1], digits=3 if k == "flen" else 2)
                    for k, q in QUANT.items()
                ]
            )
    area_angle = worst("eff_area", 1.0)
    d80_angle = worst("psf_deg", 1.0)
    _, _, _, flen_delta, _ = scan_compare(data, "eff_flen", 0.01)
    flen_angle = scan_compare(data, "eff_flen", 0.01)[0]
    inner = flen_delta[(flen_angle > 0) & (flen_angle <= fov_radius)]
    size_area, found = injection(runs, main, "--inject-scale")
    size_psf, _ = injection(runs, main, "--inject-psf-scale")
    m = runs.json(main)
    psf_c = "optics.cumulative-psf-and-angles"
    root = runs.dir(psf_c)
    psf = json.loads((root / "psf" / "details.json").read_text())
    angles = json.loads((root / "angles" / "details.json").read_text())
    psf_metrics = {i["metric"]: i for i in runs.result(psf_c)["metrics"]}
    old = "optics.lst-7.0.0"

    main_d = [(t, d) for t in TEL for d in ("10km", "inf")]
    flen_bad = [c for c in scans if differs(runs, c, "eff_flen_rel_worst")]
    flen_values = [entry(runs, c, "eff_flen_rel_worst")["actual"] * 100 for c in scans]
    others_agree = all(
        entry(runs, c, q)["status"] == "PASS"
        for c in scans
        for q in ("psf_d80_rel_worst", "eff_area_rel_worst")
    )
    model_sim = [float(num(runs, c, "f_eff_model_rel_sim")) * 100 for c in scans]
    model_obd = [float(num(runs, c, "f_eff_model_rel_obd")) * 100 for c in scans]
    change = {
        k: [num(runs, c, f"area_offaxis_change_{k}_m2") for c in scans]
        for k in ("sim", "obd")
    }
    window = [f"optics.lst-window-{k}" for k in ("reference", "fixed", "focus-scan")]
    errors = sum(runs.result(c).get("status") == "ERROR" for c in window)
    # field angle up to which the focal lengths differ by more than half the largest value
    apart = flen_angle[np.abs(flen_delta) > 0.5 * np.abs(flen_delta).max()].max()
    beyond = np.abs(flen_delta[flen_angle > apart]).max()
    worst_d80 = {
        d: max(
            (entry(runs, scan_id(t, x), "psf_d80_rel_worst")["actual"] for t, x in main_d if x == d),
            key=abs,
        )
        for d in ("10km", "inf")
    }  # fmt: skip
    facet = runs.json("lst.optics.single-facet-2f-lstn01", "details")
    facet_top = max(high for _, high in facet["measurement_ranges_mm"].values())
    facet_d80 = [
        num(runs, f"lst.optics.single-facet-2f-{ID[t]}", "d80_median_mm") for t in TEL
    ]
    seeds_psf = len(psf["d80_cm_per_seed"]["obdeect"])
    detected = all(
        runs.result(c, "injection").get("sensitivity") == "detected" for c in scans
    )
    lines = [
        "# LST optics",
        "",
        "Telescopes LSTN-01, LSTN-02 and LSTS-01, simulation models 8.0.0. Both tools ray-trace the same",
        "telescope model. Differences are obdeect relative to sim_telarray. Import checks also cover LSTN-03 and LSTN-04.",
        "",
        "## Summary",
        "",
        f"- **The effective focal length differs** in {len(flen_bad)} of {len(scans)} point-source comparisons: obdeect − sim_telarray {span(flen_values, 3)} % (accepted {limit(runs, main, 'eff_flen_rel_worst')}).",
        "- PSF D80 and effective area agree at all field angles in all comparisons."
        if others_agree
        else "- **PSF D80 or effective area differs** in at least one comparison (table).",
        f"- **Neither tool reproduces the model focal length** within 0.1 %: sim_telarray {span(model_sim)} %, obdeect {span(model_obd)} %.",
        f"- **Effective-area variation up to 2.5 deg** (expectation below 1 m²): sim_telarray {min(change['sim']):.2f} to {max(change['sim']):.2f} m², obdeect {min(change['obd']):.2f} to {max(change['obd']):.2f} m². Both exceed it.",
        f"- **Camera window not studied**: {errors} of {len(window)} studies ended with an error; the third has the window off.",
        "",
        "## Point-source imaging",
        "",
        f"Set-up: point source at 10 km or infinity, zenith 20 deg, {int(num(runs, main, 'n_offsets'))} positions along x and y out to 2.75 deg,",
        f"{int(num(runs, main, 'seeds'))} random seeds. One simtools analysis measures D80, area and focal length for both tools.",
        "Table: field position with the least favourable result.",
        "",
        *table(
            [
                "Telescope",
                "Source",
                f"PSF D80 ({limit(runs, main, 'psf_d80_rel_worst')})",
                f"Effective area ({limit(runs, main, 'eff_area_rel_worst')})",
                f"Focal length ({limit(runs, main, 'eff_flen_rel_worst')})",
            ],
            rows,
        ),
        "",
        "Figures for LSTN-01 at 10 km: upper panel, mean over the four directions; lower panel, every field",
        "position with its 90 % confidence interval and the accepted range (green).",
        "",
        image("optics-d80.png", "PSF D80 against field angle"),
        "",
        image("optics-area.png", "Effective area against field angle"),
        "",
        image("optics-flen.png", "Effective focal length against field angle"),
        "",
        "All telescopes and source distances (points: mean over directions; bars: range over directions):",
        "",
        image(
            "optics-telescopes.png",
            "Differences for three telescopes and two source distances",
        ),
        "",
        "Findings (LSTN-01, 10 km):",
        "",
        f"- Focal length: obdeect is shorter by {-inner.max():.3f} to {-inner.min():.3f} % inside the camera ({fov_radius:.2f} deg). The difference persists to {apart:.2f} deg; further out it is at most {beyond:.3f} %. Cause not investigated.",
        f"- PSF D80: largest difference {d80_angle[0]:+.2f} % at {d80_angle[1]:.2f} deg. Least favourable of all telescopes: {worst_d80['10km'] * 100:+.2f} % with the source at 10 km, {worst_d80['inf'] * 100:+.2f} % at infinity. Cause not investigated.",
        f"- Effective area: largest difference {area_angle[0]:+.2f} % at {area_angle[1]:.2f} deg, outside the camera. The obdeect area variation is larger by {(float(m['area_offaxis_change_obd_m2']) - float(m['area_offaxis_change_sim_m2'])):.2f} m². Cause not investigated.",
        "",
        "Limits of the test:",
        "",
        f"- Reference self-test: {self_test(runs, main)}. The seed change did not alter the sim_telarray result.",
        f"- Sensitivity test: obdeect area multiplied by {size_area} and D80 by {size_psf} after the simulation; {'detected in all comparisons' if detected else found}. It checks the comparison, not the ray tracing.",
        "- D95 containment (planned) is not computed.",
        "",
        "## Cumulative PSF and incidence angles",
        "",
        f"Same model, on axis, {seeds_psf} seeds. The incidence angles are compared for the small-sized telescope SSTS-01",
        "(two mirrors) at 1 deg; they do not test the LSTs.",
        "",
        *table(
            ["Quantity", "sim_telarray", "obdeect", "Outcome"],
            [
                [
                    "D80 on axis, LSTN-01 (cm)",
                    f"{np.mean(psf['d80_cm_per_seed']['sim_telarray']):.3f}",
                    f"{np.mean(psf['d80_cm_per_seed']['obdeect']):.3f}",
                    word(psf_metrics["psf_d80_rel"]),
                ]
            ]
            + [
                [
                    f"Mean incidence angle, {part}, SSTS-01 (deg)",
                    f"{np.mean(angles['values_deg']['sim_telarray'][part]):.2f}",
                    f"{np.mean(angles['values_deg']['obdeect'][part]):.2f}",
                    word(psf_metrics[f"angle_{part}_delta_deg"]),
                ]
                for part in ("focal", "primary", "secondary")
            ],
        ),
        "",
        "The on-axis curve below is obdeect only. The LST-1 measurement is not digitised, so there is no comparison",
        "with data.",
        "",
        image("optics-cumulative.png", "Cumulative PSF of LSTN-01 on axis"),
        "",
        "## Wavelength dependence",
        "",
        "Left: mirror reflectivity and telescope transmission as traced by obdeect. It equals the product of the model",
        f"tables to {num(runs, 'lst.optics.chain-lstn01', 'response_vs_table_max_abs_rel'):.0e} relative (three telescopes: {', '.join(runs.outcome(f'lst.optics.chain-{ID[t]}') for t in TEL)}).",
        "Right: efficiency including the camera (obdeect only). The planned per-wavelength comparison with sim_telarray was not run.",
        "",
        image(
            "optics-transmission.png", "Transmission and efficiency against wavelength"
        ),
        "",
        "Total efficiency 300–550 nm, Cherenkov-weighted, obdeect (reference value of the performance document "
        + f"{float(runs.json('lst.req.efficiency-lstn01', 'details')['reference']):.3f}, sim_telarray not run): "
        + ", ".join(
            f"{t} {num(runs, f'lst.req.efficiency-{ID[t]}', 'total_efficiency_300_550'):.3f}"
            f" ({num(runs, f'lst.req.efficiency-{ID[t]}', 'total_efficiency_optics_no_qe_300_550'):.3f} without quantum efficiency)"
            for t in TEL
        )
        + ". **The value with quantum efficiency is far below the reference.** The definitions are not verified to be the same.",
        "",
        "## Arrival times and single facets (obdeect only)",
        "",
        "Time spread of parallel light on the focal plane, and the spot of ten individual facets at twice their focal",
        "length. sim_telarray was not run for either, so there is no tool comparison.",
        "",
        image(
            "optics-time-facets.png", "Arrival-time spread and single-facet spot size"
        ),
        "",
        f"The simulated facet spots (median D80 {np.mean(facet_d80):.0f} mm) are larger than the measured ranges (up to {facet_top:g} mm).",
        "The ranges refer to other facets and another",
        "surface roughness (run record).",
        "",
        "## Analytic and regression checks",
        "",
        *table(
            ["Check", "Result", "Outcome"],
            [
                [
                    "Mean incidence angle on the focal plane, LSTN-01 (expected 16 ± 0.5 deg; obdeect only)",
                    f"{num(runs, 'lst.optics.incidence-lstn-01', 'focal_inc_mean_deg'):.2f} deg",
                    runs.outcome("lst.optics.incidence-lstn-01"),
                ],
                [
                    "Zenith dependence of the mirror alignment spread, design model, against the sim_telarray formula",
                    f"largest difference {num(runs, 'optics.analytic-alignment-LSTN-design', 'max_formula_abs_difference_deg'):g} deg",
                    runs.outcome("optics.analytic-alignment-LSTN-design"),
                ],
                [
                    "Ray tracing from a sphere and from a plane (obdeect)",
                    f"{num(runs, 'optics.sphere-vs-plane', 'lst_detected_set_mismatch'):.0f} photons differ",
                    runs.outcome("optics.sphere-vs-plane"),
                ],
                [
                    "Light from below is blocked by the mirror backs (LST, MST, SST)",
                    f"{num(runs, 'optics.upward-absorption', 'detected_count'):.0f} photons detected",
                    runs.outcome("optics.upward-absorption"),
                ],
                [
                    "Model 7.0.0, LSTN-01: largest D80, area, focal-length difference",
                    f"{num(runs, old, 'psf_d80_rel_worst') * 100:+.2f} %, {num(runs, old, 'eff_area_rel_worst') * 100:+.2f} %, {num(runs, old, 'eff_flen_rel_worst') * 100:+.3f} %",
                    runs.outcome(old),
                ],
                [
                    "Camera window off, focus offset 6.55 cm: on-axis D80 (obdeect)",
                    f"{num(runs, 'optics.lst-window-reference', 'on_axis_d80_cm'):.3f} cm",
                    runs.outcome("optics.lst-window-reference"),
                ],
                [
                    "Camera window on, fixed focus, and focus scan",
                    "model parameter `camera_window_internal_transmittance` missing",
                    f"{runs.outcome('optics.lst-window-fixed')}, {runs.outcome('optics.lst-window-focus-scan')}",
                ],
                [
                    "Telescope transmission function against the analytic form",
                    "not run for the LSTs",
                    "not run",
                ],
            ],
        ),
        "",
        "## Model import",
        "",
        "Geometry compiled by obdeect against the model files. Measured projected mirror area of LST-1:",
        f"{runs.json('lst.import.area-projected-lstn01', 'details')['measurement_reference_m2']:g} m². LSTN-02 to 04 and LSTS-01 areas are checked against their mirror lists only.",
        "",
        *import_table(runs),
        "",
    ]
    cids = (
        scans
        + [psf_c, old, "optics.sphere-vs-plane", "optics.upward-absorption",
           "optics.analytic-alignment-LSTN-design", "lst.optics.incidence-lstn-01",
           "lst.optics.psf-cumulative-lstn-01"]
        + [f"lst.optics.{k}-{ID[t]}" for t in TEL for k in ("chain", "arrival-time", "single-facet-2f")]
        + [f"lst.req.efficiency-{ID[t]}" for t in TEL]
        + [f"optics.lst-window-{k}" for k in ("reference", "fixed", "focus-scan")]
        + [f"lst.import.{k}-{t}" for t in ALL_LST for k in ("mirrors", "camera", "fov", "obscurer", "provenance", "focus-analytic")]
        + [f"lst.import.area-{t}" for t in ALL_LST[1:]]
        + ["lst.import.area-projected-lstn01"]
    )  # fmt: skip
    lines += sources(
        page,
        runs,
        cids,
        [
            "optics_scan",
            "optics_psf_angles",
            "optics_details",
            "optics_analytic",
            "import_checks",
        ],
    )
    write_page(page, lines)
    return cids


# ========================================================================== camera

NSB_TAGS = ("off", "nsb1", "nsb3", "nsb10")


def cam(kind, tel, version="8.0.0"):
    return f"camera.{kind}-{ID[tel]}-{version}"


def figure_single_pe(runs, figures):
    fig, axes = panels(3)
    edges = None
    for col, tel in enumerate(TEL):
        data = pooled(runs, cam("single-pe", tel), ["q_sim", "q_native"])
        if edges is None:
            low, high = np.percentile(data["q_sim"][::10], [0.5, 99.9])
            edges = np.linspace(low, high, 90)
        centre = 0.5 * (edges[1:] + edges[:-1])
        counts = {}
        for key, name, color, _ in TOOLS:
            counts[key], _ = np.histogram(data[f"q_{key}"], edges)
            axes[0, col].step(centre, counts[key], where="mid", color=color, label=name,
                              lw=1.2 if key == "sim" else 0.9)  # fmt: skip
        good = counts["sim"] > 100
        ratio = (counts["native"][good] / counts["sim"][good] - 1) * 100
        axes[1, col].axhline(0, color=MODEL, lw=0.8)
        axes[1, col].plot(centre[good], ratio, ".", color="#222222", ms=3)
        axes[1, col].set_ylim(-6, 6)
        axes[0, col].set_yscale("log")
        axes[0, col].set_title(tel, fontsize=10)
        axes[1, col].set_xlabel("Pixel charge (ADC counts)")
    axes[0, 0].set_ylabel("Pixel-events per bin")
    axes[1, 0].set_ylabel("obdeect / sim − 1 (%)", fontsize=8.5)
    top_legend(fig, axes[0, 0])
    save(fig, figures / "camera-single-pe.png")


def levels_of(runs, cid):
    keys = runs.json(cid)
    return sorted(int(k[3:-12]) for k in keys if k.startswith("lin") and k.endswith("_charge_bias")
                  and k[3:-12].isdigit())  # fmt: skip


def figure_linearity(runs, figures):
    fig, axes = plt.subplots(
        2, 2, figsize=(8.4, 6.0), sharex=True, layout="constrained"
    )
    for n, tel in enumerate(TEL):
        cid = cam("linearity", tel)
        x = np.array(levels_of(runs, cid), float)
        shift = x * (1 + 0.06 * (n - 1))
        for axis, name in ((axes[0, 0], "charge_bias"), (axes[0, 1], "pe_bias")):
            y = [num(runs, cid, f"lin{v:g}_{name}") * 100 for v in x]
            e = [Z90 * num(runs, cid, f"lin{v:g}_{name}_se") * 100 for v in x]
            axis.errorbar(
                shift, y, e, color=TC[tel], marker=TM[tel], ms=4, lw=1, label=tel
            )
        for tool, _, color, _ in TOOLS:
            axes[1, 0].plot(
                x,
                [num(runs, cid, f"lin{v:g}_resolution_{tool}") for v in x],
                color=color,
                marker=TM[tel],
                ls="-" if tool == "sim" else "--",
                ms=4,
                lw=1,
            )
            axes[1, 1].plot(
                x,
                [num(runs, cid, f"lin{v:g}_switch_fraction_{tool}") for v in x],
                color=color,
                marker=TM[tel],
                ls="-" if tool == "sim" else "--",
                ms=4,
                lw=1,
            )
    margin = (
        margin_of(entry(runs, cam("linearity", "LSTN-01"), "lin_charge_bias_worst"))
        * 100
    )
    for axis, label in (
        (axes[0, 0], "Charge: obdeect − sim (%)"),
        (axes[0, 1], "p.e.: obdeect − sim (%)"),
    ):
        band(axis, margin)
        axis.set_ylim(-1.5 * margin, 1.5 * margin)
        axis.set_ylabel(label, fontsize=9)
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_ylabel("Intensity resolution σ/mean", fontsize=9)
    axes[1, 1].set_ylabel("Fraction of pixels in low gain", fontsize=9)
    axes[1, 0].plot([], [], color=SIM, label="sim_telarray")
    axes[1, 0].plot([], [], color=OBD, ls="--", label="obdeect")
    axes[1, 0].legend(loc="upper right", fontsize=8)
    for axis in axes[1]:
        axis.set_xscale("log")
        axis.set_xlabel("Light level (p.e. per pixel)")
    top_legend(fig, axes[0, 0])
    save(fig, figures / "camera-linearity.png")


def figure_pedestal(runs, figures):
    fig, axes = plt.subplots(
        3, 1, figsize=(6.4, 6.6), sharex=True, layout="constrained"
    )
    x = np.arange(len(NSB_TAGS))
    used = [t for t in TEL if runs.json(cam("pedestal-nsb", t))]
    for n, tel in enumerate(used):
        cid = cam("pedestal-nsb", tel)
        for tool, name, color, _ in TOOLS:
            axes[0].plot(
                x + 0.08 * n,
                [num(runs, cid, f"pedestal_{t}_rms_{tool}_adc") for t in NSB_TAGS],
                color=color,
                marker=TM[tel],
                mfc="white" if tool == "native" else color,
                ls="-" if tool == "sim" else "--",
                label=f"{name}, {tel}",
            )
        for axis, key, scale in (
            (axes[1], "mean_diff_adc", 1),
            (axes[2], "rms_ratio_minus_one", 100),
        ):
            axis.errorbar(
                x + 0.08 * n,
                [num(runs, cid, f"pedestal_{t}_{key}") * scale for t in NSB_TAGS],
                [
                    Z90 * num(runs, cid, f"pedestal_{t}_{key}_se") * scale
                    for t in NSB_TAGS
                ],
                fmt=TM[tel],
                color=TC[tel],
                label=tel,
            )
    cid = cam("pedestal-nsb", "LSTN-01")
    mean = margin_of(entry(runs, cid, "pedestal_off_mean_diff_adc"))
    rms = margin_of(entry(runs, cid, "pedestal_off_rms_ratio_minus_one")) * 100
    band(axes[1], mean)
    band(axes[2], rms)
    axes[1].set_ylim(-1.3 * mean, 1.3 * mean)
    axes[2].set_ylim(-1.3 * rms, 1.3 * rms)
    axes[0].set_ylabel("Pedestal RMS (ADC)")
    axes[0].legend(loc="upper left", fontsize=8)
    axes[1].set_ylabel("Mean: obdeect − sim\n(ADC)", fontsize=9)
    axes[2].set_ylabel("RMS: obdeect − sim\n(%)", fontsize=9)
    axes[1].legend(loc="upper right", ncols=2, fontsize=8)
    axes[2].set_xticks(x + 0.04, ["no NSB", "nominal NSB", "3 × NSB", "10 × NSB"])
    save(fig, figures / "camera-pedestal.png")


def figure_pixel_spread_and_timing(runs, figures):
    fig, axes = plt.subplots(
        2, 3, figsize=(9.9, 5.6), sharey="row", layout="constrained"
    )
    for col, tel in enumerate(TEL):
        flat = pooled(runs, cam("pixel-flat", tel), ["q_sim", "q_native"])
        times = pooled(runs, cam("timing", tel), ["sim", "native"])
        every = np.concatenate([times["sim"], times["native"]])
        middle = np.median(every)
        tbins = middle + np.arange(-0.6, 0.601, 0.03)
        for tool, name, color, _ in TOOLS:
            q = flat[f"q_{tool}"]
            # flashed pixels only take part in the spread
            per_pixel = q.mean(axis=0)
            axes[0, col].hist(per_pixel / per_pixel.mean(), np.linspace(0.94, 1.06, 61),
                              histtype="step", color=color, label=name)  # fmt: skip
            axes[1, col].hist(times[tool], tbins, histtype="step", color=color)
        axes[0, col].set_title(tel, fontsize=10)
        axes[0, col].set_xlim(0.94, 1.06)
        axes[0, col].set_xlabel("Mean pixel charge / camera mean")
        axes[1, col].set_xlabel("Trigger time (ns)")
    axes[0, 0].set_ylabel("Pixels per bin")
    axes[1, 0].set_ylabel("Events per bin")
    top_legend(fig, axes[0, 0])
    save(fig, figures / "camera-pixels-timing.png")


def figure_light_guide(runs, figures):
    fig, axes = panels(3, height=4.6)
    for col, tel in enumerate(TEL):
        cid = f"lst.cam.light-guide-angle-{ID[tel]}-8.0.0"
        rows = runs.json(cid, "details")["angles"]
        x = [r["angle_deg"] for r in rows]
        for tool, name, color, marker in TOOLS:
            axes[0, col].plot(x, [r[f"relative_{tool}"] for r in rows], color=color,
                              marker=marker, mfc="white" if tool == "native" else color,
                              label=name)  # fmt: skip
        margin = margin_of(entry(runs, cid, "angle_response_diff_worst")) * 100
        band(axes[1, col], margin)
        axes[1, col].errorbar(
            x,
            [r["value"] * 100 for r in rows],
            [Z90 * r["se"] * 100 for r in rows],
            fmt="o",
            color="#222222",
            ms=3,
        )
        axes[0, col].set_title(tel, fontsize=10)
        axes[1, col].set_xlabel("Incidence angle on the pixel (deg)")
    axes[0, 0].set_ylabel("Response / response at 0 deg")
    axes[1, 0].set_ylabel("obdeect − sim (%)", fontsize=8.5)
    top_legend(fig, axes[0, 0])
    save(fig, figures / "camera-light-guide.png")


def camera_page(runs, out):
    page = out / "lst" / "camera.md"
    figures = out / "lst" / "figures"
    figure_single_pe(runs, figures)
    figure_linearity(runs, figures)
    figure_pedestal(runs, figures)
    figure_pixel_spread_and_timing(runs, figures)
    figure_light_guide(runs, figures)

    def row(label, cids, name, **kw):
        return [
            f"{label} ({limit(runs, cids[0], name, kw.get('scale', 100.0), kw.get('unit', ' %'))})"
        ] + [diff(runs, c, name, **kw) for c in cids]

    spe = [cam("single-pe", t) for t in TEL]
    lin = [cam("linearity", t) for t in TEL]
    ped = [cam("pedestal-nsb", t) for t in TEL]
    flat = [cam("pixel-flat", t) for t in TEL]
    flash = [cam("flasher", t) for t in TEL]
    timing = [cam("timing", t) for t in TEL]
    qe = [f"lst.cam.qe-groups-{ID[t]}-8.0.0" for t in TEL]
    guide = [f"lst.cam.light-guide-angle-{ID[t]}-8.0.0" for t in TEL]

    summary = [
        row("Single p.e.: mean charge", spe, "spe_charge_bias"),
        row("Single p.e.: fitted gain", spe, "spe_gain_rel_diff", digits=1),
        row("Single p.e.: gain from photon statistics", spe, "spe_photostat_rel_diff"),
        row("Flat field 1–1000 p.e.: charge", lin, "lin_charge_bias_worst"),
        row(
            "Flat field: intensity resolution σ/mean",
            lin,
            "lin_resolution_rel_worst",
            digits=1,
        ),
        row(
            "Flat field: low-gain pixel fraction", lin, "lin_switch_fraction_diff_worst"
        ),
        row("Flasher: photo-electrons", flash, "pe_bias"),
        row("Flasher: charge", flash, "charge_bias"),
        row("Flasher: pulse width (FWHM)", flash, "pulse_fwhm_bias"),
        row("Pixel-to-pixel spread", flat, "pixel_spread_rel_diff"),
        row(
            "Pedestal mean, nominal NSB",
            ped,
            "pedestal_nsb1_mean_diff_adc",
            scale=1,
            unit=" ADC",
        ),
        row("Pedestal RMS, nominal NSB", ped, "pedestal_nsb1_rms_ratio_minus_one"),
        row("Mean trigger time", timing, "trigger_time_diff_ns", scale=1, unit=" ns"),
        ["Low/high quantum-efficiency pixel ratio against the model (± 0.3 %, obdeect)"]
        + [diff(runs, c, "qe_ratio_native_minus_plan") for c in qe],
        row("Light-guide angular response", guide, "angle_response_diff_worst"),
    ]

    res = {
        t: [
            num(runs, cam("linearity", t), f"lin1000_resolution_{k}") * 100
            for k in ("sim", "native")
        ]
        for t in TEL
    }
    top = {t: entry(runs, cam("single-pe", t), "spe_charge_bias") for t in TEL}
    times = []
    for tel in TEL:
        c = cam("timing", tel)
        sim, nat = (
            num(runs, c, "trigger_time_sd_sim_ns"),
            num(runs, c, "trigger_time_sd_native_ns"),
        )
        times.append(
            [tel, f"{sim:.3f}", f"{nat:.3f}", f"{(nat / sim - 1) * 100:+.0f} %"]
        )
    levels = levels_of(runs, lin[0])
    n_pix = num(runs, "lst.import.camera-lstn01", "pixels_model")
    ped_rows = []
    for tel in TEL:
        c = cam("pedestal-nsb", tel)
        if not runs.json(c):
            ped_rows.append(
                [tel]
                + ["–"] * 3
                + [f"{runs.outcome(c)}: merging the 12 parts exceeded the time limit"]
            )
            continue
        ped_rows.append(
            [
                tel,
                f"{num(runs, c, 'ac_residual_sim_nsb10_adc'):.3f} / {num(runs, c, 'ac_residual_native_nsb10_adc'):.3f}",
                f"{num(runs, c, 'nsb_tail_ge4pe_sim_fraction'):.2e} / {num(runs, c, 'nsb_tail_ge4pe_native_fraction'):.2e}",
                f"{num(runs, c, 'pedestal_off_rms_sim_adc'):.2f} / {num(runs, c, 'pedestal_off_rms_native_adc'):.2f}",
                runs.outcome(c),
            ]
        )
    old_ped = "camera.pedestal-nsb-lstn01-7.0.0"
    old_fl = "camera.flasher-lstn01-7.0.0"
    old_t = "camera.timing-lstn01-7.0.0"
    resp = "cal.flasher.response-lstn01"
    shower = "camera.shower-lsts-release"
    blocked = "cal.flasher.blocked-lst"
    nsb = [
        ("Pixel rate from the pedestal variance, zenith 20 deg", "site.nsb.pixel-rate-lstn01", "nsb1_z20_rate_ratio_minus_one"),
        ("Zenith scaling of the rate, 60 deg", "site.nsb.zenith-lstn01", "nsb1_z60_rate_ratio_minus_one"),
        ("Spectral folding against the reference", "site.nsb.spectral-folding-lstn01", "nsb_reference_relative_difference"),
        ("Moonlight over dark sky", "site.nsb.dark-moon-lstn01", "moon_over_dark_relative_difference"),
        ("Preset source rate against the model rate", "site.nsb.source-preset-lstn01", "preset_over_model_rate_minus_one"),
    ]  # fmt: skip
    size_q, _ = injection(runs, spe[0], "--inject-scale")
    size_flat, _ = injection(runs, flat[0], "--inject-scale")
    size_t, _ = injection(runs, timing[0], "--inject-time-shift-ns")

    spe_bad = [
        t for t, c in zip(TEL, spe, strict=True) if differs(runs, c, "spe_charge_bias")
    ]
    guide_bad = [
        t
        for t, c in zip(TEL, guide, strict=True)
        if differs(runs, c, "angle_response_diff_worst")
    ]
    flat_bad = [
        t
        for t, c in zip(TEL, flat, strict=True)
        if differs(runs, c, "pixel_spread_rel_diff")
    ]
    res_bad = [
        t
        for t, c in zip(TEL, lin, strict=True)
        if differs(runs, c, "lin_resolution_rel_worst")
    ]
    resolution = "; ".join(
        f"{t} {(res[t][1] / res[t][0] - 1) * 100:+.0f} %" for t in res_bad
    )
    spread = [float(r[3].split()[0]) for r in times]
    preset = "site.nsb.source-preset-lstn01"
    same_spe = all(
        np.array_equal(a, b)
        for a, b in zip(
            pooled(runs, spe[1], ["q_sim", "q_native"]).values(),
            pooled(runs, spe[2], ["q_sim", "q_native"]).values(),
            strict=True,
        )
    )
    missed = [t for t, c in zip(TEL, spe, strict=True)
              if runs.result(c, "injection").get("sensitivity") != "detected"]  # fmt: skip
    injected = [
        entry(runs, c, "spe_charge_bias", "injection")["actual"] * 100
        for t, c in zip(TEL, spe, strict=True)
        if t in missed
    ]
    clipped = "; ".join(
        f"{t} {num(runs, c, f'lin{levels[-2]}_clip_mismatch'):.2e} and {num(runs, c, f'lin{levels[-1]}_clip_mismatch'):.2e}"
        for t, c in zip(TEL, lin, strict=True)
    )
    trigger_times = [
        num(runs, c, f"lin{v}_trigger_time_diff_ns") for c in lin for v in levels
    ]
    lines = [
        "# LST camera",
        "",
        "Camera-only comparison: obdeect camera model and sim_telarray (optics bypassed) receive the same photons.",
        "Model 8.0.0, flasher-type light. Differences are obdeect relative to sim_telarray. Pedestal and pixel",
        "tests use random numbers of their own in each tool.",
        "",
        "## Summary",
        "",
        f"- **Light-guide angular response differs** for {names(guide_bad)}: up to {max(entry(runs, c, 'angle_response_diff_worst')['actual'] for c in guide) * 100:+.2f} %.",
        f"- **Single-p.e. mean charge differs** for {names(spe_bad)}: {span([top[t]['actual'] * 100 for t in spe_bad])} %.",
        f"- **Intensity resolution σ/mean at {levels[-1]} p.e. differs**, obdeect relative to sim_telarray: {resolution}.",
        f"- **Pixel-to-pixel spread differs** for {names(flat_bad)}.",
        f"- **Night-sky source preset of obdeect differs** from the pixel rate of the model: {num(runs, preset, 'preset_over_model_rate_minus_one') * 100:+.1f} % (LSTN-01).",
        "- Pedestal mean and RMS, flasher charge, mean trigger time and quantum-efficiency groups agree.",
        f"- The trigger-time spread is {min(spread):.0f} to {max(spread):.0f} % larger in obdeect; no limit was applied.",
        "",
        '"Value inside the limit, interval crosses it": the difference itself is within the accepted range,',
        "its 90 % confidence interval is not entirely.",
        "",
        *table(["Quantity (accepted range)", *TEL], summary),
        "",
        "## Single photo-electron response",
        "",
        f"Set-up: {int(num(runs, spe[0], 'spe_charge_bias_n'))} events, about {num(runs, spe[0], 'spe_pe_per_pixel_sim'):.2f} p.e. per pixel, no night-sky background, forced readout.",
        "",
        image("camera-single-pe.png", "Pixel charge spectra"),
        "",
        "Findings:",
        "",
        "- Mean charge difference (90 % interval, %): "
        + "; ".join(f"{t} {ci(top[t])}" for t in TEL)
        + f"; accepted {limit(runs, spe[0], 'spe_charge_bias')}. Cause not investigated.",
        f"- Sensitivity test misses for {names(missed)}: with the introduced error the mean-charge difference is {span(injected)} %, inside the accepted range. The error offsets the existing difference.",
        *(
            [
                "- The stored pixel charges of LSTN-02 and LSTS-01 are identical event by event. They are one measurement, not two."
            ]
            if same_spe
            else []
        ),
        "- The fitted gain is inconclusive for all telescopes: its statistical error exceeds the accepted range.",
        f"- Spectrum shape test (smallest corrected p-value): {', '.join(f'{num(runs, c, chr(115) + "pe_spectrum_holm_min_p"):.3f}' for c in spe)}; limit 0.001.",
        "",
        f"Limits: reference self-test {self_tests(runs, spe)}. Sensitivity test (obdeect charge × {size_q} after the simulation): {injections(runs, spe)}.",
        "",
        "## Linearity, resolution and gain switching",
        "",
        f"Set-up: flat field at {', '.join(str(v) for v in levels)} p.e. per pixel, forced readout. The planned 3000 p.e. level was not run.",
        "Upper panels: difference with 90 % interval and accepted range. Lower panels: both tools.",
        "",
        image("camera-linearity.png", "Linearity, resolution and low-gain fraction"),
        "",
        "Findings:",
        "",
        "- Charge and photo-electrons stay inside the accepted range at all levels.",
        "- obdeect gives the same resolution for LSTN-02 and LSTS-01 at all levels, sim_telarray only at the highest; their flat-field rows in the summary table are not independent.",
        f"- Resolution at {levels[-1]} p.e., sim_telarray / obdeect (%): "
        + "; ".join(f"{t} {s:.3f} / {o:.3f}" for t, (s, o) in res.items())
        + ". Cause not investigated.",
        f"- High-gain samples clipped in one tool only, at {levels[-2]} and {levels[-1]} p.e. ({n_pix:.0f} pixels per event): {clipped}. The plan asks for none; no limit is applied. Cause not investigated.",
        f"- Trigger times recorded in this forced-readout run differ by {min(trigger_times):.2f} to {max(trigger_times):.2f} ns (all three telescopes, obdeect relative to sim_telarray). No limit is applied; this is not the trigger-time test. Cause not investigated.",
        f"- Flat field 1–100 p.e., LSTN-01, calibration set-up: largest charge difference {diff(runs, resp, 'lin_charge_bias_worst')}.",
        "",
        f"Limits: reference self-test {self_tests(runs, lin)}. Sensitivity test (obdeect charge × {injection(runs, lin[0], '--inject-scale')[0]} after the simulation): {injections(runs, lin)}.",
        "",
        "## Pedestals and night-sky background",
        "",
        "Set-up: forced readout, no light, night-sky background (NSB) off, nominal, ×3 and ×10.",
        "",
        image("camera-pedestal.png", "Pedestal RMS and differences against NSB level"),
        "",
        *table(
            [
                "Telescope",
                "Baseline shift at 10 × NSB, sim / obdeect (ADC)",
                "Fraction of pulses ≥ 4 p.e., sim / obdeect",
                "RMS without NSB, sim / obdeect (ADC)",
                "Outcome",
            ],
            ped_rows,
        ),
        "",
        f"Model 7.0.0, LSTN-01: {runs.outcome(old_ped)}. Reference self-test: {self_tests(runs, ped)}.",
        f"Sensitivity test (obdeect ADC × {injection(runs, ped[0], '--inject-scale')[0]}): {injections(runs, ped)}.",
        "",
        "## Pixel-to-pixel spread and trigger timing",
        "",
        f"Upper row: mean charge of each pixel under flat illumination. Lower row: trigger time of {num(runs, timing[0], 'trigger_time_diff_ns_n'):.0f} flasher events.",
        "",
        image(
            "camera-pixels-timing.png",
            "Pixel charge spread and trigger-time distributions",
        ),
        "",
        "Trigger-time spread (RMS, ns). The test limits the mean only; the planned 3 % limit on the spread was not applied.",
        "",
        *table(
            [
                "Telescope",
                "sim_telarray",
                "obdeect",
                "Difference",
                "Same-distribution p-value (Anderson–Darling)",
            ],
            [
                r + [p_value(num(runs, c, "trigger_time_ad_p"))]
                for r, c in zip(times, timing, strict=True)
            ],
        ),
        "",
        f"Sensitivity tests: {size_flat} × charge on every second pixel, {injections(runs, flat)}; trigger time shifted by {size_t} ns, {injections(runs, timing)}.",
        "",
        "## Light-guide angular response",
        "",
        "Set-up: parallel light on every pixel at fixed incidence angles; response relative to normal incidence.",
        "",
        image("camera-light-guide.png", "Response against incidence angle"),
        "",
        "obdeect responds more than sim_telarray at all angles. Outside the accepted range: "
        + "; ".join(
            f"{t} at "
            + ", ".join(
                f"{r['angle_deg']:g}"
                for r in runs.json(c, "details")["angles"]
                if abs(r["value"])
                > margin_of(entry(runs, c, "angle_response_diff_worst"))
            )
            + " deg"
            for t, c in zip(TEL, guide, strict=True)
        )
        + ". Cause not investigated.",
        f"Reference self-test: {self_tests(runs, guide)}. Sensitivity test: {injections(runs, guide)}.",
        "",
        "## Further camera tests",
        "",
        *table(
            ["Test", "Result", "Outcome"],
            [
                [
                    "LSTS-01 to 04, 3000 gamma showers (model 7.0.0): photo-electrons, image size",
                    f"{num(runs, shower, 'pe_bias') * 100:+.2f} %, {num(runs, shower, 'image_size_rel') * 100:+.2f} %",
                    runs.outcome(shower),
                ],
                [
                    "Model 7.0.0, LSTN-01 flasher: charge",
                    f"{num(runs, old_fl, 'charge_bias') * 100:+.2f} %",
                    runs.outcome(old_fl),
                ],
                [
                    "Model 7.0.0, LSTN-01 mean trigger time",
                    f"{num(runs, old_t, 'trigger_time_diff_ns'):+.3f} ns",
                    runs.outcome(old_t),
                ],
                [
                    "Calibration light from the dish centre: fraction blocked by the camera (LSTN-01)",
                    f"{num(runs, blocked, 'blocked_fraction') * 100:.1f} %",
                    runs.outcome(blocked),
                ],
                [
                    "Single-photo-electron time resolution (requirement method)",
                    "not implemented",
                    "not run",
                ],
            ],
        ),
        "",
        "## Night-sky background rate (LSTN-01)",
        "",
        *table(
            ["Comparison", "Difference", "Outcome"],
            [
                [label, f"{num(runs, c, k) * 100:+.2f} %", runs.outcome(c)]
                for label, c, k in nsb
            ],
        ),
        "",
        f"Preset source: {num(runs, preset, 'preset_pixel_rate_ghz'):.3f} GHz per pixel; model value {num(runs, preset, 'model_nsb_pixel_rate_ghz'):.3f} GHz. This compares obdeect with the model, not with sim_telarray. Cause not investigated.",
        "",
    ]
    cids = (
        spe + lin + ped + flat + flash + timing + qe + guide
        + [old_ped, old_fl, old_t, resp, shower, blocked]
        + [c for _, c, _ in nsb]
    )  # fmt: skip
    lines += sources(
        page,
        runs,
        cids,
        [
            "camera_stimuli",
            "camera_flasher",
            "camera_timing",
            "camera_pixel_tests",
            "camera_shower",
        ],
    )
    write_page(page, lines)
    return cids


# ========================================================================== trigger


def figure_group_turnon(runs, figures):
    fig, axes = panels(3)
    for col, tel in enumerate(TEL):
        cid = f"lst.trg.turnon-group-{ID[tel]}-8.0.0"
        points = runs.json(cid, "details")["points"]
        x = [p["pe"] for p in points]
        for tool, name, color, marker in TOOLS:
            axes[0, col].plot(x, [p[f"fraction_{tool}"] for p in points], color=color,
                              marker=marker, mfc="white" if tool == "native" else color,
                              label=name)  # fmt: skip
        margin = margin_of(entry(runs, cid, "trigger_fraction_diff_worst"))
        band(axes[1, col], margin)
        axes[1, col].errorbar(
            x,
            [p["fraction_diff"] for p in points],
            [Z90 * p["fraction_diff_se"] for p in points],
            fmt="o",
            color="#222222",
            ms=3,
        )
        axes[0, col].set_title(tel, fontsize=10)
        axes[1, col].set_xlabel("Light level (photons per flashed pixel)")
    axes[0, 0].set_ylabel("Triggered fraction")
    axes[1, 0].set_ylabel("obdeect − sim", fontsize=9)
    top_legend(fig, axes[0, 0])
    save(fig, figures / "trigger-group-turnon.png")


def figure_camera_turnon(runs, figures):
    fig, axes = panels(3)
    for col, tel in enumerate(TEL):
        # per-event trigger flags (ref: sim_telarray, cand: obdeect) of all parts
        with np.load(chunk_files(runs, cam("trigger", tel))[0]) as part:
            x = json.loads(str(part["params"]))["intensities"]
        keys = [f"i{v}__{k}" for v in x for k in ("ref", "cand")]
        flags = pooled(runs, cam("trigger", tel), keys)
        for tool, name, color, marker in TOOLS:
            side = "ref" if tool == "sim" else "cand"
            axes[0, col].plot(x, [flags[f"i{v}__{side}"].mean() for v in x], color=color,
                              marker=marker, mfc="white" if tool == "native" else color,
                              label=name)  # fmt: skip
        difference = [
            flags[f"i{v}__cand"].mean() - flags[f"i{v}__ref"].mean() for v in x
        ]
        margin = margin_of(
            entry(runs, cam("trigger", tel), "trigger_fraction_diff_worst")
        )
        band(axes[1, col], margin)
        axes[1, col].plot(x, difference, "o", color="#222222", ms=3)
        axes[0, col].set_title(tel, fontsize=10)
        axes[1, col].set_xlabel("Photons per light source and event")
    axes[1, 0].set_ylabel("obdeect − sim", fontsize=9)
    axes[0, 0].set_ylabel("Triggered fraction")
    top_legend(fig, axes[0, 0])
    save(fig, figures / "trigger-camera-turnon.png")


def figure_bias(runs, figures):
    cid = "lst.trg.bias-curve-lstn01"
    detail = runs.json(cid, "details")["details_analysis"]["levels"]["1"]
    rows = detail["rows"]
    two_panel(
        figures / "trigger-bias.png",
        np.array([r["threshold"] for r in rows]),
        np.array(detail["rate_reference_hz"]),
        np.array(detail["rate_native_hz"]),
        np.array([r["value"] * 100 for r in rows]),
        np.array([Z90 * r["se"] * 100 for r in rows]),
        margin_of(entry(runs, cid, "bias_worst_ratio_minus_1_x1")) * 100,
        "Analog-sum threshold (model units)",
        "Accidental trigger rate (Hz)",
        logy=True,
    )


def trigger_page(runs, out):
    page = out / "lst" / "trigger.md"
    figures = out / "lst" / "figures"
    figure_group_turnon(runs, figures)
    figure_camera_turnon(runs, figures)
    figure_bias(runs, figures)
    group = [f"lst.trg.turnon-group-{ID[t]}-8.0.0" for t in TEL]
    camera = [cam("trigger", t) for t in TEL]
    topo = [f"camera.trigger-topology-{ID[t]}-8.0.0" for t in TEL]
    bias = "lst.trg.bias-curve-lstn01"
    current, kernel = "lst.trg.current-limit", "lst.trg.analog-sum-kernel"
    old = "camera.trigger-lstn01-7.0.0"
    half = []
    for tel, c in zip(TEL, group, strict=True):
        half.append(
            [
                tel,
                f"{num(runs, c, 'turnon_half_point_pe_sim'):.2f}",
                f"{num(runs, c, 'turnon_half_point_pe_native'):.2f}",
                diff(runs, c, "turnon_half_point_rel_diff"),
                diff(
                    runs, c, "trigger_fraction_diff_worst", scale=1, unit="", digits=4
                ),
                self_test(runs, c),
            ]
        )
    shift, _ = injection(runs, group[0], "--inject-threshold-factor")
    table_bias = runs.json(bias, "details")
    exposure = table_bias["table"]["exposure_s"]
    counts = table_bias["table"]["nsb"]["1"]
    group_bad = [
        t
        for t, c in zip(TEL, group, strict=True)
        if differs(runs, c, "trigger_fraction_diff_worst")
    ]
    camera_argv = [a for x in CASES[camera[0]]["commands"] for a in x.get("argv", [])]
    camera_events = camera_argv[camera_argv.index("--events") + 1]
    transition = {int(num(runs, c, "turnon_transition_points")) for c in camera}
    stars = [num(runs, current, f"current_star_x{k}_uA") for k in (1, 10, 100)]
    disabled = [f"{k} ×" for k, v in zip((1, 10, 100), stars, strict=True)
                if v >= num(runs, current, "current_limit_ua")]  # fmt: skip
    lines = [
        "# LST trigger",
        "",
        "Analog-sum trigger of the LST camera, obdeect camera model against sim_telarray (optics bypassed), model 8.0.0.",
        "Shower trigger probabilities and array multiplicity are on the [shower page](showers.md).",
        "",
        "## Summary",
        "",
        f"- **The turn-on of one trigger group differs** for {names(group_bad)}: obdeect triggers more often, by up to {max(entry(runs, c, 'trigger_fraction_diff_worst')['actual'] for c in group):+.4f} in triggered fraction. The difference itself is inside the ± 0.02 limit; its 90 % interval is not.",
        f"- The 50 % points differ by at most {max(abs(entry(runs, c, 'turnon_half_point_rel_diff')['actual']) for c in group) * 100:.2f} %.",
        f"- **Whole-camera turn-on is inconclusive** (too few events): largest fraction difference {max(entry(runs, c, 'trigger_fraction_diff_worst')['actual'] for c in camera):+.3f}. The sim_telarray self-comparison differs for {names(t for t, c in zip(TEL, camera, strict=True) if self_test(runs, c) == OUTCOME['FAIL'])}.",
        f"- **The accidental trigger rate is inconclusive** (too few counts): least favourable difference {entry(runs, bias, 'bias_worst_ratio_minus_1_x1')['actual'] * 100:+.0f} %.",
        "- Trigger-group membership agrees exactly with the sim_telarray camera file, the analog-sum processing with a re-implementation of its code.",
        "",
        "## Turn-on of one trigger group",
        "",
        f"Set-up: the 21 pixels of one analog sum are flashed, NSB on, {runs.json(group[0], 'details')['events']} events per level.",
        "Pixel-to-pixel variations are switched off in both tools.",
        "",
        image("trigger-group-turnon.png", "Triggered fraction of one analog-sum group"),
        "",
        *table(
            [
                "Telescope",
                "50 % point sim_telarray (photons)",
                "50 % point obdeect (photons)",
                f"50 % point difference ({limit(runs, group[0], 'turnon_half_point_rel_diff')})",
                f"Fraction difference, least favourable ({limit(runs, group[0], 'trigger_fraction_diff_worst', 1, '')})",
                "Reference self-test",
            ],
            half,
        ),
        "",
        f"Sensitivity test (obdeect threshold × {shift}): {injections(runs, group)}.",
        "",
        "## Turn-on of the whole camera",
        "",
        f"Set-up: flat light on all pixels, NSB off, {camera_events} events per level.",
        "",
        image("trigger-camera-turnon.png", "Triggered fraction of the camera"),
        "",
        *table(
            [
                "Telescope",
                "Largest fraction difference (± 0.02)",
                "Events needed per level",
                "Reference self-test",
            ],
            [
                [
                    t,
                    diff(
                        runs,
                        c,
                        "trigger_fraction_diff_worst",
                        scale=1,
                        unit="",
                        digits=4,
                    ),
                    f"{num(runs, c, 'trigger_fraction_events_required'):.0f}",
                    self_test(runs, c),
                ]
                for t, c in zip(TEL, camera, strict=True)
            ]
            + [
                [
                    "LSTN-01, model 7.0.0 (200 events)",
                    diff(
                        runs,
                        old,
                        "trigger_fraction_diff_worst",
                        scale=1,
                        unit="",
                        digits=4,
                    ),
                    f"{num(runs, old, 'trigger_fraction_events_required'):.0f}",
                    self_test(runs, old),
                ]
            ],
        ),
        "",
        f"Limits of the test: only {names(map(str, sorted(transition)))} light level lies in the transition, so the curve shape is not tested.",
        f"Sensitivity test (obdeect photons × {injection(runs, camera[0], '--inject-scale')[0]}): {injections(runs, camera)}.",
        "",
        "## Accidental trigger rate (LSTN-01)",
        "",
        f"Set-up: NSB only at the nominal level, total exposure {exposure * 1000:g} ms per threshold and tool.",
        "",
        image("trigger-bias.png", "Accidental trigger rate against threshold"),
        "",
        f"- Counts, sim_telarray: {', '.join(map(str, counts['reference']))}; obdeect: {', '.join(map(str, counts['native']))}.",
        f"- Least favourable rate difference: {diff(runs, bias, 'bias_worst_ratio_minus_1_x1', digits=0)} (accepted {limit(runs, bias, 'bias_worst_ratio_minus_1_x1')}).",
        "- The curve covers one NSB level. The planned threshold range of 0.5 to 2 × nominal and exposure were not reached.",
        "- The safe threshold (NSB rate against proton rate) was not determined: no proton rate table.",
        f"- Reference self-test: {self_test(runs, bias)}. Sensitivity test (obdeect threshold × {injection(runs, bias, '--inject-scale')[0]}): {injection(runs, bias, '--inject-scale')[1]}.",
        "",
        "## Trigger logic and pixel current limit",
        "",
        *table(
            ["Check", "Result", "Outcome"],
            [
                [
                    f"Trigger groups of {t} against the sim_telarray camera file",
                    f"{num(runs, c, 'topology_config_groups'):.0f} groups, {num(runs, c, 'topology_unmatched_groups'):.0f} unmatched",
                    runs.outcome(c),
                ]
                for t, c in zip(TEL, topo, strict=True)
            ]
            + [
                [
                    "Analog-sum shaping and clipping against a re-implementation of the sim_telarray code",
                    f"{num(runs, kernel, 'kernel_cases'):.0f} step and double pulses, {num(runs, kernel, 'kernel_mismatches'):.0f} mismatches",
                    runs.outcome(kernel),
                ],
                [
                    "Pixel disabled by a bright star, 1 / 10 / 100 × NSB (LSTN-01): analytic rule only",
                    f"{num(runs, current, 'current_star_x1_uA'):.1f} / {num(runs, current, 'current_star_x10_uA'):.1f} / {num(runs, current, 'current_star_x100_uA'):.0f} µA, limit {num(runs, current, 'current_limit_ua'):.0f} µA; disabled at {names(disabled)}",
                    runs.outcome(current) + "; obdeect not compared",
                ],
            ],
        ),
        "",
        "The pixel-current check does not test obdeect: the set of disabled pixels is not written by the obdeect run.",
        "",
    ]
    cids = group + camera + topo + [bias, current, kernel, old]
    lines += sources(
        page,
        runs,
        cids,
        [
            "trigger_group_turnon",
            "camera_trigger",
            "trigger_bias_run",
            "trigger_kernels",
            "trigger_topology",
            "trigger_current_limit",
        ],
    )
    write_page(page, lines)
    return cids


# ========================================================================== showers

HILLAS = {
    "hillas-lstn01-gamma20": ("LSTN-01", "γ 20°"),
    "hillas-lstn01-az180": ("LSTN-01", "γ 20°, az. 180°"),
    "hillas-lstn01-gamma40": ("LSTN-01", "γ 40°"),
    "hillas-lstn01-gamma60": ("LSTN-01", "γ 60°"),
    "hillas-lstn01-proton20": ("LSTN-01", "p 20°"),
    "offaxis-lstn01-diffuse": ("LSTN-01", "γ diffuse 20°"),
    "saturation-lstn01": ("LSTN-01", "γ 3–10 TeV"),
    "hillas-lstn02-gamma20": ("LSTN-02", "γ 20°"),
    "hillas-lsts01-gamma20": ("LSTS-01", "γ 20°"),
    "hillas-lsts01-gamma40": ("LSTS-01", "γ 40°"),
    "hillas-lsts01-proton20": ("LSTS-01", "p 20°"),
}


def shw(key):
    return f"lst.shw.{key}-8.0.0"


def figure_hillas(runs, figures):
    keys = list(HILLAS)
    names = ("size", "width", "length", "distance")
    fig, axes = plt.subplots(
        1, 4, figsize=(10.5, 4.8), sharey=True, layout="constrained"
    )
    margin = margin_of(entry(runs, shw(keys[0]), "hillas_width_rel")) * 100
    for axis, name in zip(axes, names, strict=True):
        axis.axvspan(-margin, margin, color=BAND, alpha=0.10, lw=0)
        axis.axvline(0, color=MODEL, lw=0.8)
        for y, key in enumerate(keys):
            tel = HILLAS[key][0]
            value = num(runs, shw(key), f"hillas_{name}_rel") * 100
            error = Z90 * num(runs, shw(key), f"hillas_{name}_rel_se") * 100
            axis.errorbar(value, y, xerr=error, fmt=TM[tel], color=TC[tel], ms=5,
                          label=tel if y in (0, 7, 8) else None)  # fmt: skip
        axis.set_title(f"Image {name}", fontsize=10)
        axis.set_xlim(-10, 10)
        axis.set_xlabel("obdeect − sim_telarray (%)", fontsize=8.5)
    axes[0].set_yticks(
        range(len(keys)),
        [
            f"{HILLAS[k][0]} {HILLAS[k][1]} ({num(runs, shw(k), 'hillas_size_n'):.0f})"
            for k in keys
        ],
    )
    axes[0].set_ylim(len(keys) - 0.5, -0.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=3)
    save(fig, figures / "showers-hillas.png")


def binned(ref, cand, x, edges):
    """Difference of means cand/ref - 1 (%) with its standard error in bins of x."""
    centre, value, error, count = [], [], [], []
    for low, high in itertools.pairwise(edges):
        use = (x >= low) & (x < high) & np.isfinite(ref) & np.isfinite(cand)
        if use.sum() < 20:
            continue
        r, c = ref[use], cand[use]
        ratio = c.mean() / r.mean()
        centre.append(np.median(x[use]))
        value.append((ratio - 1) * 100)
        error.append((c - ratio * r).std(ddof=1) / np.sqrt(use.sum()) / r.mean() * 100)
        count.append(int(use.sum()))
    return np.array(centre), np.array(value), np.array(error), count


SAMPLES = (
    ("hillas-lsts01-gamma20", "LSTS-01 γ", "LSTS-01", "^", "-"),
    ("hillas-lsts01-proton20", "LSTS-01 protons", "LSTS-01", "v", "--"),
    ("saturation-lstn01", "LSTN-01 γ 3–10 TeV", "LSTN-01", "o", "-"),
)


def figure_size_dependence(runs, figures):
    fig, axes = plt.subplots(
        2, 1, figsize=(6.4, 5.0), sharex=True, layout="constrained"
    )
    edges = np.array([0, 100, 200, 400, 800, 1600, 3200, 1e4, 3e4, 1e5, 1e7])
    margin = margin_of(entry(runs, shw(SAMPLES[0][0]), "hillas_width_rel")) * 100
    for axis, name in zip(axes, ("width", "length"), strict=True):
        band(axis, margin)
        for key, label, tel, marker, style in SAMPLES:
            data = pooled(
                runs, shw(key), ["ref__size", f"ref__{name}", f"cand__{name}"]
            )
            x, y, e, _ = binned(
                data[f"ref__{name}"], data[f"cand__{name}"], data["ref__size"], edges
            )
            axis.errorbar(
                x, y, Z90 * e, color=TC[tel], marker=marker, ls=style, label=label
            )
        axis.set_ylabel(f"Image {name}\nobdeect − sim_telarray (%)", fontsize=9)
        axis.set_ylim(-4, 24)
    axes[1].set_xscale("log")
    axes[1].set_xlabel("Image size in sim_telarray (p.e.)")
    top_legend(fig, axes[0])
    save(fig, figures / "showers-size.png")


def figure_offaxis(runs, figures):
    key = shw("offaxis-lstn01-diffuse")
    data = pooled(
        runs,
        key,
        ["ref__distance", "ref__size", "cand__size", "ref__width", "cand__width"],
    )
    edges = np.arange(0, 2.51, 0.5)
    fig, axes = plt.subplots(
        2, 1, figsize=(6.0, 4.6), sharex=True, layout="constrained"
    )
    for axis, name in zip(axes, ("size", "width"), strict=True):
        x, y, e, _ = binned(
            data[f"ref__{name}"], data[f"cand__{name}"], data["ref__distance"], edges
        )
        band(axis, margin_of(entry(runs, key, f"hillas_{name}_rel")) * 100)
        axis.errorbar(x, y, Z90 * e, color=TC["LSTN-01"], marker="o")
        axis.set_ylabel(f"Image {name}\nobdeect − sim (%)", fontsize=9)
    axes[1].set_xlabel("Image centroid distance from the camera centre (deg)")
    save(fig, figures / "showers-offaxis.png")


def figure_array_trigger(runs, figures):
    detail = runs.json("lst.shw.array-trigger-lstn-8.0.0", "details")
    margin = margin_of(
        entry(
            runs, "lst.shw.array-trigger-lstn-8.0.0", "trigger_prob_diff_energy_worst"
        )
    )
    fig, axes = panels(2, width=4.0)
    for col, (key, xlabel) in enumerate(
        (("bins_energy", "Energy (GeV)"), ("bins_impact", "Impact distance (m)"))
    ):
        bins = detail[key]
        x = np.arange(len(bins))
        for tool, name, color, marker in (
            ("reference", "sim_telarray", SIM, "o"),
            ("candidate", "obdeect", OBD, "s"),
        ):
            axes[0, col].plot(x, [b[f"{tool}_fraction"] for b in bins], color=color, marker=marker,
                              mfc="white" if tool == "candidate" else color, label=name)  # fmt: skip
        band(axes[1, col], margin)
        axes[1, col].errorbar(
            x,
            [b["value"] for b in bins],
            [Z90 * b["se"] for b in bins],
            fmt="o",
            color="#222222",
            ms=3,
        )
        axes[1, col].set_xticks(x, [f"{b['low']:g}–{b['high']:g}" for b in bins])
        axes[1, col].set_xlabel(xlabel)
    axes[0, 0].set_ylabel("Telescope trigger probability")
    axes[1, 0].set_ylabel("obdeect − sim", fontsize=9)
    top_legend(fig, axes[0, 0])
    save(fig, figures / "showers-array-trigger.png")


def figure_muon(runs, figures):
    camera = "lst.shw.muon-ring-camera-lstn01-8.0.0"
    aperture = "lst.shw.muon-ring-aperture"
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.4, 3.4), layout="constrained")
    arcs = runs.json(camera, "details")["arcs"]
    left.errorbar([a["sector"] for a in arcs], [a["value"] * 100 for a in arcs],
                  [Z90 * a["se"] * 100 for a in arcs], fmt="o", color=TC["LSTN-01"])  # fmt: skip
    band(left, margin_of(entry(runs, camera, "ring_arc_pe_rel_worst")) * 100)
    left.set_xlabel("Ring sector")
    left.set_ylabel("obdeect − sim_telarray (%)")
    left.set_title("Photo-electrons per arc in the camera", fontsize=10)
    arcs = runs.json(aperture, "details")["arcs"]
    right.errorbar(
        [a["impact_m"] + 0.15 * (a["arc"] % 8 - 3.5) for a in arcs],
        [a["value"] * 100 for a in arcs],
        [Z90 * a["se"] * 100 for a in arcs],
        fmt=".",
        color=OBD,
    )
    band(right, margin_of(entry(runs, aperture, "ring_arc_analytic_rel_worst")) * 100)
    right.set_xlabel("Muon impact distance (m)")
    right.set_ylabel("obdeect − analytic (%)")
    right.set_title("Photons per arc on the dish", fontsize=10)
    save(fig, figures / "showers-muon.png")


def showers_page(runs, out):
    page = out / "lst" / "showers.md"
    figures = out / "lst" / "figures"
    figure_hillas(runs, figures)
    figure_size_dependence(runs, figures)
    figure_offaxis(runs, figures)
    figure_array_trigger(runs, figures)
    figure_muon(runs, figures)
    hillas = [shw(k) for k in HILLAS if k != "saturation-lstn01"]
    sat = shw("saturation-lstn01")
    hrows = []
    for key, (tel, label) in HILLAS.items():
        c = shw(key)
        if key == "saturation-lstn01":
            continue
        hrows.append(
            [
                f"{tel} {label}",
                f"{num(runs, c, 'image_pairs_n'):.0f}",
                diff(runs, c, "hillas_size_rel"),
                diff(runs, c, "hillas_width_rel"),
                diff(runs, c, "hillas_length_rel"),
                diff(runs, c, "hillas_time_gradient_diff", scale=1, unit=" ns/deg"),
                f"{num(runs, c, 'hillas_skewness_diff'):+.3f}",
                self_test(runs, c),
            ]
        )
    chain = [
        ("LSTN-01 γ 20°", "chain.optics-bypass1-lstn01-8.0.0"),
        ("LSTN-01 γ 60°", "chain.optics-bypass1-lstn01-60deg-8.0.0"),
        ("LSTN-01 γ 20°, model 7.0.0", "chain.optics-bypass1-lstn01-7.0.0"),
    ]
    prows = [
        [
            label,
            f"{num(runs, c, 'matched_event_telescope_samples'):.0f}",
            diff(runs, c, "chain_pe_bias"),
            diff(runs, c, "chain_time_bias_ns", scale=1, unit=" ns"),
            f"{num(runs, c, 'mean_image_reduced_chi2'):.3f}",
            self_test(runs, c),
        ]
        for label, c in chain
    ]
    with_atm = [
        (
            "obdeect atmosphere and optics, sim_telarray camera and trigger (optics bypassed)",
            "chain.simtools-bypass1",
        ),
        (
            "obdeect atmosphere and optics, sim_telarray camera only",
            "chain.simtools-bypass3",
        ),
        ("Production set-up with photon thinning", "chain.mode3-envelope"),
    ]
    arows = [
        [
            label,
            f"{num(runs, c, 'reference_camera_events'):.0f} / {num(runs, c, 'candidate_camera_events'):.0f}",
            diff(runs, c, "photoelectron_relative_bias"),
            diff(runs, c, "trigger_probability_diff_worst", scale=1, unit="", digits=3)
            if entry(runs, c, "trigger_probability_diff_worst")
            else f"{num(runs, c, 'trigger_pattern_mismatches'):.0f} mismatches, no limit",
            self_test(runs, c),
        ]
        for label, c in with_atm
    ]
    sub = "chain.atmosphere-substitution"
    atm, azi = (
        f"lst.shw.differential-{k}-lstn01-8.0.0" for k in ("atmosphere", "azimuth")
    )
    array = "lst.shw.array-trigger-lstn-8.0.0"
    camera_mu, aperture = (
        "lst.shw.muon-ring-camera-lstn01-8.0.0",
        "lst.shw.muon-ring-aperture",
    )
    big = shw("hillas-lsts01-gamma20")
    best_p = shw("hillas-lsts01-proton20")
    size, _ = injection(runs, big, "--inject-scale")
    proton = pooled(runs, best_p, ["ref__size", "ref__width", "cand__width"])
    low = binned(
        proton["ref__width"],
        proton["cand__width"],
        proton["ref__size"],
        np.array([200.0, 400, 800]),
    )
    samples = [k for k in HILLAS if k != "saturation-lstn01"]
    width_bad = [
        f"{HILLAS[k][0]} {HILLAS[k][1]} ({num(runs, shw(k), 'hillas_width_rel') * 100:+.1f} %)"
        for k in samples
        if shw(k) != big and differs(runs, shw(k), "hillas_width_rel")
    ]
    inconclusive = [
        k for k in samples
        if entry(runs, shw(k), "hillas_width_rel")["status"] == "UNDERPOWERED"
    ]  # fmt: skip
    size_ok = [
        f"{HILLAS[k][0]} {HILLAS[k][1]}" for k in samples
        if entry(runs, shw(k), "hillas_size_rel")["status"] == "PASS"
    ]  # fmt: skip
    self_bad = [
        f"{HILLAS[k][0]} {HILLAS[k][1]} (image parameters)" for k in samples
        if self_test(runs, shw(k)) == OUTCOME["FAIL"]
    ] + [f"the {label} chain (photo-electrons)" for label, c in chain
         if self_test(runs, c) == OUTCOME["FAIL"]]  # fmt: skip
    bypass = [
        c for _, c in with_atm if entry(runs, c, "trigger_probability_diff_worst")
    ]
    above = []
    for key in ("hillas-lsts01-gamma20", "hillas-lsts01-proton20"):
        data = pooled(runs, shw(key), ["ref__size", "ref__width", "cand__width"])
        above += list(binned(data["ref__width"], data["cand__width"], data["ref__size"],
                             np.array([800.0, 1600, 3200, 1e4, 3e4, 1e5, 1e7]))[1])  # fmt: skip
    d80 = max(
        abs(entry(runs, scan_id(t, d), "psf_d80_rel_worst")["actual"])
        for t in TEL for d in ("10km", "inf")
    ) * 100  # fmt: skip
    sectors = runs.json(camera_mu, "details")["arcs"]
    lines = [
        "# LST showers",
        "",
        "Paired comparison on the same CORSIKA showers. In the main comparison only the **optics** differ: obdeect traces the",
        "photons, sim_telarray provides camera and trigger in both branches, and no atmosphere is applied.",
        "The obdeect camera is tested separately ([camera page](camera.md)).",
        "",
        "## Summary",
        "",
        f"- **Images are wider and longer in obdeect** in the largest sample, LSTS-01 γ 20° ({num(runs, big, 'image_pairs_n'):.0f} images): width {num(runs, big, 'hillas_width_rel') * 100:+.2f} %, length {num(runs, big, 'hillas_length_rel') * 100:+.2f} % (accepted {limit(runs, big, 'hillas_width_rel')}).",
        f"- Width also differs for {names(width_bad)}.",
        f"- **Muon rings in the LSTN-01 camera differ**: photo-electrons per arc {num(runs, camera_mu, 'ring_arc_pe_rel_worst') * 100:+.2f} %, ring width {num(runs, camera_mu, 'ring_width_rel') * 100:+.2f} %.",
        f"- **With the obdeect atmosphere the trigger probability differs** by up to {max(entry(runs, c, 'trigger_probability_diff_worst')['actual'] for c in bypass):+.3f}; {names(f'{num(runs, c, chr(99) + "andidate_camera_events"):.0f}' for c in bypass)} camera events against {num(runs, bypass[0], 'reference_camera_events'):.0f} in sim_telarray. These tests have no independent self-comparison.",
        f"- {len(inconclusive)} of {len(hrows)} image-parameter samples have an inconclusive width. The plan asks for at least 3000 showers.",
        f"- Image size agrees for {names(size_ok)}. With optics-only differences, telescope trigger probability and multiplicity of four LSTs agree.",
        f"- The sim_telarray self-comparison differs for {names(self_bad)}.",
        "",
        "## Image parameters",
        "",
        "Points: difference of the sample means with 90 % interval; green: accepted range. Numbers in brackets: image pairs.",
        "",
        image("showers-hillas.png", "Image parameter differences per shower sample"),
        "",
        *table(
            [
                "Sample",
                "Images",
                f"Size ({limit(runs, big, 'hillas_size_rel')})",
                f"Width ({limit(runs, big, 'hillas_width_rel')})",
                f"Length ({limit(runs, big, 'hillas_length_rel')})",
                f"Time gradient ({limit(runs, big, 'hillas_time_gradient_diff', 1, ' ns/deg')})",
                "Skewness difference (no limit)",
                "Reference self-test",
            ],
            hrows,
        ),
        "",
        "Width and length against image size (the parameter closest to energy in the stored data):",
        "",
        image("showers-size.png", "Width and length differences against image size"),
        "",
        f"- LSTS-01 protons: the width excess is larger for small images: {low[1][0]:+.0f} ± {Z90 * low[2][0]:.0f} % at 200–400 p.e. and {low[1][1]:+.0f} ± {Z90 * low[2][1]:.0f} % at 400–800 p.e. (90 % intervals;",
        f"  binned in sim_telarray size, not a predefined test). Above 800 p.e. the width difference of both LSTS-01 samples is at most {max(map(abs, above)):.1f} % per bin.",
        f"- Cause of the width excess not investigated. The point-source PSF D80 differs by at most {d80:.1f} % ([optics page](optics.md)).",
        "- The 3–10 TeV sample in the figure has no limit on image parameters.",
        f"- Sensitivity test (obdeect photo-electrons × {size} after the simulation): {injections(runs, hillas)}. It tests the size limit only; no error in width or length is introduced.",
        "",
        "Off-axis images (diffuse γ, LSTN-01) in bins of 0.5 deg. No per-bin limit was set before the run;",
        "the green band is the limit of the whole-sample mean.",
        "",
        image(
            "showers-offaxis.png",
            "Image size and width against distance from the camera centre",
        ),
        "",
        "## Photo-electrons and arrival times",
        "",
        "Gamma showers, 100 to 3000 GeV at 20° and 300 to 5000 GeV at 60°.",
        "",
        *table(
            [
                "Sample",
                "Telescope events",
                "Photo-electrons (± 1 %)",
                "Mean arrival time (± 0.1 ns)",
                "Image χ²/pixel (limit 2)",
                "Reference self-test",
            ],
            prows,
        ),
        "",
        "The 7.0.0 and 8.0.0 rows give identical numbers. It has not been checked that the two versions differ in the optics.",
        "",
        "## Trigger and multiplicity, four LSTs",
        "",
        f"Set-up: {num(runs, array, 'camera_events_thrown'):.0f} showers, 30 to 1000 GeV, LSTN-01 to 04, sim_telarray trigger in both branches.",
        "",
        image(
            "showers-array-trigger.png",
            "Trigger probability against energy and impact distance",
        ),
        "",
        f"Telescope triggers: {num(runs, array, 'telescope_triggers_reference'):.0f} (sim_telarray), {num(runs, array, 'telescope_triggers_candidate'):.0f} (obdeect). Fraction with two or more telescopes: {diff(runs, array, 'multiplicity_2plus_diff', scale=1, unit='', digits=4)}.",
        f"Outcome: {runs.outcome(array)}. Reference self-test: {self_test(runs, array)}. Sensitivity test (10 % of triggers removed): {injection(runs, array, '--inject-loss')[1]}.",
        "",
        "## Chains with the obdeect atmosphere",
        "",
        "LSTN-01, model 7.0.0, γ 100 to 3000 GeV.",
        "",
        *table(
            [
                "Set-up",
                "Camera events sim / obdeect",
                "Photo-electrons (± 1 %)",
                "Trigger probability (± 0.02)",
                "Reference self-test",
            ],
            arows,
        ),
        "",
        f"The atmosphere alone, replaced inside sim_telarray (all telescope events: {num(runs, sub, 'matched_event_telescope_samples'):.0f}): photo-electrons {num(runs, sub, 'photoelectron_relative_bias') * 100:+.2f} %, {runs.outcome(sub)}.",
        "",
        "## Muon rings",
        "",
        f"Camera: {num(runs, camera_mu, 'rings_compared'):.0f} arcs of CORSIKA muons (LSTN-01). Dish: obdeect muon source against the analytic Cherenkov yield.",
        "",
        image("showers-muon.png", "Muon ring intensity per arc"),
        "",
        f"- Camera: obdeect has fewer photo-electrons in {sum(a['value'] < 0 for a in sectors)} of {len(sectors)} sectors. Ring width {diff(runs, camera_mu, 'ring_width_rel')}. Cause not investigated. Reference self-test: {self_test(runs, camera_mu)}.",
        f"- Dish: largest deviation from the analytic value {diff(runs, aperture, 'ring_arc_analytic_rel_worst')}.",
        "",
        "## Saturation and response to changed conditions",
        "",
        *table(
            ["Test", "Result", "Outcome", "Reference self-test"],
            [
                [
                    "3–10 TeV γ within 100 m: fraction of low-gain pixels, obdeect − sim",
                    f"{num(runs, sat, 'lg_fraction_diff'):+.5f}",
                    word(entry(runs, sat, "lg_fraction_diff")),
                    self_test(runs, sat),
                ],
                [
                    "Same sample: charge of saturated pixels",
                    f"{num(runs, sat, 'saturated_charge_rel') * 100:+.3f} %",
                    word(entry(runs, sat, "saturated_charge_rel")),
                    self_test(runs, sat),
                ],
                [
                    "Change of the photo-electron difference between two atmospheres (± 0.2 %)",
                    f"{num(runs, atm, 'differential_value') * 100:+.2f} %",
                    word(entry(runs, atm, "differential_value")),
                    self_test(runs, atm),
                ],
                [
                    "Change of the photo-electron difference between azimuth 0° and 180° (± 1 %)",
                    f"{num(runs, azi, 'differential_value') * 100:+.2f} %",
                    word(entry(runs, azi, "differential_value")),
                    self_test(runs, azi),
                ],
            ],
        ),
        "",
    ]
    cids = (
        hillas + [sat] + [c for _, c in chain] + [c for _, c in with_atm]
        + [sub, atm, azi, array, camera_mu, aperture]
    )  # fmt: skip
    lines += sources(
        page,
        runs,
        cids,
        [
            "shower_camera",
            "shower_chain_params",
            "chain_optics",
            "shower_array_trigger",
            "shower_muon_ring",
            "shower_differential",
            "simtools_chain",
        ],
    )
    write_page(page, lines)
    return cids


# ========================================================================== driver


def build(runs, out):
    pages = []
    for title, name, function in (
        ("LST optics", "optics", optics_page),
        ("LST camera", "camera", camera_page),
        ("LST trigger", "trigger", trigger_page),
        ("LST showers", "showers", showers_page),
    ):
        cids = function(runs, out)
        pages.append((title, f"lst/{name}.md", status_line(runs, cids)))
    return pages
