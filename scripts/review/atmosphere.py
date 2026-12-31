"""Atmosphere, site and night-sky review pages (reports/atmosphere/)."""

import functools
import json
import re
import sys

import matplotlib.pyplot as plt
import numpy as np

from review.common import (
    BAND,
    INK,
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
from obdeect_validation.adapters.site_atmosphere import PATAT_UNCERTAINTY_MAG
from obdeect_validation.runner import ConfigError, load_case_file

# ------------------------------------------------ helpers, also used by calibration.py


@functools.cache
def definitions():
    """{test identifier: (definition file relative to the repository, definition)}."""
    found = {}
    for path in sorted((REPO / "cases").rglob("*.json")):
        try:
            cases = load_case_file(path)
        except ConfigError, KeyError, TypeError:
            continue
        for case in cases:
            found.setdefault(case["id"], (path.relative_to(REPO), case))
    return found


def measure(runs, cid, name):
    """One entry of the evaluated quantities of a test ({} if the run has none)."""
    for entry in runs.result(cid).get("metrics", []):
        if entry["metric"] == name:
            return entry
    return {}


def val(runs, cid, name):
    value = measure(runs, cid, name).get("actual")
    return np.nan if value is None else float(value)


def stderr(runs, cid, name):
    value = measure(runs, cid, name).get("se")
    return np.nan if value is None else float(value)


def worst(runs, cid, pattern):
    """Largest absolute value of all quantities of a test matching a regular expression."""
    values = [
        abs(float(m["actual"]))
        for m in runs.result(cid).get("metrics", [])
        if re.search(pattern, m["metric"]) and m.get("actual") is not None
    ]
    return max(values) if values else np.nan


def num(x, fmt=".2g", factor=1.0, unit=""):
    if x is None or not np.isfinite(x):
        return "not available"
    return f"{x * factor:{fmt}}{unit}"


def pm(x, se, fmt=".2f", factor=100.0, unit=" %"):
    if not np.isfinite(x):
        return "not available"
    text = f"{x * factor:+{fmt}}"
    if np.isfinite(se):
        text += f" ± {se * factor:{fmt}}"
    return text + unit


def outcomes(runs, *cids):
    """Outcome of one test, or counts for a group of tests."""
    words = [runs.outcome(c) for c in cids]
    if len(set(words)) == 1:
        return (
            words[0]
            if len(words) == 1
            else f"{words[0]} ({len(words)} of {len(words)})"
        )
    return ", ".join(f"{w} ({words.count(w)})" for w in dict.fromkeys(words))


def definition_links(page, cids):
    """Links to the definition files, labelled with the test identifiers."""
    out = []
    for cid in cids:
        if cid in definitions():
            out.append(link(page, definitions()[cid][0], cid))
        else:
            out.append(cid)
    return ", ".join(out)


def summary(page, runs, rows):
    """Summary table of rows (test, reference, result, [identifiers])."""
    body = [
        (name, ref, result, outcomes(runs, *cids), definition_links(page, cids))
        for name, ref, result, cids in rows
    ]
    return table(["Test", "Reference", "Result", "Outcome", "Test definition"], body)


def _variant(cid, name):
    """'none', 'arithmetic' (only the computed number is altered) or 'physical'."""
    entry = definitions().get(cid, (None, {}))[1].get("variants", {}).get(name)
    if not entry:
        return "none"
    if "--inject-metric" in json.dumps(entry.get("append_argv", {})):
        return "arithmetic"
    return "physical"


def _second_seed(cid):
    """Whether the self-test variant puts a second sim_telarray sample in place of obdeect."""
    entry = definitions().get(cid, (None, {}))[1].get("variants", {}).get("null", {})
    return "--null-reference" in json.dumps(entry.get("append_argv", {}))


def reliability(runs, cids):
    """Statement on reference self-tests and sensitivity tests of the tests of a page."""
    detected, missed, self_ok, self_bad = [], [], [], []
    trivial, plain = [], 0
    for cid in cids:
        kind = _variant(cid, "injection")
        if kind == "physical" and runs.result(cid).get("status") == "FAIL":
            trivial.append(cid)
        elif kind == "physical" and runs.result(cid, "injection"):
            target = (
                detected
                if runs.result(cid, "injection")["status"] == "PASS"
                else missed
            )
            target.append(cid)
        else:
            plain += 1
        if _second_seed(cid) and runs.result(cid, "null"):
            status = runs.result(cid, "null")["status"]
            (self_ok if status == "PASS" else self_bad).append((cid, status))
    lines = ["## Reliability of the tests", ""]

    def names(items):
        return ", ".join(f"`{i}`" for i in items)

    if detected:
        lines.append(
            f"- A deliberate error in the simulated data was detected in {len(detected)} "
            f"test{'s' if len(detected) > 1 else ''}: "
            f"{names(detected)}."
        )
    if trivial:
        lines.append(
            "- A deliberate error says nothing where the test already differs without it: "
            f"{names(trivial)}."
        )
    if missed:
        lines.append(
            f"- The deliberate error was **not** detected in: {names(missed)}."
        )
    lines.append(
        f"- For {plain} of {len(cids)} tests no sensitivity test of the physics exists: either none "
        "is defined, or only the computed result was altered, which checks the comparison "
        "arithmetic and not the ability to see a simulation error."
    )
    if self_ok:
        lines.append(
            "- Reference self-test (sim_telarray with a second seed in place of obdeect) passed: "
            f"{names(c for c, _ in self_ok)}."
        )
    if self_bad:
        lines.append(
            "- Reference self-test not passed: "
            + ", ".join(f"`{c}` ({OUTCOME.get(s, s)})" for c, s in self_bad)
            + "."
        )
    if not self_ok and not self_bad:
        lines.append("- No test of this page has a sim_telarray self-comparison.")
    return lines + [""]


def source_lines(runs):
    paths = ", ".join(f"`{p}`" for p in runs.paths)
    return [
        "## Source files",
        "",
        (
            "Test definitions are linked in the summary table. Numbers and figures are read from the run "
            f"directories {paths} (per test: `summary.json` with limits, "
            "`<identifier>/details.json` and work files). Page generator: "
            "`scripts/review/` and `scripts/review_reports.py`."
        ),
    ]


def status_line(runs, cids):
    words = [runs.outcome(c) for c in cids]
    order = [*OUTCOME.values(), "not run"]
    return f"{len(cids)} tests: " + ", ".join(
        f"{words.count(w)} {w.strip('*')}" for w in order if w in words
    )


def panels(n_rows, n_cols, size):
    fig, axes = plt.subplots(
        n_rows, n_cols, figsize=size, squeeze=False, layout="constrained"
    )
    return fig, axes


def legend_above(axis, ncols=3, **kwargs):
    axis.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.0),
        ncols=ncols,
        borderaxespad=0.2,
        fontsize=8,
        **kwargs,
    )


def dot_panel(axis, labels, series, limit, ylabel, offset=0.18):
    """Values with errors per category; series = [(name, values, errors, colour, marker)]."""
    x = np.arange(len(labels))
    shifts = (np.arange(len(series)) - (len(series) - 1) / 2) * offset
    if limit is not None:
        axis.axhspan(-limit, limit, color=BAND, alpha=0.10, lw=0)
    axis.axhline(0, color=MODEL, lw=0.8)
    largest = 0.0
    for shift, (name, values, errors, color, marker) in zip(
        shifts, series, strict=True
    ):
        axis.errorbar(
            x + shift,
            values,
            yerr=errors,
            fmt=marker,
            color=color,
            ms=4.5,
            lw=1,
            label=name,
        )
        v = np.abs(np.nan_to_num(np.asarray(values, float)))
        v = v + (0 if errors is None else np.nan_to_num(np.asarray(errors, float)))
        largest = max(largest, float(np.max(v, initial=0)))
    span = max(1.15 * largest, 1.3 * (limit or 0)) or 1.0
    axis.set_ylim(-span, span)
    axis.set_xticks(x, labels)
    axis.set_xlim(-0.6, len(labels) - 0.4)
    axis.set_ylabel(ylabel)


def read_table(path):
    """Atmospheric table: wavelengths (nm), heights (km), optical depth [wavelength, height]."""
    heights, rows = None, []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            if "H1=" in line:
                heights = np.array(
                    [float(v) for v in line.split("H1=")[1].replace(",", " ").split()]
                )
        elif line.strip():
            rows.append([float(v) for v in line.split()])
    data = np.array([r[: len(heights) + 1] for r in rows])
    return data[:, 0], heights, data[:, 1:]


# ------------------------------------------------ atmosphere page


def _margin(runs, cid, name, factor=1.0, unit=""):
    """Half width of the accepted range of an interval comparison."""
    margin = (measure(runs, cid, name).get("equivalence") or {}).get("margin", np.nan)
    return num(margin, "g", factor, unit)


def _shift_limits(runs):
    """Lateral-shift limits of the high-zenith refraction test, per zenith range."""
    per = runs.json("propagation.refraction-high-zenith", "details").get(
        "per_zenith", {}
    )
    groups = {}
    for zenith, values in per.items():
        groups.setdefault(values["dx_gate_m"], []).append(f"{float(zenith):g}°")
    return ", ".join(
        f"{limit * 1e6:g} µm at {', '.join(z)}" for limit, z in groups.items()
    )


def _fig_table(runs, out):
    path = runs.dir("propagation.extinction-simtel-table")
    if path is None or not (path / "extinction-samples.json").is_file():
        return False
    samples = json.loads((path / "extinction-samples.json").read_text())["cases"]
    pick = lambda **kw: sorted(
        (s for s in samples if all(s[k] == v for k, v in kw.items())),
        key=lambda s: s["wavelength_nm"],
    )
    base = {
        "telescope_altitude_m": samples[0]["telescope_altitude_m"],
        "telescope_path_m": 0.0,
    }
    fig, axes = panels(1, 2, (7.4, 3.2))
    heights = sorted({s["emission_height_m"] for s in samples})
    zeniths = sorted({s["zenith_deg"] for s in samples})
    for color, height in zip(SERIES, heights, strict=False):
        sel = pick(zenith_deg=0.0, emission_height_m=height, **base)
        axes[0, 0].plot(
            [s["wavelength_nm"] for s in sel],
            [s["transmission"] for s in sel],
            "o-",
            color=color,
            ms=3,
            label=f"{height / 1000:g} km",
        )
    for color, zenith in zip(SERIES, zeniths, strict=False):
        sel = pick(zenith_deg=zenith, emission_height_m=12000.0, **base)
        axes[0, 1].plot(
            [s["wavelength_nm"] for s in sel],
            [s["transmission"] for s in sel],
            "o-",
            color=color,
            ms=3,
            label=f"{zenith:g}°",
        )
    for axis, title in zip(
        axes[0], ("emission height, zenith 0°", "zenith angle, 12 km"), strict=True
    ):
        axis.set_xlabel("Wavelength (nm)")
        axis.set_ylim(0, 1)
        legend_above(axis, title=title, title_fontsize=8)
    axes[0, 0].set_ylabel("Transmission to telescope")
    save(fig, out / "extinction.png")
    return True


def _fig_corsika(runs, out):
    path = runs.dir("propagation.atmosphere-corsika")
    if path is None or not (path / "samples.json").is_file():
        return False
    samples = json.loads((path / "samples.json").read_text())
    fig, axes = panels(1, 2, (7.4, 3.0))
    heights = sorted({s["height_m"] for s in samples})
    for color, height in zip([*SERIES, INK], heights, strict=False):
        sel = [s for s in samples if s["height_m"] == height]
        z = [s["zenith_deg"] for s in sel]
        axes[0, 0].plot(
            z,
            [1000 * (s["candidate_dx_m"] - s["corsika_dx_m"]) for s in sel],
            "o-",
            color=color,
            ms=3,
            label=f"{height / 1000:g} km",
        )
        axes[0, 1].plot(
            z,
            [1000 * (s["candidate_dt_ns"] - s["corsika_dt_ns"]) for s in sel],
            "o-",
            color=color,
            ms=3,
        )
    for axis, name, label in (
        (axes[0, 0], "max_displacement_absolute_error_m", "Δ lateral shift (mm)"),
        (axes[0, 1], "max_travel_time_absolute_error_ns", "Δ travel time (ps)"),
    ):
        limit = measure(runs, "propagation.atmosphere-corsika", name).get("atol")
        if limit:
            axis.axhspan(-1000 * limit, 1000 * limit, color=BAND, alpha=0.10, lw=0)
        axis.set_xlabel("Zenith angle (deg)")
        axis.set_ylabel(label)
    legend_above(axes[0, 0], ncols=4, title="emission height", title_fontsize=8)
    save(fig, out / "refraction_corsika.png")
    return True


def _fig_high_zenith(runs, out):
    cid = "propagation.refraction-high-zenith"
    details = runs.json(cid, "details")
    if "per_zenith" not in details:
        return False
    per = details["per_zenith"]
    z = [float(k) for k in per]
    fig, axes = panels(1, 2, (7.4, 3.2))
    for axis, quantity, gate, unit, label in (
        (axes[0, 0], "dx_error", "dx_gate_m", "m", "Max. lateral shift error (m)"),
        (axes[0, 1], "t_error", "t_gate_ns", "ns", "Max. arrival time error (ns)"),
    ):
        own = f"max_abs_{quantity}_{unit}"
        axis.semilogy(
            z, [v[own] for v in per.values()], "s-", color=OBD, label="obdeect"
        )
        axis.semilogy(
            z,
            [v["max_corsika_abs_" + quantity + "_" + unit] for v in per.values()],
            "^-",
            color=SERIES[2],
            label="CORSIKA",
        )
        axis.step(
            z,
            [v[gate] for v in per.values()],
            where="mid",
            color=MODEL,
            ls="--",
            lw=1,
            label="limit for obdeect",
        )
        axis.set_xlabel("Zenith angle (deg)")
        axis.set_ylabel(label)
    legend_above(axes[0, 0])
    save(fig, out / "refraction_high_zenith.png")
    return True


def _fig_curved(runs, out):
    details = runs.json("propagation.curvature-chapman", "details")
    ray = runs.json("propagation.refraction-curved-ray", "details")
    if "samples" not in details or "samples" not in ray:
        return False
    fig, axes = panels(2, 2, (7.4, 5.2))
    samples = details["samples"]
    heights = sorted({s["emission_m"] for s in samples})
    for color, height in zip((SIM, OBD, SERIES[2]), heights, strict=False):
        sel = [s for s in samples if s["emission_m"] == height]
        z = [s["zenith_deg"] for s in sel]
        axes[0, 0].semilogy(
            z,
            [s["transmission_curved"] for s in sel],
            "o-",
            color=color,
            ms=3,
            label=f"{height / 1000:g} km",
        )
        flat = [s for s in sel if s["transmission_plane"] > 1e-13]
        axes[0, 0].semilogy(
            [s["zenith_deg"] for s in flat],
            [s["transmission_plane"] for s in flat],
            ":",
            color=color,
        )
        axes[1, 0].plot(
            z,
            [
                1e6 * (s["transmission_curved"] / s["transmission_reference_table"] - 1)
                for s in sel
            ],
            "o",
            color=color,
            ms=3,
        )
    axes[0, 0].set_ylim(1e-13, 2)
    axes[0, 0].set_ylabel("Transmission")
    axes[1, 0].set_ylabel("obdeect / integral − 1 (10⁻⁶)")
    legend_above(axes[0, 0], title="curved (dotted: plane)", title_fontsize=8)
    theta = [s["zenith_deg"] for s in ray["samples"]]
    for axis, value, tol, label in (
        (axes[0, 1], "dx_m", "tol_x_m", "|Δ lateral shift| (m)"),
        (axes[1, 1], "dt_ns", "tol_t_ns", "|Δ arrival time| (ns)"),
    ):
        shown = [
            (t, abs(s[value]))
            for t, s in zip(theta, ray["samples"], strict=True)
            if s[value]
        ]
        axis.semilogy(
            *zip(*shown, strict=True),
            "o",
            color=OBD,
            ms=3,
            label="obdeect − ray tracer",
        )
        axis.semilogy(
            theta,
            [s[tol] for s in ray["samples"]],
            "_",
            color=MODEL,
            ms=9,
            label="limit",
        )
        axis.set_ylabel(label)
    legend_above(axes[0, 1], ncols=2)
    for axis in axes[1]:
        axis.set_xlabel("Zenith angle (deg)")
    save(fig, out / "curved.png")
    return True


SEASONS = "site.atmosphere.season-profiles"


def _fig_seasons(runs, out):
    work = runs.dir(SEASONS)
    if work is None:
        return False
    tables = {
        p.parent.name: read_table(p) for p in sorted(work.glob("*/molecular.dat"))
    }
    if "north-winter" not in tables:
        return False
    wave, heights, ref = tables["north-winter"]
    top = int(np.argmin(np.abs(heights - 10.0)))
    fig, axes = panels(1, 2, (7.4, 3.3))
    others = [n for n in tables if n != "north-winter"]
    keep = (wave >= 300) & (wave <= 600)
    for color, name in zip(SERIES, others, strict=False):
        _, _, tau = tables[name]
        axes[0, 0].plot(
            wave[keep],
            100 * (np.exp(-(tau[keep, top] - ref[keep, top])) - 1),
            color=color,
            label=name.replace("-", " "),
        )
    axes[0, 0].set_xlabel("Wavelength (nm)")
    axes[0, 0].set_ylabel("Transmission from 10 km,\nrelative to North winter (%)")
    legend_above(axes[0, 0], ncols=2)
    keys = (
        ("season_north_summer_over_winter", "North\nsummer"),
        ("season_north_intermediate_over_winter", "North\nintermediate"),
        ("season_south_summer_over_winter", "South\nsummer"),
    )
    dot_panel(
        axes[0, 1],
        [k[1] for k in keys],
        [
            (
                "",
                [100 * val(runs, SEASONS, k) for k, _ in keys],
                [164.5 * stderr(runs, SEASONS, k) for k, _ in keys],
                INK,
                "o",
            )
        ],
        100
        * (measure(runs, SEASONS, keys[0][0]).get("equivalence") or {}).get(
            "margin", 0
        ),
        "obdeect − sim_telarray,\np.e. response to the profile (%)",
    )
    axes[0, 1].set_title("90 % interval and accepted range", fontsize=8)
    save(fig, out / "seasons.png")
    return True


def _fig_layers(runs, out):
    pairs = (
        (
            "site.atmosphere.layer-5km",
            "pair/table-b-layer.dat",
            "pair/table-a-base.dat",
            "grey layer at 5 km",
        ),
        (
            "site.atmosphere.aerosol-pair",
            "pair/table-b-aerosol-volcanic.dat",
            "pair/table-a-reference.dat",
            "aerosol and volcanic",
        ),
    )
    fig, axes = panels(1, 2, (7.4, 3.0))
    drawn = False
    for color, (cid, b, a, label) in zip((SIM, OBD), pairs, strict=True):
        work = runs.dir(cid)
        if work is None or not (work / b).is_file():
            continue
        wave, heights, tb = read_table(work / b)
        _, _, ta = read_table(work / a)
        diff = tb - ta
        w = int(np.argmin(np.abs(wave - 400)))
        axes[0, 0].plot(heights, diff[w], "o-", color=color, ms=2.5, label=label)
        axes[0, 1].plot(wave, diff[:, -1], color=color, label=label)
        drawn = True
    if not drawn:
        plt.close(fig)
        return False
    axes[0, 0].set_xlim(2, 20)
    axes[0, 0].set_xlabel("Emission height (km a.s.l.), 400 nm")
    axes[0, 1].set_xlabel("Wavelength (nm), top of table")
    axes[0, 1].set_xlim(280, 700)
    axes[0, 0].set_ylabel("Added optical depth")
    legend_above(axes[0, 0], ncols=2)
    save(fig, out / "aerosols.png")
    return True


def _fig_patat(runs, out):
    rows = runs.json("site.atmosphere.patat-south", "details").get("rows")
    if not rows:
        return False
    wave = [r["wavelength_nm"] for r in rows]
    fig, axes = panels(1, 2, (7.4, 2.9))
    axes[0, 0].plot(
        wave,
        [r["model_mag"] for r in rows],
        "o-",
        color=SIM,
        label="model 8.0.0 table (both tools)",
    )
    axes[0, 0].plot(
        wave,
        [r["patat_mag_at_2150m"] for r in rows],
        "D--",
        color=INK,
        label="Patat et al. 2011, 2150 m",
    )
    axes[0, 0].set_ylabel("Extinction (mag / airmass)")
    legend_above(axes[0, 0], ncols=1)
    axes[0, 1].axhspan(
        -PATAT_UNCERTAINTY_MAG, PATAT_UNCERTAINTY_MAG, color=BAND, alpha=0.10, lw=0
    )
    axes[0, 1].axhline(0, color=MODEL, lw=0.8)
    axes[0, 1].plot(wave, [r["difference_mag"] for r in rows], "o", color=INK)
    axes[0, 1].set_ylim(-0.1, 0.1)
    axes[0, 1].set_ylabel("Model − measurement (mag)")
    for axis in axes[0]:
        axis.set_xlabel("Wavelength (nm)")
    save(fig, out / "patat.png")
    return True


def _fig_geopotential(runs, out):
    cid = "site.atmosphere.geopotential-heights"
    details = runs.json(cid, "details")
    if "North" not in details:
        return False
    fig, axes = panels(1, 1, (5.0, 2.8))
    for color, site in zip((SIM, OBD), ("North", "South"), strict=True):
        data = details[site]["closed_form_minus_egm2008_m"]
        axes[0, 0].plot(
            [float(h) / 1000 for h in data],
            list(data.values()),
            "o-",
            color=color,
            label=site,
        )
    axes[0, 0].axhspan(-5, 5, color=BAND, alpha=0.10, lw=0)
    axes[0, 0].set_xlabel("Geometric height (km)")
    axes[0, 0].set_ylabel("Closed form − EGM2008 (m)")
    legend_above(axes[0, 0])
    save(fig, out / "geopotential.png")
    return True


def _atmosphere(runs, out):
    page = out / "atmosphere" / "atmosphere.md"
    fig = out / "atmosphere" / "figures"
    p = "propagation."
    s = "site.atmosphere."
    diff = "lst.shw.differential-atmosphere-lstn01-8.0.0"
    plain = lambda cid, pattern, fmt=".1e", unit="": num(
        worst(runs, cid, pattern), fmt, unit=unit
    )
    rows = [
        (
            "Extinction, constant optical depth (ATM-01)",
            "analytic",
            "max. transmission error " + plain(p + "extinction-analytic", "max_"),
            [p + "extinction-analytic"],
        ),
        (
            "Extinction from the sim_telarray table, thinning (ATM-02)",
            "sim_telarray table",
            "max. transmission error "
            + plain(p + "extinction-simtel-table", "weighted_table")
            + "; thinned count "
            + num(
                val(
                    runs, p + "extinction-simtel-table", "thinning_count_residual_sigma"
                ),
                ".1f",
                unit=" σ",
            ),
            [p + "extinction-simtel-table"],
        ),
        (
            "Telescope and illuminator heights (ATM-05, 16)",
            "independent interpolation",
            "max. transmission error "
            + plain(s + "platform-heights", "transmission_absolute"),
            [s + "platform-heights"],
        ),
        (
            "Photon loss accounting by reason (ATM-09)",
            "analytic",
            "max. count imbalance "
            + plain(p + "loss-accounting", "_error$|unaccounted|missing", "g"),
            [p + "loss-accounting"],
        ),
        (
            "simtools synthetic atmosphere tables (ATM-10)",
            "analytic",
            "needed simtools program not in the software image",
            [p + "simtools-synthetic-atmosphere"],
        ),
        (
            "Refraction, lateral shift and time (ATM-03)",
            "CORSIKA code",
            num(
                val(
                    runs, p + "atmosphere-corsika", "max_displacement_absolute_error_m"
                ),
                ".2f",
                1000,
                " mm",
            )
            + ", "
            + num(
                val(
                    runs, p + "atmosphere-corsika", "max_travel_time_absolute_error_ns"
                ),
                ".1f",
                1000,
                " ps",
            ),
            [p + "atmosphere-corsika"],
        ),
        (
            "Refraction, flat atmosphere, 60–87°",
            "numerical ray equation",
            "max. shift error "
            + plain(p + "refraction-high-zenith", "dx_error", unit=" m")
            + " (limit "
            + _shift_limits(runs)
            + ")",
            [p + "refraction-high-zenith"],
        ),
        (
            "Refraction, spherical shells, dispersion (ATM-04)",
            "independent ray tracer",
            "largest error / limit: "
            + plain(p + "refraction-curved-ray", "normalised|^plane_limit_max", ".2f"),
            [p + "refraction-curved-ray"],
        ),
        (
            "Curved-atmosphere slant depth (ATM-04)",
            "integral and Chapman function",
            "transmission vs integral "
            + num(
                val(
                    runs,
                    p + "curvature-chapman",
                    "max_transmission_relative_error_vs_reference",
                )
            ),
            [p + "curvature-chapman"],
        ),
        (
            "Curved geometry: emission height, position, time",
            "analytic",
            num(
                val(runs, p + "curvature-geometry", "max_position_error_m"),
                ".2g",
                1000,
                " mm",
            )
            + ", "
            + num(
                val(runs, p + "curvature-geometry", "max_time_error_ns"),
                ".2g",
                1000,
                " ps",
            ),
            [p + "curvature-geometry"],
        ),
        (
            "CORSIKA CURVED photons: transmission at 65°, 75°",
            "curved-atmosphere expectation",
            "largest difference "
            + pm(
                val(
                    runs,
                    p + "curvature-corsika-extinction",
                    "curved_transmission_worst",
                ),
                stderr(
                    runs,
                    p + "curvature-corsika-extinction",
                    "curved_transmission_worst",
                ),
                ".4f",
                1.0,
                "",
            )
            + " (limit "
            + _margin(
                runs, p + "curvature-corsika-extinction", "curved_transmission_worst"
            )
            + ")",
            [p + "curvature-corsika-extinction"],
        ),
        (
            "CORSIKA CURVED: directions, headers, tables",
            "CORSIKA output",
            "mean zenith error "
            + num(
                val(
                    runs, p + "curvature-corsika-geometry", "mean_zenith_error_max_deg"
                ),
                ".3f",
                unit="°",
            ),
            [p + "curvature-corsika-geometry", p + "curvature-corsika-tables"],
        ),
        (
            "Rejection of inconsistent curvature settings",
            "specified behaviour",
            "unexpected outcomes: "
            + plain(p + "curvature-input-guards", "unexpected", "g"),
            [p + "curvature-input-guards"],
        ),
        (
            "Spherical telescope volume: extinction and geometry",
            "analytic, independent",
            "max. transmission error " + plain(p + "sphere-extinction", "rel"),
            [p + "sphere-extinction", p + "sphere-geometry"],
        ),
        (
            "Upward light: extinction, geometry, refraction",
            "analytic, independent",
            "max. transmission error " + plain(p + "upward-extinction", "abs_error"),
            [p + "upward-extinction", p + "upward-geometry", p + "upward-refraction"],
        ),
        (
            "CORSIKA shower to sky frame and scattering",
            "CORSIKA file",
            "drop-rule mismatches: "
            + num(
                val(runs, p + "corsika-to-sky-scattering", "to_sky_drop_rule_mismatch"),
                "g",
            ),
            [p + "corsika-to-sky-scattering"],
        ),
        (
            "Seasonal molecular profiles, North (ATM-06)",
            "sim_telarray",
            "p.e. response "
            + pm(
                val(runs, s + "season-north", "season_north_summer_over_winter"),
                stderr(runs, s + "season-north", "season_north_summer_over_winter"),
            )
            + " (limit "
            + _margin(
                runs, s + "season-north", "season_north_summer_over_winter", 100, " %"
            )
            + ")",
            [s + "season-north"],
        ),
        (
            "Five seasonal profiles (ATM-12), limit 0.2 %",
            "sim_telarray",
            "largest p.e. response difference "
            + num(worst(runs, SEASONS, "_over_winter$"), ".2f", 100, " %"),
            [SEASONS],
        ),
        (
            "Aerosol layer at 5 km, optical depth 0.3 (ATM-07)",
            "analytic",
            "table identities only; no photon or p.e. comparison",
            [s + "layer-5km"],
        ),
        (
            "Aerosol power law and volcanic episode (ATM-14)",
            "none",
            "added optical depth "
            + num(val(runs, s + "aerosol-pair", "added_tau_min"), ".3f")
            + "–"
            + num(val(runs, s + "aerosol-pair", "added_tau_max"), ".3f"),
            [s + "aerosol-pair"],
        ),
        (
            "Response of LST p.e. to that aerosol change",
            "sim_telarray",
            "bias change "
            + pm(
                val(runs, diff, "differential_value"),
                stderr(runs, diff, "differential_value"),
            )
            + " (limit "
            + _margin(runs, diff, "differential_value", 100, " %")
            + ")",
            [diff],
        ),
        (
            "South extinction vs Paranal measurement (ATM-13)",
            "measurement",
            "model higher by up to "
            + num(
                val(runs, s + "patat-south", "max_abs_difference_mag"),
                ".3f",
                unit=" mag",
            ),
            [s + "patat-south"],
        ),
        (
            "Geometric to geopotential height (ATM-15), limit 5 m",
            "EGM2008 integration",
            "max. difference "
            + num(
                worst(runs, s + "geopotential-heights", "closed_form"), ".2f", unit=" m"
            ),
            [s + "geopotential-heights"],
        ),
    ]
    cids = [c for r in rows for c in r[3]]
    lines = [
        "# Atmosphere",
        "",
        (
            "Scope: extinction, refraction, curved atmosphere and atmospheric profiles used by obdeect "
            "for OBS-North (La Palma) and OBS-South (Paranal). Simulation models 8.0.0 unless a test "
            "definition states another input. CORSIKA shower development is an input, not tested."
        ),
        "",
        "## Summary",
        "",
        *summary(page, runs, rows),
        "",
    ]
    lines += [
        "## Extinction",
        "",
        (
            "obdeect applies the transmission table of sim_telarray to each photon: "
            f"{runs.json(p + 'extinction-simtel-table').get('wavelength_count', np.nan):g} wavelengths, "
            f"{runs.json(p + 'extinction-simtel-table').get('height_count', np.nan):g} emission heights, "
            f"{runs.json(p + 'extinction-simtel-table').get('zenith_count', np.nan):g} zenith angles."
        ),
        "",
    ]
    if _fig_table(runs, fig):
        lines += [
            "![Transmission](figures/extinction.png)",
            "",
            (
                "The figure shows the expected table values at the tested points. The run stores "
                "only the largest obdeect − table difference (summary table), not each point."
            ),
            "",
        ]
    lines += ["## Refraction and travel time", ""]
    if _fig_corsika(runs, fig):
        lines += [
            "![obdeect − CORSIKA](figures/refraction_corsika.png)",
            "",
            (
                f"obdeect − CORSIKA refraction code for {val(runs, p + 'atmosphere-corsika', 'bent_count'):g} "
                "rays. Shaded: accepted range (1 mm, 3 ps)."
            ),
            "",
        ]
    if _fig_high_zenith(runs, fig):
        cid = p + "refraction-high-zenith"
        z87 = runs.json(cid, "details")["per_zenith"].get("87.0", {})
        failed = [
            m["metric"].rsplit("_z", 1)[1]
            for m in runs.result(cid).get("metrics", [])
            if m["status"] == "FAIL"
        ]
        lines += [
            "![Errors at high zenith](figures/refraction_high_zenith.png)",
            "",
            (
                f"Flat atmosphere against a numerical solution of the ray equation. Lateral-shift limit "
                f"exceeded at zenith {', '.join(failed) or 'none'} (deg); time limits are met. "
                f"At 87° the obdeect shift error is {num(z87.get('max_abs_dx_error_m'), '.1e', unit=' m')}, "
                f"that of CORSIKA {num(z87.get('max_corsika_abs_dx_error_m'), '.2g', unit=' m')}. "
                f"Shift limits: {_shift_limits(runs)}."
            ),
            "",
        ]
    lines += ["## Curved atmosphere", ""]
    if _fig_curved(runs, fig):
        cid = p + "curvature-corsika-extinction"
        rows65 = runs.json(cid, "details").get("showers", [])
        text = "; ".join(
            f"{r['zenith_deg']}°: observed {r['observed_transmission']:.4f}, expected "
            f"{r['curved_expectation']:.4f}, plane-parallel {r['plane_expectation']:.4f}"
            for r in rows65
        )
        lines += [
            "![Curved atmosphere](figures/curved.png)",
            "",
            (
                "Left: obdeect curved-mode transmission of a synthetic exponential atmosphere (8 km "
                "scale height) and its difference to the integral of the same table. Right: spherical "
                "refraction against an independent ray tracer."
            ),
            "",
            (
                f"Transmission of CORSIKA CURVED showers: {text}. Limit on obdeect − expected: "
                f"{_margin(runs, cid, 'curved_transmission_worst')}. Outcome: {runs.outcome(cid)}."
            ),
            "",
        ]
    showers = runs.json(SEASONS).get("season_north_summer_over_winter_showers", np.nan)
    lines += [
        "## Seasonal molecular profiles",
        "",
        (
            f"{num(showers, 'g')} North CORSIKA showers, reused with five ECMWF profiles (Rayleigh "
            "only) for both sites. Compared quantity: change of p.e. with the profile in obdeect "
            "minus the same change in sim_telarray."
        ),
        "",
    ]
    if _fig_seasons(runs, fig):
        lines += [
            "![Seasonal profiles](figures/seasons.png)",
            "",
            (
                f"Five-profile test (limit 0.2 %): {runs.outcome(SEASONS)}; summer/winter test "
                f"(limit 1 %): {runs.outcome(s + 'season-north')}. Ozone and aerosol components "
                "of the seasonal profiles are not tested."
            ),
            "",
        ]
    lines += ["## Aerosol and cloud layers", ""]
    if _fig_layers(runs, fig):
        lines += [
            "![Added optical depth](figures/aerosols.png)",
            "",
            (
                "Synthetic tables. The layer test checks the table difference only. The response test "
                "applies the aerosol and volcanic table to LST gamma showers; its record states that "
                "the obdeect atmosphere stage is not exercised "
                f"(`obdeect_atmosphere_exercised = "
                f"{runs.json(diff, 'details').get('obdeect_atmosphere_exercised')}`). "
                "No test of a cloud layer compares photons or p.e. between the tools."
            ),
            "",
        ]
    lines += ["## Model inputs against measurement and standard", ""]
    if _fig_patat(runs, fig):
        lines += [
            "![South extinction](figures/patat.png)",
            "",
            (
                "Both tools read this table: the difference concerns the model, not obdeect. "
                f"Shaded: ±{PATAT_UNCERTAINTY_MAG:g} mag, the quoted measurement uncertainty. "
                f"Wavelengths inside it: "
                f"{num(val(runs, s + 'patat-south', 'within_patat_uncertainty_count'), 'g')} of "
                f"{len(runs.json(s + 'patat-south', 'details').get('rows', []))}. "
                "Cause not investigated."
            ),
            "",
        ]
    if _fig_geopotential(runs, fig):
        lines += [
            "![Geopotential height](figures/geopotential.png)",
            "",
            (
                "Height conversion used in atmospheric profile generation, a model input. The "
                "test compares the two conversion methods only; neither obdeect nor "
                "sim_telarray is run. Shaded: ±5 m."
            ),
            "",
        ]
    lines += reliability(runs, cids) + source_lines(runs)
    write_page(page, lines)
    return ("Atmosphere", "atmosphere/atmosphere.md", status_line(runs, cids))


# ------------------------------------------------ night-sky page

TELESCOPES = (
    ("lstn01", "LST"),
    ("mstn02", "MST NectarCam"),
    ("msts02", "MST FlashCam"),
    ("ssts01", "SST"),
)


def _fig_rates(runs, out):
    fig, axes = panels(1, 2, (7.4, 3.3))
    zeniths = (20, 40, 60)
    series = []
    for (key, label), color, marker in zip(TELESCOPES, SERIES[:4], "osD^", strict=True):
        cid = f"site.nsb.zenith-{key}"
        names = [f"nsb1_z{z}_rate_ratio_minus_one" for z in zeniths]
        series.append(
            (
                label,
                [100 * val(runs, cid, n) for n in names],
                [164.5 * stderr(runs, cid, n) for n in names],
                color,
                marker,
            )
        )
    dot_panel(
        axes[0, 0],
        [f"{z}°" for z in zeniths],
        series,
        1.0,
        "obdeect − sim_telarray (%)",
    )
    axes[0, 0].set_xlabel("Zenith angle, dark sky")
    legend_above(axes[0, 0], ncols=2)
    cid = "site.nsb.moon-levels-ssts01"
    pix = "site.nsb.pixel-rate-ssts01"
    points = [(pix, "nsb1_z20"), (cid, "nsb5_z20"), (cid, "nsb20_z20")]
    values = [_metric(runs, c, t) for c, t in points]
    errors = [164.5 * _metric(runs, c, t, "_se") for c, t in points]
    dot_panel(
        axes[0, 1],
        ["×1", "×5", "×20"],
        [("pedestal RMS", [100 * v for v in values], errors, SERIES[3], "^")],
        2.0,
        "obdeect − sim_telarray (%)",
    )
    axes[0, 1].set_xlabel("Night-sky level, SST, 20°")
    legend_above(axes[0, 1])
    save(fig, out / "nsb_rates.png")
    return True


def _metric(runs, cid, tag, suffix=""):
    """Pedestal RMS difference from metrics.json (not evaluated at the nominal level)."""
    value = runs.json(cid).get(f"{tag}_mean_rms_ratio_minus_one{suffix}")
    return np.nan if value is None else value


def _fig_spectra(runs, out):
    labels = [t[1].replace(" ", "\n") for t in TELESCOPES]
    fold = [
        100
        * val(
            runs, f"site.nsb.spectral-folding-{k}", "nsb_reference_relative_difference"
        )
        for k, _ in TELESCOPES
    ]
    moon = [
        100 * val(runs, f"site.nsb.dark-moon-{k}", "moon_over_dark_relative_difference")
        for k, _ in TELESCOPES
    ]
    fig, axes = panels(1, 2, (7.4, 3.0))
    dot_panel(
        axes[0, 0], labels, [("", fold, None, INK, "o")], 1.0, "simtools − testeff (%)"
    )
    axes[0, 0].set_title("Dark-sky pixel rate", fontsize=9)
    dot_panel(
        axes[0, 1], labels, [("", moon, None, INK, "o")], 1.0, "simtools − testeff (%)"
    )
    axes[0, 1].set_title("Moonlit / dark rate ratio", fontsize=9)
    for axis in axes[0]:
        axis.tick_params(axis="x", labelsize=8)
    save(fig, out / "nsb_spectra.png")
    return True


def _accidental(runs, cid):
    names = [(f"bias_worst_ratio_minus_1_x{f}", f) for f in (5, 20)]
    parts = " and ".join(
        f"{num(val(runs, cid, n), fmt, 100, ' %')} ± "
        f"{num(stderr(runs, cid, n), fmt, 100, ' %')} (×{f})"
        for (n, f), fmt in zip(names, (".0f", ".1f"), strict=True)
    )
    text = (
        "Accidental trigger rates at ×5 and ×20: largest relative difference "
        f"{parts} (standard errors), limit {_margin(runs, cid, names[0][0], 100, ' %')}."
    )
    if any(measure(runs, cid, n).get("status") == "UNDERPOWERED" for n, _ in names):
        text += (
            " The statistics do not suffice: no statement on the accidental trigger "
            "rate is possible."
        )
    return text


def _nsbls_times(runs):
    """Quantities of the generator comparison that differ from nsbls and carry no limit."""
    m = runs.json("sources.night-sky")
    if "time_mean_difference_ns" not in m:
        return "- Arrival times and impact parameters: not available."
    return (
        "- Impact parameters and arrival times differ between obdeect and `nsbls` "
        "(reported, no limit): mean arrival time difference "
        f"{m['time_mean_difference_ns']:.2f} ns, arrival time standard deviation "
        f"{m['time_native_sd_ns']:.2f} ns (obdeect) and {m['time_reference_sd_ns']:.2f} ns "
        "(`nsbls`). The obdeect distributions agree with the analytic expectation; those of "
        "`nsbls` do not. The test record attributes this to two geometry sampling errors in "
        "`nsbls` (listed in the run's `details.json`); they are not verified independently here."
    )


def _night_sky(runs, out):
    page = out / "atmosphere" / "night-sky.md"
    fig = out / "atmosphere" / "figures"
    keys = [k for k, _ in TELESCOPES]
    rates = [f"site.nsb.pixel-rate-{k}" for k in keys]
    zen = [f"site.nsb.zenith-{k}" for k in keys]
    fold = [f"site.nsb.spectral-folding-{k}" for k in keys]
    moon = [f"site.nsb.dark-moon-{k}" for k in keys]
    levels = "site.nsb.moon-levels-ssts01"
    preset = "site.nsb.source-preset-lstn01"
    formula = "site.nsb.autoscale-formula"
    dark = "site.nsb.dark-sky"
    big = lambda cids, pattern: num(
        max(worst(runs, c, pattern) for c in cids), ".2f", 100, " %"
    )
    rows = [
        (
            "Pixel p.e. rate from pedestal variance, 4 telescopes (NSB-01), limit 2 %",
            "sim_telarray",
            "largest difference " + big(rates, "rate_ratio_minus_one$"),
            rates,
        ),
        (
            "Pixel rate at 20°, 40°, 60° (NSB-09), limit 1 %",
            "sim_telarray",
            "largest difference " + big(zen, "rate_ratio_minus_one$"),
            zen,
        ),
        (
            "Zenith scaling factor (NSB-03)",
            "closed form",
            "max. difference "
            + num(val(runs, formula, "obdeect_minus_formula_max_abs"), ".1e")
            + "; factor at 20° "
            + num(val(runs, formula, "autoscale_formula_at_zenith_20deg"), ".3f"),
            [formula],
        ),
        (
            "Moonlight ×5, ×20: pedestal and accidental trigger rate (NSB-06)",
            "sim_telarray",
            "pedestal RMS within "
            + num(worst(runs, levels, "mean_rms_ratio_minus_one$"), ".2f", 100, " %")
            + "; trigger-rate comparison lacks counts",
            [levels],
        ),
        (
            "Spectrum folded with telescope efficiencies (NSB-02), limit 1 %",
            "sim_telarray testeff",
            "; ".join(
                f"{t} "
                + num(
                    val(runs, c, "nsb_reference_relative_difference"), "+.1f", 100, " %"
                )
                for c, (_, t) in zip(fold, TELESCOPES, strict=True)
            ),
            fold,
        ),
        (
            "Moonlit to dark ratio (NSB-08), limit 1 %",
            "sim_telarray testeff",
            "largest difference " + big(moon, "moon_over_dark"),
            moon,
        ),
        (
            "Night-sky source preset through obdeect optics (NSB-04), limit 2 %",
            "model pixel rate",
            "rate "
            + pm(
                val(runs, preset, "preset_over_model_rate_minus_one"),
                stderr(runs, preset, "preset_over_model_rate_minus_one"),
                ".1f",
            ),
            [preset],
        ),
        (
            "Dark-sky level of the model spectrum (NSB-07)",
            "LONS measurement",
            "model / LONS " + num(val(runs, dark, "north_dark_band_over_lons"), ".2f"),
            [dark],
        ),
        (
            "Night-sky photon generator: rate, directions, impact parameters, times",
            "analytic; rate and directions also nsbls",
            "photon yield obdeect / nsbls − 1 = "
            + pm(
                val(runs, "sources.night-sky", "yield_ratio_minus_one"),
                stderr(runs, "sources.night-sky", "yield_ratio_minus_one"),
            ),
            ["sources.night-sky"],
        ),
        (
            "Night-sky photons to camera p.e.",
            "analytic",
            "p.e. / expectation "
            + num(
                val(runs, "sources.night-sky-camera", "camera_pe_ratio_to_expected"),
                ".3f",
            ),
            ["sources.night-sky-camera"],
        ),
    ]
    cids = [c for r in rows for c in r[3]]
    lines = [
        "# Night-sky background",
        "",
        (
            "Scope: pixel rates from night-sky light (NSB) in the obdeect camera, the spectral folding "
            "used to derive the model rates, and the obdeect night-sky photon sources. Spatially "
            "resolved sky (stars, Milky Way, NSB-05) is not implemented and not tested."
        ),
        "",
        "## Summary",
        "",
        *summary(page, runs, rows),
        "",
        "## Pixel rates and pedestals",
        "",
        (
            "Camera-only comparison: both cameras receive the model pixel rate; the p.e. rate is "
            "derived from the pedestal variance "
            f"({runs.json(zen[0], 'details').get('events', 'n/a')} events per zenith setting; "
            f"{runs.json(levels, 'details').get('events', 'n/a')} per moonlight level). The optics and "
            "the atmosphere are not involved."
        ),
        "",
    ]
    if _fig_rates(runs, fig):
        lines += [
            "![Pixel rate and pedestal differences](figures/nsb_rates.png)",
            "",
            (
                "Error bars: 90 % interval. Shaded: accepted range. Left: pixel rate. Right: "
                "pedestal RMS at moonlight levels."
            ),
            "",
            _accidental(runs, levels),
            "",
        ]
    lines += [
        "## Spectral folding",
        "",
        (
            "The simtools efficiency calculation is compared with sim_telarray `testeff` for the "
            "same spectrum and efficiency files. obdeect ray tracing is not involved."
        ),
        "",
    ]
    if _fig_spectra(runs, fig):
        lines += [
            "![Spectral folding](figures/nsb_spectra.png)",
            "",
            "Shaded: ±1 %. Outside the limit: "
            + (
                ", ".join(
                    f"{t} ({q})"
                    for k, t in TELESCOPES
                    for q, c in (
                        ("dark rate", f"site.nsb.spectral-folding-{k}"),
                        ("moonlit ratio", f"site.nsb.dark-moon-{k}"),
                    )
                    if runs.result(c).get("status") == "FAIL"
                )
                or "none"
            )
            + ". Cause not investigated.",
            "",
        ]
    lines += [
        "## Night-sky photon sources",
        "",
        (
            f"- The source preset traced through obdeect optics gives "
            f"{num(val(runs, preset, 'preset_pixel_rate_ghz'), '.3f', unit=' GHz')} per pixel; the "
            f"LST model value is {num(val(runs, preset, 'model_nsb_pixel_rate_ghz'), '.3f', unit=' GHz')}. "
            f"Outcome against the 2 % limit: {runs.outcome(preset)}. Cause not investigated. The "
            "pixel-rate tests above use the model pixel rate, not this preset."
        ),
        (
            "- The generator test uses one wavelength (400 nm). Photon yield and arrival "
            "directions of obdeect and `nsbls` agree."
        ),
        _nsbls_times(runs),
        "",
    ]
    lines += reliability(runs, cids) + source_lines(runs)
    write_page(page, lines)
    return ("Night-sky background", "atmosphere/night-sky.md", status_line(runs, cids))


# ------------------------------------------------ site page


def _fig_site(runs, out):
    az = "site.geometry.azimuth-trigger-area"
    rows = runs.json(az, "details").get("rows")
    geo = runs.json("site.geometry.geomagnetic-field", "details")
    if not rows or "OBS-North" not in geo:
        return False
    fig, axes = panels(1, 2, (7.4, 3.0))
    dot_panel(
        axes[0, 0],
        ["azimuth 0°\n(CORSIKA)", "azimuth 180°\n(CORSIKA)"],
        [
            (
                "",
                [100 * rows[k]["difference"] for k in ("phip0", "phip180")],
                [164.5 * rows[k]["se"] for k in ("phip0", "phip180")],
                INK,
                "o",
            )
        ],
        None,
        "Triggered fraction of events,\nobdeect − sim_telarray (% points)",
    )
    axes[0, 0].set_title("LST, 20–100 GeV gamma rays", fontsize=9)
    x = np.arange(2)
    for shift, epoch, color in ((-0.18, "wmm2020", SIM), (0.18, "wmm2025", OBD)):
        values = [
            1000 * geo[s][epoch]["distance_uT"] for s in ("OBS-North", "OBS-South")
        ]
        axes[0, 1].bar(x + shift, values, 0.34, color=color, label=epoch.upper())
    axes[0, 1].set_xticks(x, ["North", "South"])
    axes[0, 1].set_ylabel("Model − World Magnetic Model\nfield vector (nT)")
    legend_above(axes[0, 1])
    save(fig, out / "site_geometry.png")
    return True


def _epochs(runs):
    geo = runs.json("site.geometry.geomagnetic-field", "details")
    return "; ".join(
        f"{model.upper()} "
        + ", ".join(
            f"{geo[site][model]['epoch']:.1f} ({site.split('-')[1]})"
            for site in ("OBS-North", "OBS-South")
        )
        for model in ("wmm2020", "wmm2025")
    )


def _site(runs, out):
    page = out / "atmosphere" / "site.md"
    fig = out / "atmosphere" / "figures"
    g = "site.geometry."
    pos, ref, az = (
        g + "telescope-positions",
        g + "reference-points",
        g + "azimuth-trigger-area",
    )
    mag = g + "geomagnetic-field"
    conv, convc = "sources.azimuth-convention", "sources.azimuth-convention-corsika"
    rows = [
        (
            "Telescope positions, model → CORSIKA input → obdeect (GEO-01)",
            "model 8.0.0 layouts",
            "max. difference "
            + num(val(runs, pos, "stream_vs_card_max_m"), "g", unit=" m")
            + "; missing telescopes "
            + num(
                val(runs, pos, "north_missing_telescopes")
                + val(runs, pos, "south_missing_telescopes"),
                "g",
            ),
            [pos],
        ),
        (
            "Array reference points (GEO-05), limit 10 m",
            "layout document",
            "North "
            + num(val(runs, ref, "north_model_vs_doc_m"), ".2f", unit=" m")
            + ", South "
            + num(val(runs, ref, "south_model_vs_doc_m"), ".2f", unit=" m"),
            [ref],
        ),
        (
            "Azimuth convention of the obdeect sources (GEO-02)",
            "specified convention",
            "violations: " + num(val(runs, conv, "convention_violation_count"), "g"),
            [conv],
        ),
        (
            "Azimuth convention of CORSIKA input (GEO-02)",
            "CORSIKA file",
            "azimuth error "
            + num(val(runs, convc, "azimuth_error_deg_max"), ".1e", unit="°"),
            [convc],
        ),
        (
            "North/South pointing: trigger area ratio (GEO-04), limit 1 %",
            "sim_telarray",
            "ratio of ratios − 1 = "
            + pm(
                val(runs, az, "trigger_area_ratio_of_ratios_minus_one"),
                stderr(runs, az, "trigger_area_ratio_of_ratios_minus_one"),
            ),
            [az],
        ),
        (
            "Geomagnetic field of the model (GEO-03)",
            "World Magnetic Model",
            "declination differences up to "
            + num(worst(runs, mag, "declination"), ".2f", unit="°")
            + ", field vector differences up to "
            + num(worst(runs, mag, "field_difference"), ".0f", 1000, " nT"),
            [mag],
        ),
    ]
    cids = [c for r in rows for c in r[3]]
    lines = [
        "# Site geometry",
        "",
        (
            "Scope: telescope positions, coordinate and azimuth conventions, and the site inputs of "
            "the CORSIKA simulation (OBS-North, OBS-South, model 8.0.0)."
        ),
        "",
        "## Summary",
        "",
        *summary(page, runs, rows),
        "",
        "## Positions and conventions",
        "",
        (
            f"- Positions are followed from the model to the simtools CORSIKA telescope list, the "
            f"CORSIKA IACT output and the obdeect run header. Residual of the UTM to array-frame "
            f"transformation (reported, no limit): up to "
            f"{num(val(runs, pos, 'north_utm_horizontal_residual_max_m'), '.2f', unit=' m')} (North), "
            f"{num(val(runs, pos, 'south_utm_horizontal_residual_max_m'), '.2f', unit=' m')} (South)."
        ),
        (
            "- The azimuth convention tests are consistency tests of obdeect with a stated "
            "convention and with CORSIKA; they involve no sim_telarray comparison."
        ),
        "",
        "## Pointing azimuth and geomagnetic field",
        "",
    ]
    if _fig_site(runs, fig):
        lines += [
            "![Pointing azimuth and field](figures/site_geometry.png)",
            "",
            (
                "Left: difference of the triggered fraction of events for the same showers, per "
                "pointing azimuth of the CORSIKA input (90 % interval). obdeect optics with the "
                "sim_telarray camera is compared with sim_telarray. The 1 % limit applies to the "
                "North/South ratio in the table, not to these points. The plan asks for 45° zenith; "
                "only 20° inputs exist. Right: model field minus World Magnetic Model at the epochs "
                f"{_epochs(runs)}. The field is a CORSIKA input, not an obdeect quantity."
            ),
            "",
        ]
    lines += reliability(runs, cids) + source_lines(runs)
    write_page(page, lines)
    return ("Site geometry", "atmosphere/site.md", status_line(runs, cids))


def build(runs, out):
    return [_atmosphere(runs, out), _night_sky(runs, out), _site(runs, out)]
