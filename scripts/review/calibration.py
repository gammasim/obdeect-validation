"""Calibration-device review pages: flashers, illuminators, lidar/laser (reports/calibration/)."""

import json
import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import EllipseCollection

from review.atmosphere import (
    dot_panel,
    legend_above,
    num,
    panels,
    pm,
    reliability,
    source_lines,
    status_line,
    stderr,
    summary,
    val,
)
from review.common import (
    BAND,
    INK,
    MODEL,
    OBD,
    SERIES,
    SIM,
    save,
    table,
    write_page,
)

Z90 = 164.5  # per cent, 90 % interval half width from a standard error
FIVE = [*SERIES[:5]]
MARKERS = "os^Dv"


MIN_PIXEL_PE = 5.0  # mean p.e. per flash for a pixel to enter the difference maps


def diff(runs, cids, name, offset=0.0, factor=100.0):
    """Values (value - offset) and 90 % half widths of one quantity over several tests."""
    return (
        [factor * (val(runs, c, name) - offset) for c in cids],
        [factor * 1.645 * stderr(runs, c, name) for c in cids],
    )


def biggest(runs, cids, pattern, offset=0.0):
    values = [
        abs(float(m["actual"]) - offset)
        for c in cids
        for m in runs.result(c).get("metrics", [])
        if re.search(pattern, m["metric"]) and m.get("actual") is not None
    ]
    return max(values) if values else np.nan


def band(axis, limit):
    axis.axhspan(-limit, limit, color=BAND, alpha=0.10, lw=0)
    axis.axhline(0, color=MODEL, lw=0.8)


# ------------------------------------------------ flashers

EMISSION = {
    "cal.flasher.emission-lsfn": "LST",
    "cal.flasher.emission-nectarcam": "NectarCam",
    "cal.flasher.emission-flashcam": "FlashCam",
    "cal.flasher.emission-ssfs": "SST",
}
MAPS = {
    "cal.flasher.map-element-lsfn": "LST",
    "cal.flasher.map-element-msfn": "NectarCam",
    "cal.flasher.map-element-msff": "FlashCam",
    "cal.flasher.map-ssfs": "SST (via M2)",
    "cal.flasher.map-dish": "generic dish",
}
CAMERA = {
    "camera.flasher-lstn01-8.0.0": "LSTN-01",
    "camera.flasher-lstn02-8.0.0": "LSTN-02",
    "camera.flasher-lsts01-8.0.0": "LSTS-01",
    "camera.flasher-mstn02-8.0.0": "MSTN-02",
    "camera.flasher-msts02-8.0.0": "MSTS-02",
    "camera.flasher-ssts01-8.0.0": "SSTS-01",
}
RESPONSE = {
    "cal.flasher.response-lstn01": "LSTN-01",
    "cal.flasher.response-mstn02": "MSTN-02",
    "cal.flasher.response-msts02": "MSTS-02",
    "cal.flasher.response-ssts01": "SSTS-01",
}
CHAINS = {
    "sources.simtools-flasher-chain": ("LSTS-01", "LSFS, 7.0.0"),
    "sources.simtools-flasher-chain-lsfn": ("LSTN-01", "LSFN"),
    "sources.simtools-flasher-chain-nectarcam": ("MSTN", "NectarCam"),
    "sources.simtools-flasher-chain-flashcam": ("MSTS", "FlashCam"),
    "sources.simtools-flasher-chain-sst": ("SSTS", "SSFS"),
    "sources.simtools-flasher-chain-traced-window-lsfn": ("LSTN-01", "traced window"),
    "sources.simtools-flasher-chain-traced-window-lsfs": ("LSTS-01", "traced window"),
}


def _fig_emission(runs, out):
    cids = list(EMISSION)
    series = []
    for (name, label), color, marker in zip(
        (
            ("pulse_mean_normalised_deviation", "mean emission time"),
            ("pulse_std_normalised_deviation", "pulse width (RMS)"),
            ("angular_mean_u_normalised_deviation", "mean emission angle"),
        ),
        (SIM, OBD, SERIES[2]),
        "os^",
        strict=True,
    ):
        series.append((label, *diff(runs, cids, name), color, marker))
    fig, axes = panels(1, 1, (6.6, 2.9))
    dot_panel(
        axes[0, 0], list(EMISSION.values()), series, 0.1, "obdeect − analytic (%)"
    )
    legend_above(axes[0, 0])
    save(fig, out / "flasher_emission.png")
    return True


def _fig_maps(runs, out):
    fig, axes = panels(2, 1, (6.8, 5.2))
    drawn = False
    for (cid, label), color, marker in zip(MAPS.items(), FIVE, MARKERS, strict=True):
        d = runs.json(cid, "details")
        if "edges_m" not in d:
            continue
        edges = np.asarray(d["edges_m"])
        r = 0.5 * (edges[1:] + edges[:-1])
        axes[0, 0].errorbar(
            r,
            100 * np.asarray(d["relative_difference"]),
            yerr=Z90 * np.asarray(d["relative_difference_se"]),
            fmt=marker + "-",
            color=color,
            ms=3.5,
            lw=1,
            label=label,
        )
        axes[1, 0].plot(
            r, d["time_difference_ns"], marker + "-", color=color, ms=3.5, lw=1
        )
        drawn = True
    if not drawn:
        plt.close(fig)
        return False
    band(axes[0, 0], 0.5)
    band(axes[1, 0], 0.05)
    axes[1, 0].set_ylim(-0.06, 0.06)
    axes[0, 0].set_ylabel("Photon density,\nobdeect − LightEmission (%)")
    axes[1, 0].set_ylabel("Mean arrival time,\nobdeect − LightEmission (ns)")
    axes[1, 0].set_xlabel("Radius in the camera plane (m)")
    legend_above(axes[0, 0], ncols=5)
    save(fig, out / "flasher_maps.png")
    return True


def _fig_camera(runs, out):
    cids = list(CAMERA)
    fig, axes = panels(2, 1, (6.8, 4.6))
    dot_panel(
        axes[0, 0],
        list(CAMERA.values()),
        [
            ("photoelectrons", *diff(runs, cids, "pe_bias"), SIM, "o"),
            ("integrated charge", *diff(runs, cids, "charge_bias"), OBD, "s"),
        ],
        1.0,
        "obdeect − sim_telarray (%)",
    )
    dot_panel(
        axes[1, 0],
        list(CAMERA.values()),
        [("", *diff(runs, cids, "pulse_fwhm_bias"), INK, "o")],
        3.0,
        "Pulse FWHM,\nobdeect − sim_telarray (%)",
    )
    legend_above(axes[0, 0])
    save(fig, out / "flasher_camera.png")
    return True


def _fig_pixel_maps(runs, out):
    show = (
        (
            "camera.flasher-lstn01-8.0.0",
            "camera.flasher-lstn02-8.0.0",
            "camera.flasher-lsts01-8.0.0",
        ),
        ("camera.flasher-mstn02-8.0.0",),
        ("camera.flasher-msts02-8.0.0",),
        ("camera.flasher-ssts01-8.0.0",),
    )
    data = []
    for candidates in show:
        stored = [
            c
            for c in candidates
            if runs.dir(c) is not None and (runs.dir(c) / "chunk_data.npz").is_file()
        ]
        if not stored:
            continue
        cid = stored[0]
        work = runs.dir(cid)
        chunk = np.load(work / "chunk_data.npz")
        pixels = json.loads((work / "model.json").read_text())["pixels"]
        data.append(
            (
                CAMERA[cid],
                np.array(pixels["x"]),
                np.array(pixels["y"]),
                chunk["pe_sim"],
                chunk["pe_native"],
            )
        )
    if not data:
        return False
    fig, axes = plt.subplots(
        len(data),
        3,
        figsize=(8.6, 2.35 * len(data)),
        squeeze=False,
        layout="constrained",
    )
    for row, (name, x, y, sim, obd) in enumerate(data):
        ms, mo = sim.mean(axis=0), obd.mean(axis=0)
        keep = ms > MIN_PIXEL_PE
        ratio = np.where(keep, 100 * (mo / np.where(keep, ms, 1) - 1), np.nan)
        limit = 15.0
        top = np.percentile(np.concatenate([ms, mo]), 99.5)
        points = np.column_stack([x, y])
        pitch = np.median([np.sort(np.hypot(*(points - q).T))[1] for q in points[::20]])
        for axis, values, cmap, lo, hi, title in (
            (axes[row, 0], ms, "viridis", 0, top, "sim_telarray (p.e.)"),
            (axes[row, 1], mo, "viridis", 0, top, "obdeect (p.e.)"),
            (
                axes[row, 2],
                ratio,
                "RdBu_r",
                -limit,
                limit,
                "obdeect / sim_telarray − 1 (%)",
            ),
        ):
            colors = plt.get_cmap(cmap).copy()
            colors.set_bad("#d9d9d9")
            image = EllipseCollection(
                pitch,
                pitch,
                0,
                units="xy",
                offsets=points,
                offset_transform=axis.transData,
                cmap=colors,
                linewidths=0,
            )
            image.set_array(np.ma.masked_invalid(values))
            image.set_clim(lo, hi)
            axis.add_collection(image)
            axis.set_xlim(x.min() - pitch, x.max() + pitch)
            axis.set_ylim(y.min() - pitch, y.max() + pitch)
            axis.set_aspect("equal")
            axis.set_xticks([])
            axis.set_yticks([])
            axis.grid(False)
            for spine in axis.spines.values():
                spine.set_visible(False)
            if row == 0:
                axis.set_title(title, fontsize=9)
            fig.colorbar(image, ax=axis, shrink=0.85).ax.tick_params(labelsize=7)
        axes[row, 0].set_ylabel(name, fontsize=9)
    save(fig, out / "flasher_pixel_maps.png")
    return True


def _pixel_scatter(runs):
    """Per telescope: RMS of the pixel differences and the RMS expected from counting (percent)."""
    rows = []
    for cid, name in CAMERA.items():
        cells = []
        for variant in ("gate", "null"):
            work = runs.dir(cid, variant)
            if work is None or not (work / "chunk_data.npz").is_file():
                cells += ["not stored"]
                continue
            chunk = np.load(work / "chunk_data.npz")
            sim, obd = chunk["pe_sim"], chunk["pe_native"]
            ms, mo = sim.mean(axis=0), obd.mean(axis=0)
            keep = (ms > MIN_PIXEL_PE) & (mo > 0)
            ratio = mo[keep] / ms[keep] - 1
            counting = np.sqrt(1 / (len(sim) * ms[keep]) + 1 / (len(obd) * mo[keep]))
            cells.append(f"{100 * np.sqrt(np.mean(ratio**2)):.1f} %")
            if variant == "gate":
                expected = f"{100 * np.sqrt(np.mean(counting**2)):.1f} %"
        if cells[0] != "not stored":
            rows.append((name, cells[0], cells[1], expected))
    return rows


def _same_size(scatter):
    """Whether every tool-to-tool pixel RMS is within 10 % of the seed-to-seed one."""
    try:
        return all(
            float(a.split()[0]) <= 1.1 * float(b.split()[0]) for _, a, b, _ in scatter
        )
    except ValueError:
        return False


def _fig_response(runs, out):
    fig, axes = panels(1, 2, (7.4, 3.3))
    levels = (1, 3, 10, 30, 100)
    for (cid, label), color, marker in zip(
        RESPONSE.items(), SERIES[:4], "os^D", strict=True
    ):
        values = runs.json(cid)
        if not values:
            continue
        for axis, quantity in zip(axes[0], ("pe", "charge"), strict=True):
            axis.errorbar(
                levels,
                [100 * values.get(f"lin{n}_{quantity}_bias", np.nan) for n in levels],
                yerr=[
                    Z90 * values.get(f"lin{n}_{quantity}_bias_se", np.nan)
                    for n in levels
                ],
                fmt=marker + "-",
                color=color,
                ms=4,
                lw=1,
                label=label,
            )
    for axis, title in zip(
        axes[0], ("Photoelectrons", "Integrated charge"), strict=True
    ):
        band(axis, 1.0)
        axis.set_xscale("log")
        axis.set_xticks(levels, [str(n) for n in levels])
        axis.set_ylim(-2.2, 2.2)
        axis.set_xlabel("Nominal light level (p.e.)")
        axis.set_title(title, fontsize=9, pad=24)
    axes[0, 0].set_ylabel("obdeect − sim_telarray (%)")
    axes[0, 0].legend(
        loc="lower left",
        bbox_to_anchor=(0, 0.99),
        ncols=4,
        fontsize=7.5,
        borderaxespad=0,
        handletextpad=0.3,
        columnspacing=0.8,
    )
    save(fig, out / "flasher_response.png")
    return True


def _dish_times(runs):
    """Arrival times of the dish flasher photons: obdeect and ff-1m (None if not stored)."""
    # importable after review.atmosphere has added src/ to the path
    from obdeect_validation.adapters import readers

    work = runs.dir("sources.flasher-dish")
    if work is None or not (work / "native.gst").is_file():
        return None
    native = readers.read_native(work / "native.gst", require_events=False)[1]
    reference = readers.read_iact(work / "reference.dat.gz")[1]
    return native["t"].astype(float), reference["t"].astype(float)


def _fig_dish(runs, out):
    times = _dish_times(runs)
    if times is None:
        return False
    native, reference = times
    step = 1 / 32
    ticks = np.unique(np.round(reference / step)) * step
    bins = np.append(ticks - step / 2, ticks[-1] + step / 2)
    fig, axes = panels(1, 2, (7.4, 3.0))
    fine = np.linspace(bins[0], bins[-1], 100)
    for axis, sample, title, edges in (
        (axes[0, 0], native, "as stored", fine),
        (
            axes[0, 1],
            np.round(native / step) * step,
            "obdeect rounded to 1/32 ns",
            bins,
        ),
    ):
        axis.hist(
            reference,
            bins=bins,
            histtype="stepfilled",
            color=SIM,
            alpha=0.3,
            weights=np.full(len(reference), 1 / len(reference) / step),
            label="ff-1m",
        )
        axis.hist(
            sample,
            bins=edges,
            histtype="step",
            color=OBD,
            lw=1.4,
            weights=np.full(len(sample), 1 / len(sample) / np.diff(edges)[0]),
            label="obdeect",
        )
        axis.set_xlabel("Arrival time (ns)")
        axis.set_title(title, fontsize=9, pad=20)
    axes[0, 0].set_ylabel("Probability density (1/ns)")
    legend_above(axes[0, 0])
    save(fig, out / "flasher_dish_time.png")
    return True


def _fig_chains(runs, out):
    fig, axes = panels(1, 1, (7.0, 2.8))
    labels = [f"{t}\n{d}" for t, d in CHAINS.values()]
    dot_panel(
        axes[0, 0],
        labels,
        [("", *diff(runs, list(CHAINS), "pe_ratio", 1.0), INK, "o")],
        1.0,
        "p.e. per flash,\nobdeect − LightEmission (%)",
    )
    axes[0, 0].tick_params(axis="x", labelsize=7)
    save(fig, out / "flasher_chains.png")
    return True


def _flashers(runs, out):
    page = out / "calibration" / "flashers.md"
    fig = out / "calibration" / "figures"
    emission, maps, camera = list(EMISSION), list(MAPS), list(CAMERA)
    response, chains = list(RESPONSE), list(CHAINS)
    photons = [
        f"cal.flasher.photons-{k}" for k in ("lsfn", "lsfs", "nectarcam", "flashcam")
    ]
    blocked = [f"cal.flasher.blocked-{k}" for k in ("lst", "nectarcam", "flashcam")]
    front = "cal.flasher.lightfront-nectarcam"
    beam = "cal.flasher.beamfit-ssfs"
    uniform = "cal.flasher.uniformity-lsfn"
    dish, secondary = "sources.flasher-dish", "sources.flasher-secondary"
    led, old = "sources.led-reference", "camera.flasher-lstn01-7.0.0"
    p = lambda x, f=".2f": num(x, f, 100, " %")
    rows = [
        (
            "Emission time, pulse shape, angles, wavelength (FL-01), limit 0.1 %",
            "analytic",
            "largest moment difference "
            + p(biggest(runs, emission, "normalised_deviation$"), ".3f"),
            emission,
        ),
        (
            "Photon density and time at the camera plane (FL-02/03/09), limits 0.5 %, 0.05 ns",
            "LightEmission",
            "density "
            + p(biggest(runs, maps, "radial_worst_difference$"))
            + ", time "
            + num(biggest(runs, maps, "time_worst_difference_ns$"), ".3f", unit=" ns"),
            maps,
        ),
        (
            f"Camera p.e., charge, pulse width, {_events(runs, camera[1])} flashes (FL-04/06/11)",
            "sim_telarray",
            "p.e. "
            + p(biggest(runs, camera, "^pe_bias$"))
            + ", charge "
            + p(biggest(runs, camera, "^charge_bias$"))
            + ", width "
            + p(biggest(runs, camera, "^pulse_fwhm_bias$")),
            camera,
        ),
        (
            "Same, model 7.0.0 (regression)",
            "sim_telarray",
            "p.e. " + p(biggest(runs, [old], "^pe_bias$")),
            [old],
        ),
        (
            "Camera response at 1–100 p.e. (FL-04), limit 1 %",
            "sim_telarray",
            "largest p.e. "
            + p(biggest(runs, response, r"^lin\d+_pe_bias$"))
            + ", charge "
            + p(biggest(runs, response, "^lin_charge_bias_worst$")),
            response,
        ),
        (
            "Event-to-event photon number (FL-07/10), limit 3 %",
            "model value",
            "relative RMS " + p(biggest(runs, photons, "event_rms_over_mean"), ".1f"),
            photons,
        ),
        (
            "LST flasher uniformity within 2.5° (FL-05)",
            "Poisson expectation",
            "RMS/mean " + p(val(runs, uniform, "uniformity_rms_over_mean_2p5deg")),
            [uniform],
        ),
        (
            "NectarCAM light front, 2-D Gaussian fit (FL-12)",
            "measurement",
            "σ = "
            + num(val(runs, front, "fit_sigma_deg"), ".2f", unit="°")
            + ", χ²/ndf "
            + num(val(runs, front, "fit_chi2_ndf"), ".2f"),
            [front],
        ),
        (
            "SST M2 flasher beam fit (FL-13)",
            "none",
            "σ = "
            + num(val(runs, beam, "fit_sigma_deg"), ".1f", unit="°")
            + ", χ²/ndf "
            + num(val(runs, beam, "fit_chi2_ndf"), ".0f"),
            [beam],
        ),
        (
            "Flasher light blocked by telescope structure (FL-08/14)",
            "none",
            "; ".join(
                f"{n} " + num(val(runs, c, "blocked_fraction"), ".0f", 100, " %")
                for c, n in zip(blocked, ("LST", "NectarCam", "FlashCam"), strict=True)
            ),
            blocked,
        ),
        (
            "Flasher chain through simtools, total p.e. and pixel shares",
            "LightEmission chain",
            "largest p.e. difference " + p(biggest(runs, chains, "^pe_ratio$", 1.0)),
            chains,
        ),
        (
            "Generic dish flasher, emission and camera",
            "LightEmission ff-1m",
            "p.e. "
            + pm(
                val(runs, dish, "camera_pe_ratio") - 1,
                stderr(runs, dish, "camera_pe_ratio"),
            )
            + "; time RMS "
            + pm(
                val(runs, dish, "t_rms_relative_delta"),
                stderr(runs, dish, "t_rms_relative_delta"),
                ".1f",
            ),
            [dish],
        ),
        (
            "Generic flasher via secondary mirror, emission only",
            "LightEmission ff-gct",
            "photons "
            + pm(
                val(runs, secondary, "photon_ratio") - 1,
                stderr(runs, secondary, "photon_ratio"),
            ),
            [secondary],
        ),
        (
            "LED light file: event, photon numbers, positions",
            "independent reading",
            "count differences: " + num(val(runs, led, "photon_count_delta"), "g"),
            [led],
        ),
    ]
    cids = [c for r in rows for c in r[3]]
    lines = [
        "# Flat-field flashers",
        "",
        (
            "Scope: light emission of the telescope flashers (LST CaliBox, NectarCAM and FlashCam "
            "flashers, SST flasher via the secondary mirror), light on the camera plane and camera "
            "response. LightEmission is the light-source package of sim_telarray. Model 8.0.0 unless "
            "stated."
        ),
        "",
        "## Summary",
        "",
        *summary(page, runs, rows),
        "",
    ]
    lines += [
        "## Emission",
        "",
        (
            f"{_emitted(runs)} photons per flasher from the obdeect source, compared with the analytic "
            "distributions of the model parameters."
        ),
        "",
    ]
    if _fig_emission(runs, fig):
        used = []
        for cid, name in EMISSION.items():
            m = runs.json(cid, "details").get("model_parameters")
            if m:
                used.append(
                    (
                        name,
                        f"{m['wavelength_nm']:g} nm",
                        f"{m['angular']} {m['angular_width_deg']:g}°",
                        f"{m['pulse_shape']} {m['pulse_values']} ns",
                    )
                )
        lines += [
            "![Emission moments](figures/flasher_emission.png)",
            "",
            *table(["Flasher", "Wavelength", "Angular distribution", "Pulse"], used),
            "",
            *_flashcam_note(runs),
        ]
    lines += ["## Light on the camera plane", ""]
    if _fig_maps(runs, fig):
        under = [
            MAPS[c] for c in maps if runs.result(c).get("status") == "UNDERPOWERED"
        ]
        lines += [
            "![Radial density and time](figures/flasher_maps.png)",
            "",
            (
                "Error bars: 90 % interval. Shaded: accepted range. Density is inconclusive "
                f"for {', '.join(under) or 'none'}: the statistical error of the radial bin with "
                "the largest difference is too large for the 0.5 % limit. LightEmission stores "
                "times in steps of 1/32 ns."
            ),
            "",
        ]
    lines += ["## Camera response", ""]
    if _fig_camera(runs, fig):
        lines += [
            (
                "The same photons at the camera are processed by the obdeect camera and by "
                f"sim_telarray without its optics ({_events(runs, camera[1])} flashes). The light is a set of LEDs at "
                f"random positions on the camera plane ({_detail(runs, camera[1], 'photons_per_led')} photons each), not a flat field. The "
                "flasher optics path is not part of this comparison."
            ),
            "",
            "![Camera differences](figures/flasher_camera.png)",
            "",
        ]
    if _fig_pixel_maps(runs, fig):
        scatter = _pixel_scatter(runs)
        lines += [
            "![Pixel maps](figures/flasher_pixel_maps.png)",
            "",
            (
                f"Mean p.e. per pixel over {_events(runs, camera[1])} flashes; one telescope per type. Grey: less than "
                f"{MIN_PIXEL_PE:g} p.e. No per-pixel limit is defined. Pixel-to-pixel "
                "differences compared with the counting statistics:"
            ),
            "",
            *table(
                [
                    "Telescope",
                    "obdeect vs sim_telarray (RMS)",
                    "sim_telarray second seed vs sim_telarray (RMS)",
                    "Counting only",
                ],
                scatter,
            ),
            "",
            (
                "The pixel differences between the tools are of the same size (within 10 %) "
                "as those between two sim_telarray seeds."
                if _same_size(scatter)
                else "The pixel differences between the tools are not reproduced by two "
                "sim_telarray seeds. Cause not investigated."
            ),
            "",
        ]
    if _fig_response(runs, fig):
        failed = [
            RESPONSE[c] for c in response if runs.result(c).get("status") == "FAIL"
        ]
        lines += [
            "![Response against intensity](figures/flasher_response.png)",
            "",
            (
                f"{_events(runs, response[0])} flashes per level. Charge exceeds 1 % for: {', '.join(failed) or 'none'}; "
                f"{_pe_note(runs, response)} Cause not investigated."
            ),
            "",
        ]
    lines += ["## Flasher to p.e. through the full chain", ""]
    if _fig_chains(runs, fig):
        lines += [
            "![p.e. per flash](figures/flasher_chains.png)",
            "",
            "Flasher simulated with simtools: obdeect emission up to the camera entrance against "
            "LightEmission, both followed by the sim_telarray camera. Pixel shares agree "
            "(reduced χ² "
            + f"{min(_pix(runs, c) for c in chains):.2f}–"
            + f"{max(_pix(runs, c) for c in chains):.2f}).",
            "",
            *_repeat_note(runs, chains),
        ]
    lines += ["## Generic dish flasher: arrival-time width", ""]
    if _fig_dish(runs, fig):
        native, reference = _dish_times(runs)
        rounded = np.round(native * 32) / 32
        lines += [
            "![Arrival times](figures/flasher_dish_time.png)",
            "",
            (
                f"ff-1m times take {len(np.unique(reference))} values spaced 1/32 ns. Time RMS: ff-1m "
                f"{reference.std():.4f} ns, obdeect {native.std():.4f} ns, obdeect rounded to 1/32 ns "
                f"{rounded.std():.4f} ns. The {p(val(runs, dish, 't_rms_relative_delta'), '+.1f')} "
                f"difference reduces to {p(rounded.std() / reference.std() - 1, '+.1f')} after "
                f"rounding (limit 3 %){_step_note(rounded.std() / reference.std() - 1)} A known, "
                "unfixed sim_telarray LightEmission bug in the bunch times produces such a step."
            ),
            "",
        ]
    lines += [
        "## Limits of the tests",
        "",
        "- Photon-number fluctuation: the model value is 0, so the RMS is 0 by construction.",
        (
            "- Blocked fractions have no reference; a comparison with the projected area of the "
            "obstructions is open. The NectarCam value is large; cause not investigated. The "
            "FlashCam request uses 400 nm and a 5.5° Lambertian profile."
        ),
        "- SST beam fit: a Gaussian does not describe a filled cone, hence the large χ²/ndf.",
        (
            f"- {_front(runs)} "
            "The light-front test compares with this measurement, not with sim_telarray."
        ),
        *_stage_note(runs, "Flasher via secondary", secondary),
        "",
    ]
    lines += reliability(runs, cids) + source_lines(runs)
    write_page(page, lines)
    return ("Flat-field flashers", "calibration/flashers.md", status_line(runs, cids))


def _repeat_note(runs, chains):
    """Chain comparisons whose unchanged repeat run does not agree."""
    out = []
    for cid in chains:
        repeat = runs.result(cid, "null")
        if repeat.get("status") in (None, "PASS"):
            continue
        for entry in repeat.get("metrics", []):
            if entry["metric"] == "image_chi2_p_value" and entry["status"] == "FAIL":
                first = runs.json(cid, "details").get("pixels", {})
                text = (
                    f"A repeat of the {CHAINS[cid][0]} {CHAINS[cid][1]} comparison with "
                    "unchanged settings does not agree: pixel-share p-value "
                    f"{entry['actual']:.1g}, limit {entry['min']:g} (first run "
                    f"{first.get('image_chi2_p_value', float('nan')):.1g})."
                )
                out += [text, ""]
    return out


def _detail(runs, cid, key):
    return runs.json(cid, "details").get(key, "not recorded")


def _events(runs, cid):
    """Flashes in the stored pixel data (chunked tests record only one chunk in details)."""
    work = runs.dir(cid)
    if work is not None and (work / "chunk_data.npz").is_file():
        data = np.load(work / "chunk_data.npz")
        if "pe_sim" in data.files:
            return len(data["pe_sim"])
    return _detail(runs, cid, "events")


def _pe_note(runs, response):
    over = [
        c
        for c in response
        for m, e in _metrics_of(runs, c).items()
        if m.endswith("_pe_bias") and e is not None and abs(e) > 0.01
    ]
    return (
        "photoelectron numbers exceed it too."
        if over
        else "photoelectron numbers do not."
    )


def _flashcam_note(runs):
    m = runs.json("cal.flasher.emission-flashcam", "details").get("model_parameters")
    if not m or (m["wavelength_nm"] == 385 and m["angular_width_deg"] == 11):
        return []
    return [
        (
            "The FlashCam values in the run differ from the test title and the validation plan "
            "(385 nm, filled cone 11°)."
        ),
        "",
    ]


def _metrics_of(runs, cid):
    cases = runs.result(cid).get("metrics", [])
    return {m["metric"]: m["actual"] for m in cases}


def _ref_events(runs):
    counts = {
        runs.json(c, "details").get("camera", {}).get("reference_events")
        for c in ILL_CHAINS
    } - {None}
    return ", ".join(str(c) for c in sorted(counts)) or "not recorded"


def _step_note(rest):
    if abs(rest) <= 0.03:
        return ": within the limit once the time step of the reference file is applied."
    return ": the time step of the reference file does not account for it."


def _front(runs):
    d = runs.json("cal.flasher.lightfront-nectarcam", "details")
    rad = d.get("measured_sigma_rad")
    if rad is None:
        return "No measured NectarCAM light front is stored."
    return (
        f"Measured NectarCAM light front: σ = {rad:.4f} rad ({np.degrees(rad):.2f}°)."
    )


def _emitted(runs):
    """Photons written by each emission test, from its metrics file."""
    counts = set()
    for cid in EMISSION:
        work = runs.dir(cid)
        if work is not None and (work / "metrics.json").is_file():
            counts.add(
                json.loads((work / "metrics.json").read_text()).get("photons_written")
            )
    counts.discard(None)
    return " / ".join(f"{c / 1e6:g}·10⁶" for c in sorted(counts)) or "Not recorded:"


def _stage_note(runs, name, cid):
    if _stage2(runs, cid) == "PASS":
        return []
    text = f"- {name}: the camera stage did not run; the outcome "
    return [text + f'"{runs.outcome(cid)}" covers the emission stage only.']


def _pix(runs, cid):
    return runs.json(cid, "details").get("pixels", {}).get("image_reduced_chi2", np.nan)


def _stage2(runs, cid):
    return runs.json(cid, "details").get("stage2", {}).get("status", "not recorded")


# ------------------------------------------------ illuminators

ILL_CHAINS = {
    "sources.simtools-illuminator-chain-north": "North\nILLN-01\nLSTN-01",
    "sources.simtools-illuminator-chain-illn-01": "North\nILLN-01\nMSTN-02",
    "sources.simtools-illuminator-chain": "South\nILLS-01\nLSTS-01",
    "sources.simtools-illuminator-chain-ills-02": "South\nILLS-02",
    "sources.simtools-illuminator-chain-ills-03": "South\nILLS-03",
    "sources.simtools-illuminator-chain-ills-04": "South\nILLS-04",
}
XYZLS = {
    "sources.illuminator-illn-01": "ILLN-01",
    "sources.illuminator-ills-01": "ILLS-01",
}
SCALES = ("half", "nominal", "x2")


def _fig_positions(runs, out):
    data = runs.json("cal.illuminator.geometry", "details").get("illuminators")
    if not data:
        return False
    fig, axes = panels(1, 2, (7.4, 3.6))
    for axis, prefix, title in zip(
        axes[0], ("ILLN", "ILLS"), ("OBS-North", "OBS-South"), strict=True
    ):
        for (name, d), color in zip(
            ((n, d) for n, d in data.items() if n.startswith(prefix)),
            SERIES,
            strict=False,
        ):
            start = np.array(d["emission_m"])
            end = start + d["distance_m"] * np.array(d["beam_unit"])
            axis.plot([start[0], end[0]], [start[1], end[1]], "-", color=color, lw=1)
            axis.plot(*start[:2], "o", color=color, label=f"{name} → {d['target']}")
            axis.plot(*end[:2], "x", color=color, ms=7)
        axis.plot(0, 0, "+", color=INK, ms=10)
        axis.set_aspect("equal", adjustable="datalim")
        axis.set_xlabel("x, array frame (m)")
        axis.set_title(title, fontsize=9, pad=36)
        legend_above(axis, ncols=2)
    axes[0, 0].set_ylabel("y, array frame (m)")
    save(fig, out / "illuminator_positions.png")
    return True


def _fig_flux(runs, out):
    rows = runs.json("cal.illuminator.flux", "details").get("rows")
    if not rows:
        return False
    d = [r["distance_m"] for r in rows]
    fig, axes = panels(1, 2, (7.4, 2.8))
    axes[0, 0].loglog(
        d, [r["expected_fraction"] for r in rows], "--", color=MODEL, label="analytic"
    )
    axes[0, 0].loglog(
        d, [r["counted_fraction"] for r in rows], "s", color=OBD, label="obdeect"
    )
    axes[0, 0].set_ylabel("Fraction of emitted photons\non the telescope sphere")
    legend_above(axes[0, 0])
    band(axes[0, 1], 1.0)
    axes[0, 1].errorbar(
        d,
        [100 * r["counted_relative_difference"] for r in rows],
        yerr=[Z90 * r["counted_relative_se"] for r in rows],
        fmt="o",
        color=INK,
    )
    axes[0, 1].set_ylim(-1.5, 1.5)
    axes[0, 1].set_ylabel("obdeect / analytic − 1 (%)")
    for axis in axes[0]:
        axis.set_xlabel("Distance (m)")
    axes[0, 0].set_xticks(d, [f"{v:g}" for v in d])
    axes[0, 0].minorticks_off()
    save(fig, out / "illuminator_flux.png")
    return True


def _flux_largest(runs):
    rows = runs.json("cal.illuminator.flux", "details").get("rows", [])
    return max(
        (abs(r["counted_relative_difference"]) for r in rows), default=float("nan")
    )


def _fig_xyzls(runs, out):
    fig, axes = panels(3, 1, (6.6, 6.0))
    drawn = False
    for (cid, label), color, marker, shift in zip(
        XYZLS.items(), (SIM, OBD), "os", (0.98, 1.02), strict=True
    ):
        values = runs.json(cid)
        config = runs.json(cid, "details").get("configurations")
        if not values or not config:
            continue
        d = np.array([config[s]["distance_m"] for s in SCALES]) * shift
        for axis, name, offset, factor, se_factor in (
            (axes[0, 0], "photon_ratio_accepted", 1, 100, Z90),
            (axes[1, 0], "camera_pe_ratio", 1, 100, Z90),
            (axes[2, 0], "t_mean_delta", 0, 1, 1.645),
        ):
            axis.errorbar(
                d,
                [factor * (values[f"{s}_{name}"] - offset) for s in SCALES],
                yerr=[se_factor * values[f"{s}_{name}_se"] for s in SCALES],
                fmt=marker,
                color=color,
                ms=4.5,
                lw=1,
                label=label,
            )
        drawn = True
    if not drawn:
        plt.close(fig)
        return False
    for axis, limit, label in zip(
        axes[:, 0],
        (1.0, 1.0, 0.1),
        ("Photons on telescope (%)", "Camera p.e. (%)", "Mean arrival time (ns)"),
        strict=True,
    ):
        band(axis, limit)
        axis.set_ylabel(label)
    axes[2, 0].set_xlabel("Distance illuminator – telescope (m)")
    legend_above(axes[0, 0])
    save(fig, out / "illuminator_xyzls.png")
    return True


def _fig_ill_chains(runs, out):
    cids = [c for c in ILL_CHAINS if runs.json(c)]
    if not cids:
        return False
    labels = [ILL_CHAINS[c] for c in cids]
    fig, axes = panels(3, 1, (6.8, 6.4))
    dot_panel(
        axes[0, 0],
        labels,
        [("", *diff(runs, cids, "pe_ratio", 1.0), INK, "o")],
        1.0,
        "Total p.e. (%)",
    )
    dot_panel(
        axes[1, 0],
        labels,
        [
            (
                "x",
                *diff(runs, cids, "centroid_x_difference_deg", factor=1000),
                SIM,
                "o",
            ),
            (
                "y",
                *diff(runs, cids, "centroid_y_difference_deg", factor=1000),
                OBD,
                "s",
            ),
        ],
        5.0,
        "Image centroid\n(10⁻³ deg)",
    )
    d80 = [100 * val(runs, c, "d80_relative_difference") for c in cids]
    d80_se = [
        runs.json(c).get("d80_relative_difference_se", np.nan) * Z90 for c in cids
    ]
    dot_panel(axes[2, 0], labels, [("", d80, d80_se, INK, "o")], 2.0, "Image D80 (%)")
    legend_above(axes[1, 0])
    for axis in axes[:, 0]:
        axis.tick_params(axis="x", labelsize=7.5)
    save(fig, out / "illuminator_chains.png")
    return True


def _illuminators(runs, out):
    page = out / "calibration" / "illuminators.md"
    fig = out / "calibration" / "figures"
    geo, flux = "cal.illuminator.geometry", "cal.illuminator.flux"
    timing, pulse = "cal.illuminator.timing", "cal.illuminator.pulse"
    xyzls, chains = list(XYZLS), list(ILL_CHAINS)
    ran = [c for c in chains if runs.json(c)]
    point, profiles = "sources.point-source", "sources.emission-profiles"
    iso, targets = "sources.isotropic-to-plane", "sources.targets"
    p = lambda x, f=".2f": num(x, f, 100, " %")
    rows = [
        (
            "Positions and beam directions (IL-01/09), limit 0.5 m",
            "validation plan values",
            "largest position difference "
            + num(biggest(runs, [geo], "position_max_abs_diff_m"), ".2f", unit=" m"),
            [geo],
        ),
        (
            "Flux against distance: cone edge and uniformity (IL-02/08)",
            "analytic",
            (
                "no photon outside the cone"
                if val(runs, flux, "cone_edge_excess_max") <= 0
                else "cone edge excess "
                + num(val(runs, flux, "cone_edge_excess_max"), ".1e")
            ),
            [flux],
        ),
        (
            "Arrival time distance / c (IL-05)",
            "analytic",
            "max. deviation "
            + num(val(runs, timing, "arrival_max_abs_deviation_ns"), "g", unit=" ns"),
            [timing],
        ),
        (
            "Pulse jitter 0.25 ns and 2 ns width (IL-06)",
            "analytic",
            "largest moment difference "
            + p(biggest(runs, [pulse], "normalised_deviation$"), ".3f"),
            [pulse],
        ),
        (
            "Photons and camera p.e. at three distances (IL-04), limit 1 %",
            "LightEmission xyzls",
            "largest p.e. difference "
            + p(biggest(runs, xyzls, "camera_pe_ratio$", 1.0), ".1f"),
            xyzls,
        ),
        (
            "Camera image through simtools (IL-03/04/07/10)",
            "LightEmission chain",
            "p.e. "
            + p(biggest(runs, ran, "^pe_ratio$", 1.0))
            + ", centroid "
            + num(biggest(runs, ran, "centroid_._difference_deg$"), ".4f", unit="°")
            + ", D80 "
            + p(biggest(runs, ran, "^d80_relative_difference$")),
            chains,
        ),
        (
            "Point source at finite distance, emission and camera",
            "LightEmission xyzls",
            "photons "
            + pm(
                val(runs, point, "photon_ratio_accepted") - 1,
                stderr(runs, point, "photon_ratio_accepted"),
                ".1f",
            )
            + ", camera p.e. "
            + pm(
                val(runs, point, "camera_pe_ratio") - 1,
                stderr(runs, point, "camera_pe_ratio"),
                ".1f",
            ),
            [point],
        ),
        (
            "Source emission distributions and frames",
            "analytic",
            "smallest distribution p-value "
            + num(val(runs, profiles, "ks_min_pvalue"), ".3f"),
            [profiles],
        ),
        (
            "Isotropic and plane-wave light, target sampling",
            "analytic",
            "largest statistical deviation "
            + num(biggest(runs, [iso, targets], "pull"), ".1f", unit=" σ"),
            [iso, targets],
        ),
    ]
    cids = [c for r in rows for c in r[3]]
    lines = [
        "# Ground illuminators",
        "",
        (
            "Scope: the ILLN-01/02 and ILLS-01 to 04 light sources on the ground, at distances of up "
            "to about 1.1 km (2.3 km in the distance scan): geometry, flux, timing and camera images. LightEmission is the "
            "light-source package of sim_telarray."
        ),
        "",
        "## Summary",
        "",
        *summary(page, runs, rows),
        "",
        "## Geometry",
        "",
    ]
    if _fig_positions(runs, fig):
        lines += [
            "![Illuminator positions](figures/illuminator_positions.png)",
            "",
            (
                "Circles: illuminators; crosses: target telescopes; plus: array centre. Only "
                "ILLN-01, ILLN-02 and ILLS-01 positions are compared with a reference value."
            ),
            "",
        ]
    lines += ["## Flux and timing", ""]
    if _fig_flux(runs, fig):
        lines += [
            "![Flux against distance](figures/illuminator_flux.png)",
            "",
            (
                "Geometric flux only, no extinction. Error bars: 90 % interval from counting "
                "statistics; shaded: 1 %, for orientation. The test applies exact checks of the "
                "emission cone; the plan limit of 10⁻⁴ on the counted flux is not applied (largest "
                f"counted difference {_flux_largest(runs):.0e}). Extinction over the horizontal "
                "light path (IL-02) is not tested."
            ),
            "",
        ]
    lines += [
        "## Comparison with LightEmission xyzls",
        "",
        (
            "Isotropic source, 300 nm, telescope pointed at the illuminator; distance halved, "
            "nominal and doubled. LST camera at both sites."
        ),
        "",
    ]
    if _fig_xyzls(runs, fig):
        lines += [
            "![Against xyzls](figures/illuminator_xyzls.png)",
            "",
            (
                "Differences obdeect − xyzls (time: against an exact bent-ray integral, not "
                "against xyzls). Error bars: 90 % interval. Several points are inconclusive: "
                "the statistical error exceeds a quarter of the limit."
            ),
            "",
        ]
    lines += [
        "## Camera images through simtools",
        "",
        (
            "Model 7.0.0, obdeect emission against LightEmission, both followed by sim_telarray "
            f"optics and camera; {_ref_events(runs)} events."
        ),
        "",
    ]
    if _fig_ill_chains(runs, fig):
        pix = [
            (
                ILL_CHAINS[c].replace("\n", " "),
                f"{runs.json(c, 'details').get('pixels_recorded_only', {}).get('image_reduced_chi2', float('nan')):.0f}",
            )
            for c in ran
            if runs.json(c, "details").get("pixels_recorded_only")
        ]
        lines += [
            "![Image differences](figures/illuminator_chains.png)",
            "",
            (
                "Error bars: 90 % interval, often smaller than the symbols (ILLN-01 to MSTN-02: "
                "from the scatter of 8 instrument seeds). Shaded: accepted range."
            ),
            "",
            "Pixel-by-pixel reduced χ² (not judged): "
            + "; ".join(f"{n} {v}" for n, v in pix)
            + ".",
            (
                "Individual pixels differ far beyond statistics; total p.e., centroid and image "
                "size show no exceedance of their limits. The test code attributes this to different mirror-misalignment "
                "realisations of the two simulations and quotes a sim_telarray-against-itself "
                "check of similar size; that check is not part of this run."
            ),
            "",
        ]
    error = [c for c in chains if runs.result(c).get("status") == "ERROR"]
    if error:
        lines += [
            (
                f"Not completed: `{'`, `'.join(error)}`. The comparison step found no "
                "telescope with p.e. in both samples. A known, unfixed sim_telarray "
                "LightEmission bug (limit for near-horizontal light) affects the ILLS-04 "
                "geometry; this run does not show that it causes the empty sample."
            ),
            "",
        ]
    lines += reliability(runs, cids) + source_lines(runs)
    write_page(page, lines)
    return (
        "Ground illuminators",
        "calibration/illuminators.md",
        status_line(runs, cids),
    )


# ------------------------------------------------ lidar, laser, muon light

LIDAR = (
    ("cal.lidar.rldn-01", "rldn-vertical", "RLDN, vertical"),
    ("cal.lidar.rldn-01", "rldn-20deg", "RLDN, 20°"),
    ("propagation.upward-lidar", "up-100m", "20°, at 100 m"),
    ("propagation.upward-lidar", "up-1km", "20°, at 1 km"),
    ("propagation.upward-lidar", "down-100m", "downward, at 100 m"),
)


def _fig_lidar(runs, out):
    """Upward profiles on a logarithmic time axis, the short downward one on its own."""
    fig, axes = plt.subplots(
        2,
        2,
        figsize=(7.8, 5.4),
        squeeze=False,
        layout="constrained",
        width_ratios=[2.6, 1],
        sharey="row",
    )
    start = None
    drawn = False
    for (cid, key, label), color, marker, shift in zip(
        LIDAR, FIVE, MARKERS, np.linspace(0.94, 1.06, 5), strict=True
    ):
        config = runs.json(cid, "details").get("configurations", {}).get(key)
        if not config:
            continue
        edges = np.array(config["edges_ns"])
        t = 0.5 * (edges[1:] + edges[:-1])
        obd = np.array(config["bins_obdeect"])
        ref = np.array(config["bins_reference"])
        used = np.array(config["bins_used"], dtype=int)
        column = 1 if key.startswith("down") else 0
        if column:
            start = edges[0]
            x = x_pull = t[used] - start
        else:
            x, x_pull = t[used], t[used] * shift
        axes[0, column].plot(x, ref[used], "-", color=color, lw=1)
        axes[0, column].plot(x, obd[used], marker, color=color, ms=4.5, label=label)
        axes[1, column].plot(x_pull, config["bins_pulls"], marker, color=color, ms=3.5)
        drawn = True
    if not drawn:
        plt.close(fig)
        return False
    axes[0, 0].set_yscale("log")
    for axis in axes[:, 0]:
        axis.set_xscale("log")
    axes[1, 0].set_xlim(axes[0, 0].get_xlim())
    for axis in axes[1]:
        band(axis, 4)
        axis.set_ylim(-5, 5)
    axes[0, 0].set_ylabel("Scattered fraction per time bin\n(line: analytic)")
    axes[1, 0].set_ylabel("obdeect − analytic\n(standard errors)")
    axes[1, 0].set_xlabel("Arrival time (ns)")
    if start is not None:
        axes[1, 1].set_xlabel(f"Arrival time − {start / 1000:g} µs (ns)")
    fig.legend(loc="outside upper center", ncols=3, fontsize=8)
    save(fig, out / "lidar_profiles.png")
    return True


def _lidar(runs, out):
    page = out / "calibration" / "lidar.md"
    fig = out / "calibration" / "figures"
    rldn, up = "cal.lidar.rldn-01", "propagation.upward-lidar"
    scat, laser = "sources.laser-beam-scattered", "sources.laser-beam"
    sat, scan = "sources.satellite-laser", "sources.beam-scan"
    ring, ground, track = (
        "cal.muon.ring-yield",
        "sources.ground-muon",
        "sources.muon-track",
    )
    p = lambda x, f=".2f": num(x, f, 100, " %")
    rows = [
        (
            "Raman lidar position: scattered yield and time profile (LAS-02)",
            "analytic integral",
            "yield deviation up to "
            + num(biggest(runs, [rldn], "yield_pull"), ".1f", unit=" σ"),
            [rldn],
        ),
        (
            "Upward laser, three viewing geometries (LAS-01)",
            "analytic integral",
            "yield deviation up to "
            + num(biggest(runs, [up], "yield_pull"), ".1f", unit=" σ"),
            [up],
        ),
        (
            "Scattered laser light: yield, angles, emission altitude (LAS-01)",
            "analytic integral",
            "yield "
            + p(val(runs, scat, "scattered_yield_ratio") - 1, "+.3f")
            + ", altitude "
            + pm(
                val(runs, scat, "altitude_mean_delta_m"),
                stderr(runs, scat, "altitude_mean_delta_m"),
                ".2f",
                1,
                " m",
            ),
            [scat],
        ),
        (
            "Laser pulse: entry point, direction, photon number",
            "LightEmission ls-beam",
            "entry offset "
            + num(val(runs, laser, "fov_entry_offset_m"), ".2f", 1000, " mm"),
            [laser],
        ),
        (
            "Satellite laser geometry and timing",
            "analytic",
            "time error "
            + num(val(runs, sat, "arrival_time_error_ns"), ".3f", unit=" ns"),
            [sat],
        ),
        (
            "Beam scan, emission only",
            "LightEmission xyls",
            "photon ratio − 1 = " + num(val(runs, scan, "photon_ratio") - 1, ".1g"),
            [scan],
        ),
        (
            "Muon Cherenkov yield on the telescope (MU-01), limit 2 %",
            "analytic Frank–Tamm",
            "yield "
            + pm(
                val(runs, ring, "yield_relative_difference"),
                stderr(runs, ring, "yield_relative_difference"),
            ),
            [ring],
        ),
        (
            "Muon track: yield, angle, spectrum, time, camera p.e.",
            "analytic, fake-muon",
            "camera p.e. "
            + pm(
                val(runs, track, "camera_pe_ratio") - 1,
                stderr(runs, track, "camera_pe_ratio"),
                ".1f",
            ),
            [track],
        ),
        (
            "Line and point sources near the telescope",
            "analytic",
            "largest statistical deviation "
            + num(biggest(runs, [ground], "pull$"), ".1f", unit=" σ"),
            [ground],
        ),
    ]
    cids = [c for r in rows for c in r[3]]
    lines = [
        "# Lidar, laser and muon light",
        "",
        (
            "Scope: light scattered from laser beams (Raman lidar, upward and satellite lasers) and "
            "muon light as a calibration source. Scattering is single and plane-parallel."
        ),
        "",
        "## Summary",
        "",
        *summary(page, runs, rows),
        "",
        "## Time profile of scattered laser light",
        "",
    ]
    if _fig_lidar(runs, fig):
        lines += [
            "![Lidar time profiles](figures/lidar_profiles.png)",
            "",
            (
                "Shaded: accepted range of ±4 standard errors per bin. The reference is a "
                "numerical integral of the same scattering and transmission tables: it tests the "
                "sampling, not the atmospheric physics. Transmission through the north table "
                "(RLDN) or a test table (others)."
            ),
            "",
        ]
    lines += [
        "## Limits of the tests",
        "",
        (
            "- No lidar test compares with a measurement. The laser pulse entry is compared with "
            "LightEmission `ls-beam`; its scattering model differs, so scattered light is not compared."
        ),
        (
            f"- Scattered laser light: the altitude comparison is {runs.outcome(scat)} against its "
            "1 m limit."
        ),
        *_stage_note(runs, "Beam scan", scan),
        (
            "- Muon yield is at the telescope aperture; optical efficiency and ring images are not "
            "included."
        ),
        "",
    ]
    lines += reliability(runs, cids) + source_lines(runs)
    write_page(page, lines)
    return (
        "Lidar, laser and muon light",
        "calibration/lidar.md",
        status_line(runs, cids),
    )


def build(runs, out):
    return [_flashers(runs, out), _illuminators(runs, out), _lidar(runs, out)]
