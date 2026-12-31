"""MST camera page: pedestals, single photo-electrons, linearity, flasher and timing."""

import re

import matplotlib.pyplot as plt
import numpy as np

from .common import BAND, INK, MODEL, OBD, SIM, link, save
from .mst import Page, chunk_arrays, grep, number

TOOLS = (("sim", "sim_telarray", SIM, "o"), ("native", "obdeect", OBD, "s"))


def band(ax, limit, ylabel, xlabel=None):
    """Difference panel with the accepted band."""
    ax.axhspan(-limit, limit, color=BAND, alpha=0.10, lw=0)
    ax.axhline(0, color=MODEL, lw=0.8)
    ax.set_ylabel(ylabel)
    if xlabel:
        ax.set_xlabel(xlabel)


def pedestals(page):
    camera, runs = page.camera, page.runs
    case = f"camera.pedestal-nsb-{camera.tag}-8.0.0"
    levels = (("off", 0), ("nsb1", 1), ("nsb3", 3), ("nsb10", 10))
    m = runs.json(case)
    errors = [] if m else page.chunk_errors(case)
    log, stopped = "", None
    if errors:
        found = re.search(r"ped-nsb(\d+)-sim", errors[0][1])
        stopped = found.group(1) if found else None
        path = next(
            iter(sorted(errors[0][0].rglob(f"ped-nsb{stopped}-sim/sim_telarray.log"))),
            None,
        )
        log = grep(path, r"No pixels enabled for trigger")
    events = runs.json(case, "details").get("events")
    page.section(
        "Pedestals under night-sky background",
        "Forced readout of the camera without light and with night-sky background at multiples "
        "of the nominal rate" + (f", {events} events per level." if m else "."),
    )
    if not m:
        page.row(
            "Pedestal mean and rms, all night-sky levels",
            "no result",
            "±0.5 ADC, ±2 %",
            page.error_outcome(case),
        )
        if errors:
            page.text(
                f"**The test produced no result.** All {len(errors)} parts of the run stopped in "
                f"sim_telarray at the {stopped} × nominal level. Its log states:",
                "",
                f"    {log}",
                "    Check the nightsky backgrounds and current limits.",
                "",
                f"No level of this test, including those below {stopped} ×, was evaluated. "
                "The DC-coupled "
                "baseline rise with background (FC-CAM-02) is untested.",
            )
            page.finding(
                "**Pedestal test did not run:** sim_telarray had no pixel enabled for trigger "
                f"at {stopped} × nominal night-sky background; no pedestal result at any level."
            )
        page.source(
            "cases/camera/pedestal-nsb-8.0.0.json",
            "src/obdeect_validation/adapters/camera_stimuli.py",
        )
        return
    for tag, factor in levels:
        name = "without background" if factor == 0 else f"{factor} × nominal background"
        page.metric(
            case,
            f"pedestal_{tag}_mean_diff_adc",
            f"Pedestal mean, {name}",
            "ADC",
            group="pedestal mean",
        )
        page.metric(
            case,
            f"pedestal_{tag}_rms_ratio_minus_one",
            f"Pedestal rms, {name}",
            group="pedestal rms",
        )
    for _, factor in levels[1:]:
        page.metric(
            case,
            f"ac_residual_native_nsb{factor}_adc",
            f"obdeect baseline shift at {factor} × background (AC coupling)",
            "ADC",
            accepted="0 ± 0.5 ADC counts",
            reliability=False,
        )
    x = [f for _, f in levels]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2))
    for side, name, color, marker in TOOLS:
        axes[0].plot(
            x,
            [m[f"pedestal_{t}_rms_{side}_adc"] for t, _ in levels],
            color=color,
            marker=marker,
            label=name,
            mfc="white" if side == "native" else color,
        )
    axes[0].set_ylabel("Pedestal rms (ADC counts)")
    axes[0].set_xlabel("Night-sky rate (× nominal)")
    axes[0].legend()
    for ax, key, factor, limit, ylabel in (
        (axes[1], "rms_ratio_minus_one", 100, 2.0, "rms: obdeect − sim_telarray (%)"),
        (axes[2], "mean_diff_adc", 1, 0.5, "mean: obdeect − sim_telarray (ADC)"),
    ):
        ax.errorbar(
            x,
            [factor * m[f"pedestal_{t}_{key}"] for t, _ in levels],
            yerr=[factor * m[f"pedestal_{t}_{key}_se"] for t, _ in levels],
            fmt="o",
            color=INK,
            ms=3.5,
        )
        ax.set_ylim(-1.4 * limit, 1.4 * limit)
        band(ax, limit, ylabel, "Night-sky rate (× nominal)")
    fig.tight_layout()
    save(fig, page.figures / "pedestal.png")
    page.figure("pedestal.png", "Pedestal rms and differences against background rate")
    page.text(
        f"- Pedestal rms rises from {m['pedestal_off_rms_sim_adc']:.1f} to "
        f"{m['pedestal_nsb10_rms_sim_adc']:.1f} ADC counts (sim_telarray) between no and "
        "10 × nominal background."
    )
    page.source(
        "cases/camera/pedestal-nsb-8.0.0.json",
        "src/obdeect_validation/adapters/camera_stimuli.py",
    )


def single_pe(page):
    camera, runs = page.camera, page.runs
    case = f"camera.single-pe-{camera.tag}-8.0.0"
    m = runs.json(case)
    page.section(
        "Single photo-electron response",
        f"Uniform light of {number(m.get('spe_pe_per_pixel_sim'), 2)} photo-electrons per "
        f"pixel, {m.get('spe_charge_bias_n')} events, high gain.",
    )
    page.metric(case, "spe_charge_bias", "Mean integrated charge")
    page.metric(
        case,
        "spe_spectrum_holm_min_p",
        "Charge spectrum: smallest p-value of the distribution test",
        "raw",
        "≥ 0.001",
    )
    page.metric(
        case, "spe_gain_rel_diff", "Gain from a two-Gaussian fit of the spectrum"
    )
    page.metric(case, "spe_photostat_rel_diff", "Gain from photon statistics")
    page.row(
        "Fitted gain, sim_telarray and obdeect (measured 56–58 ADC counts)"
        if camera.name == "NectarCam"
        else "Fitted gain, sim_telarray and obdeect",
        f"{number(m.get('spe_gain_sim_adc'), 4)} and {number(m.get('spe_gain_native_adc'), 4)} "
        "ADC counts per photo-electron",
        "no limit",
        "reported, no limit",
    )
    data = chunk_arrays(runs, case)
    if data:
        low, high = np.percentile(data["q_sim"], [0.05, 99.9])
        # integer bin width: the charges are sums of integer ADC samples
        width = max(1, round((high - low) / 100))
        edges = np.arange(np.floor(low) - 0.5, high + width, width)
        centre = 0.5 * (edges[1:] + edges[:-1])
        counts = {side: np.histogram(data[f"q_{side}"], edges)[0] for side, *_ in TOOLS}
        keep = counts["sim"] > 200
        ratio = np.where(
            keep, 100 * (counts["native"] / np.maximum(counts["sim"], 1) - 1), np.nan
        )
        error = 100 * np.sqrt(2 / np.maximum(counts["sim"], 1))
        fig, (top, low_ax) = plt.subplots(
            2, 1, figsize=(6.6, 4.8), sharex=True, height_ratios=[2.6, 1.4]
        )
        for side, name, color, _ in TOOLS:
            top.step(
                centre,
                counts[side],
                color=color,
                where="mid",
                label=name,
                lw=2.2 if side == "sim" else 1.0,
            )
        top.set_yscale("log")
        top.set_ylabel("Pixel events per bin")
        top.legend()
        low_ax.errorbar(
            centre[keep],
            ratio[keep],
            yerr=error[keep],
            fmt="o",
            ms=2,
            lw=0.7,
            color=INK,
        )
        low_ax.axhline(0, color=MODEL, lw=0.8)
        low_ax.set_ylim(-25, 25)
        low_ax.set_ylabel("obdeect / sim_telarray\n− 1 (%)", fontsize=8.5)
        low_ax.set_xlabel("Integrated charge (ADC counts)")
        save(fig, page.figures / "single-pe.png")
        page.figure("single-pe.png", "Charge spectrum of the single photo-electron run")
    limits = (
        "Lower panel: bins with more than 200 entries, approximate counting errors."
    )
    if page.check(case, "spe_gain_rel_diff").get("status") == "UNDERPOWERED":
        limits = (
            "Limits of the test: the charge integrated over the readout window shows one "
            "broad distribution without a separate single photo-electron peak. The "
            "two-Gaussian gain fit is weakly constrained and its gains are not a measurement. "
        ) + limits
    page.text(limits)
    if page.check(case, "spe_charge_bias").get("status") == "FAIL":
        page.finding(
            f"**Single photo-electron charge differs:** obdeect is "
            f"{100 * page.value(case, 'spe_charge_bias'):+.2f} % from sim_telarray (accepted "
            "± 1 %). Cause not investigated."
        )
    page.source(
        "cases/camera/single-pe-8.0.0.json",
        "src/obdeect_validation/adapters/camera_methods.py",
    )


def linearity(page):
    camera, runs = page.camera, page.runs
    case = f"camera.linearity-{camera.tag}-8.0.0"
    m = runs.json(case)
    levels = [1, 10, 100, 1000]
    page.section(
        "Linearity, gain channels and intensity resolution",
        "Flat-field flashes of 1, 10, 100 and 1000 photo-electrons per pixel, "
        f"{m.get('lin1000_charge_bias_n')} events each, read out with a forced trigger. "
        "Intensity resolution: rms over mean of the summed camera charge per event. Each row "
        "gives the level with the worst result.",
    )
    worst = {
        "lin_charge_bias_worst": "Integrated charge",
        "lin_resolution_rel_worst": "Intensity resolution (relative)",
        "lin_switch_fraction_diff_worst": "Fraction of pixels switched to low gain",
    }
    for metric, label in worst.items():
        if camera.name == "FlashCam" and "switch" in metric:
            continue
        level = m.get(f"{metric}_level")
        name = f"{label}, at {level:g} p.e. per pixel" if level else label
        page.metric(case, metric, name, group=label.lower())
    page.metric(
        case, "tf_dev_diff", "Deviation of the transfer function from a straight line"
    )
    if camera.name == "NectarCam":
        ratio = f"nectarcam.cam.hg-lg-ratio-{camera.tag}"
        page.metric(ratio, "hg_lg_ratio_rel_diff", "High-gain to low-gain charge ratio")
        r = runs.json(ratio)
        page.row(
            "High-gain to low-gain ratio, sim_telarray and obdeect (measured 13.1)",
            f"{number(r.get('hg_lg_ratio_sim'), 4)} and {number(r.get('hg_lg_ratio_native'), 4)}",
            "no limit",
            "reported, no limit",
        )
        page.row(
            "High-gain samples at 4095 counts in one tool only (100 and 1000 photo-electrons)",
            f"{m.get('lin100_clip_mismatch')} and {m.get('lin1000_clip_mismatch')}",
            "no limit applied (plan: exact)",
            "reported, no limit",
        )
        data = chunk_arrays(runs, case)
        if "lin100__hg_clipped_sim" in data:
            page.row(
                "Pixel events with clipped high gain, sim_telarray / obdeect (100 and 1000 "
                "photo-electrons)",
                " and ".join(
                    " / ".join(
                        f"{100 * data[f'lin{v}__hg_clipped_{side}'].mean():.1f} %"
                        for side, *_ in TOOLS
                    )
                    for v in (100, 1000)
                ),
                "no limit",
                "reported, no limit",
            )
        if page.check(ratio, "hg_lg_ratio_rel_diff").get("status") == "FAIL":
            page.finding(
                "**High-gain to low-gain ratio differs:** "
                f"{100 * page.value(ratio, 'hg_lg_ratio_rel_diff'):+.2f} %."
            )
        for label in (
            "Linearity and timing against front-end board measurements",
            "Linearity ranges of the requirement (high gain 0.04–400, low gain 20–3000 p.e.)",
            "Single-pixel time resolution against intensity (requirement < 1 ns)",
        ):
            page.row(label, "not implemented", "", "not run")
    else:
        page.row(
            "Clipping at the 16-bit limit (65535 counts)",
            "not reached and not compared",
            "exact",
            "not run",
        )
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.2))
    axes[0].errorbar(
        levels,
        [100 * m[f"lin{v}_charge_bias"] for v in levels],
        yerr=[100 * m[f"lin{v}_charge_bias_se"] for v in levels],
        fmt="o-",
        color=INK,
        ms=3.5,
    )
    axes[0].set_ylim(-2.5, 2.5)
    band(axes[0], 1.0, "Charge: obdeect − sim_telarray (%)")
    for side, name, color, marker in TOOLS:
        axes[1].plot(
            levels,
            [100 * m[f"lin{v}_resolution_{side}"] for v in levels],
            color=color,
            marker=marker,
            label=name,
            mfc="white" if side == "native" else color,
        )
    axes[1].set_yscale("log")
    axes[1].set_ylabel("Intensity resolution (%)")
    axes[1].legend()
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel("Photo-electrons per pixel")
    fig.tight_layout()
    save(fig, page.figures / "linearity.png")
    page.figure("linearity.png", "Charge difference and intensity resolution")
    times = [
        m[f"lin{v}_trigger_time_diff_ns"]
        for v in levels
        if f"lin{v}_trigger_time_diff_ns" in m
    ]
    if times:
        page.text(
            "- No trigger time is tested here. The readout reference times recorded for the "
            f"forced readout differ by {min(times):.1f}–{max(times):.1f} ns between the tools. "
            "Whether both readout windows cover the same part of the pulse was not checked."
        )
    failed = [
        (label, metric)
        for metric, label in worst.items()
        if page.check(case, metric).get("status") == "FAIL"
    ]
    for label, metric in failed:
        extra = ""
        if metric == "lin_charge_bias_worst":
            over = [v for v in levels if abs(m[f"lin{v}_charge_bias"]) > 0.01]
            extra = (
                " Levels beyond ±1 %: "
                + ", ".join(
                    f"{v} ({100 * m[f'lin{v}_charge_bias']:+.1f} %)" for v in over
                )
                + " photo-electrons."
            )
        page.finding(
            f"**{label} differs:** {100 * m[metric]:+.1f} % (obdeect relative to sim_telarray) "
            f"at {m[metric + '_level']:g} photo-electrons.{extra}"
        )
    res = [100 * m[f"lin{v}_resolution_rel_diff"] for v in levels]
    page.text(
        f"- The obdeect intensity resolution differs from that of sim_telarray by {min(res):+.0f} "
        f"to {max(res):+.0f} % over the four intensities. The self-comparison of this test "
        "compares one sim_telarray run with itself, so the difference between two independent "
        "sim_telarray runs is not known. Cause not investigated."
    )
    page.source(
        "cases/camera/linearity-8.0.0.json",
        "src/obdeect_validation/adapters/camera_event_data.py",
    )


def flasher(page):
    camera, runs, tag = page.camera, page.runs, page.camera.tag
    case = f"camera.flasher-{tag}-8.0.0"
    page.section(
        "Flasher and flat-field response",
        "Same photons on the camera in both tools: a flasher run of "
        f"{runs.json(case).get('events_reference')} events, and the response to the flat-field "
        "calibration light.",
    )
    for metric, label in (
        ("pe_bias", "Flasher: photo-electrons"),
        ("charge_bias", "Flasher: integrated charge"),
        ("pulse_fwhm_bias", "Flasher: pulse width (FWHM)"),
        ("pixel_zero_mismatch", "Flasher: pixels without signal in one tool only"),
        ("event_count_delta", "Flasher: difference in event count"),
    ):
        unit = "n" if ("mismatch" in metric or "delta" in metric) else "%"
        page.metric(case, metric, label, unit, group="flasher response")
    response = f"cal.flasher.response-{tag}"
    page.metric(
        response,
        "lin_charge_bias_worst",
        "Flat-field light: integrated charge, worst intensity",
    )
    if page.check(response, "lin_charge_bias_worst").get("status") == "FAIL":
        page.finding(
            f"**Charge response to flat-field calibration light differs:** "
            f"{100 * page.value(response, 'lin_charge_bias_worst'):+.2f} % (accepted ± 1 %)."
        )
    if camera.name == "NectarCam":
        ff = f"nectarcam.cam.flatfield-coefficients-{tag}-8.0.0"
        page.metric(
            ff, "ff_coefficient_mean_diff", "Flat-field coefficients: mean", "frac"
        )
        page.metric(ff, "ff_coefficient_rms_rel", "Flat-field coefficients: spread")
        page.metric(
            ff,
            "ff_coefficient_ad_p",
            "Flat-field coefficients: p-value of the distribution test",
            "raw",
            "≥ 0.001",
        )
        flat = f"camera.pixel-flat-{tag}-8.0.0"
        page.metric(flat, "pixel_spread_rel_diff", "Pixel-to-pixel charge spread")
        p = runs.json(flat)
        page.row(
            "Pixel-to-pixel spread, sim_telarray and obdeect (measured coefficient spread 2 %)",
            f"{100 * p.get('pixel_spread_sim', np.nan):.2f} % and "
            f"{100 * p.get('pixel_spread_native', np.nan):.2f} %",
            "no limit",
            "reported, no limit",
        )
        page.source(
            "cases/camera/flatfield-coefficients-8.0.0.json",
            "cases/camera/pixel-flat-8.0.0.json",
        )
    if camera.name == "NectarCam":
        page.text(
            "The implementation of the distribution test reports no p-value above 0.25."
        )
    page.source("cases/camera/flasher-8.0.0.json", "cases/cal/flasher-response.json")


def flashcam_timing(page):
    runs, tag = page.runs, page.camera.tag
    page.section(
        "Sampling and pixel timing",
        "250 MHz sampling of the pulse, per-pixel transit-time offsets and the arrival time of "
        "flashes of 5 to 200 photo-electrons.",
    )
    sampling = f"flashcam.cam.pulse-sampling-{tag}-8.0.0"
    page.metric(
        sampling,
        "sample_residual_rel_max",
        "Samples against the model pulse table, largest relative residual",
        "raw",
        "≤ 1e-6",
        reliability=False,
    )
    for stem, label in (
        ("time-offsets", "Transit-time offsets"),
        ("transit-compensation", "Offsets after compensation"),
    ):
        case = f"flashcam.cam.{stem}-{tag}-8.0.0"
        page.metric(case, "offset_mean_diff_ns", f"{label}: mean", "ns")
        page.metric(case, "offset_rms_rel", f"{label}: spread")
        page.metric(
            case,
            "offset_ad_p",
            f"{label}: p-value of the distribution test",
            "raw",
            "≥ 0.001",
        )
    page.text("The distribution tests report no p-value above 0.25.", "")
    peak = f"flashcam.cam.peak-time-{tag}-8.0.0"
    page.metric(
        peak, "peak_time_mean_diff_ns", "Peak time of the highest sample: mean", "ns"
    )
    page.metric(peak, "peak_time_rms_rel", "Peak time of the highest sample: rms")
    page.metric(peak, "fit_time_mean_diff_ns", "Pulse-fit time: mean", "ns")
    page.metric(peak, "fit_time_rms_rel", "Pulse-fit time: rms")
    levels = runs.json(peak, "details").get("levels", {})
    if levels:
        x = [r["level_pe"] for r in levels["fit_mean"]]
        fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.2))
        for key, name, marker, line in (
            ("peak_rms", "highest sample", "o", "-"),
            ("fit_rms", "pulse fit", "^", "--"),
        ):
            for side, tool, color in (
                ("sim", "sim_telarray", SIM),
                ("native", "obdeect", OBD),
            ):
                axes[0].plot(
                    x,
                    [r[f"rms_{side}_ns"] for r in levels[key]],
                    color=color,
                    marker=marker,
                    ls=line,
                    label=f"{tool}, {name}",
                )
        axes[0].set_ylabel("Time spread (ns, rms)")
        axes[0].set_ylim(top=axes[0].get_ylim()[1] + 0.2)
        axes[0].legend(fontsize=7.5, loc="upper right")
        for key, name, marker, shift in (
            ("peak_mean", "highest sample", "o", 0.96),
            ("fit_mean", "pulse fit", "^", 1.04),
        ):
            axes[1].errorbar(
                [shift * v for v in x],
                [r["value"] for r in levels[key]],
                yerr=[r["se"] for r in levels[key]],
                fmt=marker,
                color=INK,
                mfc="white" if marker == "^" else INK,
                ms=4,
                label=name,
            )
        axes[1].set_ylim(-0.17, 0.17)
        band(axes[1], 0.1, "Mean time: obdeect − sim_telarray (ns)")
        axes[1].legend(fontsize=8)
        for ax in axes:
            ax.set_xscale("log")
            ax.set_xlabel("Photo-electrons per pixel")
        fig.tight_layout()
        save(fig, page.figures / "peak-time.png")
        page.figure("peak-time.png", "Arrival-time spread and mean difference")
    page.source(
        "cases/camera/pulse-sampling-8.0.0.json",
        "cases/camera/time-offsets-8.0.0.json",
        "cases/camera/transit-compensation-8.0.0.json",
        "cases/camera/peak-time-8.0.0.json",
    )


def inputs_elsewhere(page):
    """Tests of this camera that are reported with the atmosphere or calibration subjects."""
    camera, tag = page.camera, page.camera.tag
    low = camera.name.lower()
    page.section(
        "Night-sky and calibration-source inputs",
        "Tests with this telescope or camera that belong to the atmosphere and calibration "
        "reports. Outcome only; not counted on this page.",
        header=("Test", "Result"),
    )
    tests = [
        (
            f"site.nsb.spectral-folding-{tag}",
            "Night-sky spectrum folded with the efficiency",
        ),
        (f"site.nsb.pixel-rate-{tag}", "Night-sky rate per pixel"),
        (f"site.nsb.dark-moon-{tag}", "Night-sky rate with moon"),
        (f"site.nsb.zenith-{tag}", "Night-sky rate against zenith angle"),
        (f"cal.flasher.emission-{low}", "Flasher emission"),
        (f"cal.flasher.photons-{low}", "Flasher photon numbers"),
        (f"cal.flasher.blocked-{low}", "Flasher with blocked dish"),
        (
            f"sources.simtools-flasher-chain-{low}",
            "Flasher simulation chain of simtools",
        ),
    ]
    if camera.name == "NectarCam":
        tests.append((f"cal.flasher.lightfront-{low}", "Flat-field light front shape"))
    for case, label in tests:
        page.sections[-1]["rows"].append((label, page.runs.outcome(case)))
    page.text(
        "Sources: "
        + ", ".join(
            link(page.path, f"cases/{p}")
            for p in ("site/nsb-spectral-folding.json", "cal/flasher-emission.json")
        )
        + "."
    )


def build(runs, out, camera):
    page = Page(runs, out, camera, "camera.md", f"MST {camera.name}: camera")
    page.scope = [
        (
            f"Camera of {camera.tel} ({camera.model}), simulation models 8.0.0. obdeect camera "
            "simulation against sim_telarray with the optics bypassed: both receive the same "
            "photons. The random noise is drawn independently in the two tools."
        ),
    ]
    single_pe(page)
    pedestals(page)
    linearity(page)
    flasher(page)
    if camera.name == "FlashCam":
        flashcam_timing(page)
    inputs_elsewhere(page)
    return page.write()
