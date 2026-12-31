"""MST trigger page."""

import matplotlib.pyplot as plt
import numpy as np

from .common import INK, OBD, SIM, save
from .mst import Page, chunk_arrays, number
from .mst_camera import TOOLS, band


def binomial(k, n):
    """Fraction and its binomial standard error."""
    p = k / n
    return p, np.sqrt(np.maximum(p * (1 - p), 0) / n)


def turnon_figure(page, name, x, sim, native, diff, error, xlabel):
    fig, (top, low) = plt.subplots(
        2, 1, figsize=(6.2, 4.6), sharex=True, height_ratios=[2.4, 1.4]
    )
    top.plot(x, sim, color=SIM, marker="o", label="sim_telarray")
    top.plot(x, native, color=OBD, marker="s", mfc="white", label="obdeect")
    top.set_ylabel("Fraction of triggered events")
    top.set_ylim(-0.03, 1.05)
    top.legend(loc="upper left")
    low.errorbar(x, diff, yerr=error, fmt="o", color=INK, ms=3.5)
    band(low, 0.02, "obdeect − sim_telarray", xlabel)
    span = max(0.035, 1.15 * np.max(np.abs(diff) + error))
    low.set_ylim(-span, span)
    save(fig, page.figures / name)


def logic(page):
    camera, runs, tag = page.camera, page.runs, page.camera.tag
    nectar = camera.name == "NectarCam"
    page.section(
        "Trigger logic",
        (
            "Discriminator and majority logic (three neighbouring pixels)"
            if nectar
            else "Digital-sum arithmetic for three generations of parameters and nine-pixel patches"
        )
        + ", against a re-implementation of the sim_telarray algorithm and against the "
        "sim_telarray camera definition.",
    )
    kernel = (
        "nectarcam.trg.discriminator-kernel"
        if nectar
        else "flashcam.trg.digital-sum-kernel"
    )
    cases = runs.json(kernel).get("kernel_cases")
    page.metric(
        kernel,
        "kernel_mismatches",
        f"Trigger kernel: disagreeing decisions in {number(cases)} test inputs",
        "n",
        "0",
        reliability=False,
    )
    topology = f"camera.trigger-topology-{tag}-8.0.0"
    groups = runs.json(topology).get("topology_config_groups")
    for metric, label in (
        (
            "topology_unmatched_groups",
            f"Trigger groups not matching ({number(groups, 4)})",
        ),
        ("topology_uncovered_enabled_pixels", "Enabled pixels in no trigger group"),
        ("topology_enabled_flag_mismatches", "Pixels with different enabled flag"),
    ):
        page.metric(topology, metric, label, "n", "0", reliability=False)
    if nectar:
        case = f"nectarcam.trg.variations-{tag}"
        page.row(
            "Spread of discriminator thresholds and amplitudes between pixels",
            "not implemented (realised values not accessible)",
            "",
            "not run",
        )
        page.source("cases/nectarcam/nectarcam.trg.variations-mstn02.json")
    else:
        case = "flashcam.trg.current-limit"
        page.row(
            "Pixel current limit under bright starlight",
            "analytic rule only; obdeect is not compared",
            "exact",
            "not run",
        )
        page.text(
            "**The stored result of the current-limit test does not test obdeect:** the set of "
            "pixels disabled by obdeect is not accessible, and the test evaluates the rule "
            f"itself (recorded status: {runs.outcome(case)})."
        )
        page.finding(
            "**The pixel current limit (FC-TRG-07) is not tested for obdeect**; the run status "
            f"of the analytic rule is “{runs.outcome(case)}”."
        )
        page.source("cases/flashcam/flashcam.trg.current-limit.json")
    page.text(
        "",
        "The introduced error of the kernel test inverts one stored result; it checks the "
        "comparison, not the sensitivity to a changed trigger parameter.",
    )
    page.source(
        "cases/camera/trigger-kernels.json",
        "cases/camera/trigger-topology-8.0.0.json",
        "src/obdeect_validation/adapters/trigger_kernels.py",
    )


def group_turnon(page):
    camera, runs, tag = page.camera, page.runs, page.camera.tag
    nectar = camera.name == "NectarCam"
    case = (
        f"nectarcam.trg.turnon-3nn-{tag}-8.0.0"
        if nectar
        else f"flashcam.trg.turnon-patch-{tag}-8.0.0"
    )
    what = "three neighbouring pixels" if nectar else "one nine-pixel patch"
    page.section(
        "Turn-on of one trigger group",
        f"Light on {what}, night-sky background on, ten intensities, 20000 events each.",
    )
    page.metric(
        case,
        "trigger_fraction_diff_worst",
        "Triggered fraction, worst intensity",
        "frac",
        group="group turn-on fraction",
    )
    page.metric(
        case, "turnon_half_point_rel_diff", "Intensity of 50 % trigger probability"
    )
    points = runs.json(case, "details").get("points", [])
    if points:
        turnon_figure(
            page,
            "turnon-group.png",
            [p["pe"] for p in points],
            [p["fraction_sim"] for p in points],
            [p["fraction_native"] for p in points],
            np.array([p["fraction_diff"] for p in points]),
            np.array([p["fraction_diff_se"] for p in points]),
            "Photo-electrons per flashed pixel",
        )
        page.figure("turnon-group.png", "Turn-on curve of one trigger group")
        m = runs.json(case)
        page.text(
            f"- 50 % point: {m['turnon_half_point_pe_sim']:.2f} (sim_telarray) and "
            f"{m['turnon_half_point_pe_native']:.2f} photo-electrons (obdeect)."
        )
    if not nectar:
        measured = f"flashcam.trg.measured-efficiency-{tag}-8.0.0"
        page.row(
            "Trigger efficiency against the prototype measurement (< 5 %)",
            "measurement not available; tools compared only",
            "no limit",
            runs.outcome(measured),
        )
        page.source("cases/camera/turnon-measured-flashcam-8.0.0.json")
    page.source(
        "cases/camera/turnon-group-8.0.0.json",
        "src/obdeect_validation/adapters/trigger_group_turnon.py",
    )


def camera_turnon(page):
    runs, tag = page.runs, page.camera.tag
    case = f"camera.trigger-{tag}-8.0.0"
    page.section(
        "Turn-on of the whole camera",
        "Uniform flashes on all pixels without night-sky background, 2000 events per "
        "intensity.",
    )
    page.metric(
        case,
        "trigger_fraction_diff_worst",
        "Triggered fraction, worst intensity",
        "frac",
        group="whole-camera turn-on fraction",
    )
    data = chunk_arrays(runs, case)
    levels = sorted(int(k[1:-5]) for k in data if k.endswith("__ref"))
    if levels:
        n = np.array([len(data[f"i{v}__ref"]) for v in levels])
        sim = np.array([data[f"i{v}__ref"].sum() for v in levels]) / n
        native = np.array([data[f"i{v}__cand"].sum() for v in levels]) / n
        diff = native - sim
        error = np.array(
            [
                (
                    data[f"i{v}__cand"].astype(float) - data[f"i{v}__ref"].astype(float)
                ).std(ddof=1)
                for v in levels
            ]
        ) / np.sqrt(n)
        turnon_figure(
            page,
            "turnon-camera.png",
            levels,
            sim,
            native,
            diff,
            error,
            "Photons per pixel and flash",
        )
        page.figure("turnon-camera.png", "Turn-on curve of the whole camera")
        transition = int(np.sum((sim > 0.02) & (sim < 0.98)))
        page.text(
            f"- Only {transition} of {len(levels)} intensities lie in the transition region "
            "(2–98 %)."
        )
    if page.check(case, "trigger_fraction_diff_worst").get("status") == "UNDERPOWERED":
        need = page.value(case, "trigger_fraction_events_required")
        page.text(
            f"- Inconclusive: about {need:.0f} events per intensity would be needed."
        )
    page.source(
        "cases/camera/trigger-8.0.0.json",
        "src/obdeect_validation/adapters/camera_trigger.py",
    )


def bias_curve(page):
    camera, runs, tag = page.camera, page.runs, page.camera.tag
    nectar = camera.name == "NectarCam"
    case = (
        f"nectarcam.trg.bias-curve-{tag}"
        if nectar
        else f"flashcam.trg.bias-curve-{tag}"
    )
    name = (
        "Discriminator threshold (mV)" if nectar else "Digital-sum threshold (counts)"
    )
    details = runs.json(case, "details")
    page.section(
        "Accidental trigger rate from night-sky background",
        "Trigger rate without signal photons against threshold, nominal background, "
        f"{details.get('events')} events ({1000 * details.get('exposure_s', np.nan):g} ms "
        "exposure) per threshold.",
    )
    page.metric(
        case,
        "bias_worst_ratio_minus_1_x1",
        "Rate ratio, worst threshold",
        group="accidental trigger rate",
    )
    page.row(
        "Safe operating threshold (model: 28.6 mV)"
        if nectar
        else "Safe operating threshold (model: 55 counts)",
        "not obtained",
        "±1 %" if nectar else "same count",
        "not run",
    )
    if details:
        points = details["points"]
        x = [p["threshold"] for p in points]
        exposure = details["exposure_s"]
        fig, ax = plt.subplots(figsize=(6.2, 3.6))
        for key, label, color, marker, shift in (
            ("reference", "sim_telarray", SIM, "o", -0.08),
            ("native", "obdeect", OBD, "s", 0.08),
        ):
            count = np.array([p[key] for p in points], float)
            ax.errorbar(
                [v + shift for v in x],
                np.where(count > 0, count / exposure, np.nan),
                yerr=np.sqrt(count) / exposure,
                color=color,
                marker=marker,
                label=label,
                mfc="white" if key == "native" else color,
            )
        ax.set_yscale("log")
        ax.set_xlabel(name)
        ax.set_ylabel("Trigger rate (Hz)")
        ax.legend()
        save(fig, page.figures / "bias-curve.png")
        page.figure("bias-curve.png", "Accidental trigger rate against threshold")
        saturated = [
            f"{p['threshold']:g}"
            for p in points
            if p["native"] == p["reference"] == details["events"]
        ]
        if saturated:
            page.text(
                f"- At threshold {' and '.join(saturated)} every event triggered in both tools; "
                "these points carry no information."
            )
        last = points[-1]
        page.text(
            f"- At the highest threshold ({last['threshold']:g}) only {last['native']} "
            f"(obdeect) and {last['reference']} (sim_telarray) events triggered. This is below "
            f"the model threshold ({'28.6 mV' if nectar else '55 counts'}); rates at the "
            "operating point were not simulated."
        )
    item = page.check(case, "bias_worst_ratio_minus_1_x1")
    page.finding(
        f"The accidental trigger rate is inconclusive ({100 * item.get('actual', np.nan):+.0f} %, "
        f"90 % interval {100 * item.get('lower', np.nan):+.0f} to "
        f"{100 * item.get('upper', np.nan):+.0f} %) and no safe threshold was obtained."
        if page.check(case, "bias_worst_ratio_minus_1_x1").get("status")
        == "UNDERPOWERED"
        else f"Accidental trigger rate: {runs.outcome(case)}."
    )
    page.source(
        "cases/nectarcam/nectarcam.trg.bias-curve-mstn02.json"
        if nectar
        else "cases/flashcam/flashcam.trg.bias-curve-msts02.json"
    )


def trigger_time(page):
    runs, tag = page.runs, page.camera.tag
    case = f"camera.timing-{tag}-8.0.0"
    data = chunk_arrays(runs, case)
    n = len(data.get("sim", []))
    page.section(
        "Trigger time",
        f"Flashes of fixed intensity, {n} events. Time of the camera trigger relative to the "
        "photon arrival, event by event.",
    )
    page.metric(case, "trigger_time_diff_ns", "Mean trigger time", "ns")
    page.metric(
        case,
        "trigger_time_count_delta",
        "Difference in number of triggered events",
        "n",
        "0",
    )
    if "trigger_time_ad_p" in {
        m["metric"] for m in page.entry(case).get("metrics", [])
    }:
        page.metric(
            case,
            "trigger_time_ad_p",
            "Time distribution: p-value of the distribution test",
            "raw",
            "≥ 0.001",
        )
    if n:
        both = np.concatenate([data["sim"], data["native"]])
        edges = np.linspace(*np.percentile(both, [0.5, 99.5]), 41)
        fig, ax = plt.subplots(figsize=(6.2, 3.0))
        for side, label, color, _ in TOOLS:
            ax.hist(
                data[side], edges, histtype="step", color=color, label=label, lw=1.6
            )
        ax.set_xlabel("Trigger time (ns)")
        ax.set_ylabel("Events")
        ax.set_ylim(top=1.3 * ax.get_ylim()[1])
        ax.legend(loc="upper center", ncols=2)
        save(fig, page.figures / "trigger-time.png")
        page.figure("trigger-time.png", "Distribution of the trigger time")
        page.text(
            f"- rms: {np.std(data['sim']):.3f} ns (sim_telarray), "
            f"{np.std(data['native']):.3f} ns (obdeect)."
        )
    page.source(
        "cases/camera/timing-8.0.0.json",
        "src/obdeect_validation/adapters/camera_timing.py",
    )


def build(runs, out, camera):
    page = Page(runs, out, camera, "trigger.md", f"MST {camera.name}: trigger")
    page.scope = [
        f"Camera trigger of {camera.tel} ({camera.model}), simulation models 8.0.0, "
        + (
            "majority trigger."
            if camera.name == "NectarCam"
            else "digital-sum trigger."
        )
        + " Both tools receive the same photons; noise is drawn independently. Dead time is "
        "simulated by neither tool.",
    ]
    logic(page)
    group_turnon(page)
    camera_turnon(page)
    bias_curve(page)
    trigger_time(page)
    for section in page.sections:
        for quantity, _, _, outcome in section["rows"]:
            if outcome == "**differs**":
                page.finding(f"**Differs:** {quantity}.")
    logic_rows = [
        (s["title"], r)
        for s in page.sections
        if not s["title"].startswith("Accidental")
        for r in s["rows"]
    ]
    agree = sum(r[3] == "agrees" for _, r in logic_rows)
    other = "; ".join(
        f"{r[0]} ({title.lower()}): {r[3]}"
        for title, r in logic_rows
        if r[3] != "agrees"
    )
    page.findings.insert(
        0,
        f"Trigger logic, groups, turn-on and timing: {agree} of {len(logic_rows)} results "
        f"agree. Others: {other}.",
    )
    return page.write()
