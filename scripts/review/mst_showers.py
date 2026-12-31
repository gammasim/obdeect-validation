"""MST air-shower page."""

import matplotlib.pyplot as plt
import numpy as np

from .common import BAND, INK, MODEL, OBD, SIM, save
from .mst import Page, chunk_arrays

SETS = (
    ("gamma20", "gamma rays, 20°"),
    ("gamma40", "gamma rays, 40°"),
    ("proton20", "protons, 20°"),
    ("gamma60", "gamma rays, 60°"),
)
QUANTITIES = (
    ("hillas_size_rel", "Image size (mean)", "%", 100.0, "%"),
    ("hillas_width_rel", "Image width (mean)", "%", 100.0, "%"),
    ("hillas_length_rel", "Image length (mean)", "%", 100.0, "%"),
    ("hillas_time_gradient_diff", "Time gradient (ns/deg)", "raw", 1.0, "ns/deg"),
)
EXTRA = (
    ("hillas_dist_holm_min_p", "Parameter distributions: smallest p-value", "raw"),
    ("hillas_skewness_diff", "Skewness (absolute difference)", "raw"),
    ("trigger_multiplicity_diff", "Triggered fraction of showers", "raw"),
)
MARKERS = {
    "gamma20": ("o", INK),
    "gamma40": ("s", "#1baf7a"),
    "proton20": ("^", "#4a3aa7"),
}


def hillas(page):
    camera, runs, tag = page.camera, page.runs, page.camera.tag
    cases = {key: f"mst.shw.hillas-{tag}-{key}-8.0.0" for key, _ in SETS}
    run = [(key, label) for key, label in SETS if runs.result(cases[key])]
    counts = {key: runs.json(cases[key]).get("image_pairs_n") for key, _ in run}
    cut = runs.json(cases[run[0][0]], "details")["tail_cut"]
    page.section(
        "Image parameters of air showers",
        f"Simulated showers through {camera.tel}: photons traced by obdeect or by sim_telarray, "
        f"camera simulated by sim_telarray in both. Same image cleaning ({cut['picture_pe']:g} "
        f"and {cut['boundary_pe']:g} photo-electrons) and Hillas analysis. Images per data set: "
        + ", ".join(f"{label}: {counts[key]}" for key, label in run)
        + ".",
        "Table: obdeect − sim_telarray (90 % interval).",
        header=("Quantity", "Accepted", *(label.capitalize() for _, label in run)),
    )
    for metric, label, unit in (*[(q[0], q[1], q[2]) for q in QUANTITIES], *EXTRA):
        cells, limit = [], ""
        for key, name in run:
            value, accepted, outcome = page.cell(
                cases[key], metric, f"{label}, {name}", unit
            )
            page.outcomes.append(outcome)
            limit = accepted
            cells.append(f"{value}: {outcome}")
        page.sections[-1]["rows"].append((label, limit, *cells))
    for key, label in SETS:
        if key not in dict(run):
            page.text(f"- {label.capitalize()}: not run for {camera.name}.")
            page.outcomes.append("not run")

    page.text("")
    fig, axes = plt.subplots(1, 4, figsize=(11.0, 3.0))
    for ax, (metric, label, _, factor, unit) in zip(axes, QUANTITIES, strict=True):
        margin = page.check(cases[run[0][0]], metric)["equivalence"]["margin"] * factor
        ax.axhspan(-margin, margin, color=BAND, alpha=0.10, lw=0)
        ax.axhline(0, color=MODEL, lw=0.8)
        top = margin
        for i, (key, _) in enumerate(run):
            item = page.check(cases[key], metric)
            y = item["actual"] * factor
            low, high = item["lower"] * factor, item["upper"] * factor
            marker, color = MARKERS[key]
            ax.errorbar(
                i,
                y,
                yerr=[[y - low], [high - y]],
                fmt=marker,
                color=color,
                capsize=3,
                ms=5,
            )
            top = max(top, abs(low), abs(high))
        ax.set_ylim(-1.2 * top, 1.2 * top)
        ax.set_xlim(-0.6, len(run) - 0.4)
        ax.set_xticks(
            range(len(run)),
            [
                name.replace("gamma rays, ", "γ ").replace("protons, ", "p ")
                for _, name in run
            ],
            fontsize=9,
        )
        ax.set_title(f"{label.split(' (')[0]} ({unit})", fontsize=9.5)
    axes[0].set_ylabel("obdeect − sim_telarray")
    fig.tight_layout()
    save(fig, page.figures / "hillas-differences.png")
    page.figure(
        "hillas-differences.png",
        "Difference of the image parameters with 90 % intervals; accepted range shaded",
    )

    fig, axes = plt.subplots(len(run), 3, figsize=(10.5, 2.5 * len(run)), squeeze=False)
    for row, (key, label) in zip(axes, run, strict=True):
        data = chunk_arrays(runs, cases[key])
        for ax, quantity, xlabel, log in zip(
            row,
            ("size", "width", "length"),
            ("Size (photo-electrons)", "Width (deg)", "Length (deg)"),
            (True, False, False),
            strict=True,
        ):
            ref, cand = (data[f"{side}__{quantity}"] for side in ("ref", "cand"))
            ref, cand = ref[np.isfinite(ref)], cand[np.isfinite(cand)]
            low, high = np.percentile(ref, [0.5, 99])
            edges = (
                np.geomspace(max(low, 1), high, 31)
                if log
                else np.linspace(low, high, 31)
            )
            ax.hist(
                ref, edges, histtype="step", color=SIM, lw=2.2, label="sim_telarray"
            )
            ax.hist(cand, edges, histtype="step", color=OBD, lw=1.0, label="obdeect")
            ax.set_xlabel(xlabel)
            if log:
                ax.set_xscale("log")
        row[0].set_ylabel(f"Images\n{label}")
    axes[0, 2].legend()
    fig.tight_layout()
    save(fig, page.figures / "hillas-distributions.png")
    page.figure("hillas-distributions.png", "Distributions of size, width and length")

    for metric, label, *_ in QUANTITIES:
        bad = [
            f"{100 * page.value(cases[key], metric):+.1f} % ({name})"
            for key, name in run
            if page.check(cases[key], metric).get("status") == "FAIL"
        ]
        if bad:
            page.finding(f"**{label} of shower images differs:** {', '.join(bad)}.")
    wider = [
        all(
            page.check(cases[k], f"hillas_{q}_rel").get("lower", -1) > 0 for k, _ in run
        )
        for q in ("width", "length")
    ]
    if all(wider) and len(run) > 1:
        widths = [100 * page.value(cases[k], "hillas_width_rel") for k, _ in run]
        lengths = [100 * page.value(cases[k], "hillas_length_rel") for k, _ in run]
        page.finding(
            f"obdeect images are wider ({min(widths):+.1f} to {max(widths):+.1f} %) and longer "
            f"({min(lengths):+.1f} to {max(lengths):+.1f} %) than sim_telarray images in all "
            f"{len(run)} data sets (90 % intervals above zero). Cause not investigated."
        )
    small = [(key, label) for key, label in run if counts[key] < 1600]
    if small:
        undecided = sum(
            page.check(cases[key], q[0]).get("status") == "UNDERPOWERED"
            for key, _ in small
            for q in QUANTITIES
        )
        page.finding(
            "**Data sets below the planned minimum of 1600 images:** "
            + ", ".join(f"{label} ({counts[key]})" for key, label in small)
            + f". {undecided} of their {len(small) * len(QUANTITIES)} image quantities are "
            "inconclusive."
        )
    if page.selfdiff:
        page.finding(
            "**sim_telarray compared with itself differs** in: "
            + "; ".join(page.selfdiff)
            + "."
        )
    page.text(
        "Limits of the test: the obdeect camera simulation is not part of it; the atmosphere "
        "is replaced by full transmission in both tools. The introduced error removes 2 % of "
        "the obdeect photo-electrons."
    )
    page.source(
        "cases/mst/hillas-8.0.0.json",
        "src/obdeect_validation/adapters/shower_chain_params.py",
    )


def chain(page):
    camera, runs = page.camera, page.runs
    telescope = camera.tel[:4] + "-01"
    case = f"chain.optics-bypass1-{telescope.lower().replace('-', '')}-8.0.0"
    page.section(
        "Photo-electrons per shower image",
        f"Gamma rays at 20°, {telescope}: obdeect optics followed by the sim_telarray camera, "
        "against sim_telarray for the whole chain.",
    )
    page.metric(case, "chain_pe_bias", "Photo-electrons per image (mean)")
    item = page.check(case, "chain_pe_bias")
    if "lower" in item:
        page.finding(
            f"Photo-electrons per gamma-ray image ({telescope}): {100 * item['actual']:+.2f} % "
            f"({100 * item['lower']:+.2f} to {100 * item['upper']:+.2f}, accepted ±1 %)."
        )
    page.metric(case, "chain_time_bias_ns", "Mean arrival time", "ns")
    page.metric(
        case, "chain_trigger_prob_diff_worst", "Camera trigger probability", "frac"
    )
    page.metric(
        case,
        "chain_image_chi2",
        "Pixel-by-pixel image difference (reduced χ²)",
        "raw",
    )
    page.text(
        "The limit of the pixel-by-pixel χ² is a provisional upper bound; it was not derived "
        "from a comparison of sim_telarray with itself.",
        "",
    )
    data = chunk_arrays(runs, case)
    if data:
        pairs = data["pairs"]
        ref, cand = pairs[:, 2], pairs[:, 3]
        fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 3.4))
        limit = [max(min(ref.min(), cand.min()), 1), 1.2 * max(ref.max(), cand.max())]
        left.plot(limit, limit, color=MODEL, lw=0.8, ls="--")
        left.plot(ref, cand, "o", color=INK, ms=2.5)
        left.set_xscale("log")
        left.set_yscale("log")
        left.set_xlabel("sim_telarray (photo-electrons per image)")
        left.set_ylabel("obdeect")
        keep = ref > 0
        relative = 100 * (cand[keep] / ref[keep] - 1)
        right.plot(ref[keep], relative, "o", color=INK, ms=2.5)
        right.axhline(0, color=MODEL, lw=0.8)
        right.set_xscale("log")
        span = np.percentile(np.abs(relative), 98)
        right.set_ylim(-span, span)
        right.set_xlabel("sim_telarray (photo-electrons per image)")
        right.set_ylabel("obdeect − sim_telarray (%)")
        fig.tight_layout()
        save(fig, page.figures / "chain-photoelectrons.png")
        page.figure(
            "chain-photoelectrons.png", "Photo-electrons per image in both tools"
        )
        page.text(
            f"{len(ref)} images. The right panel omits the 2 % largest differences."
        )
    page.source(
        "cases/chain/optics-bypass1.json",
        "src/obdeect_validation/adapters/chain_optics.py",
    )


def build(runs, out, camera):
    page = Page(runs, out, camera, "showers.md", f"MST {camera.name}: air showers")
    page.scope = [
        (
            f"Cherenkov light of simulated air showers through {camera.tel[:4]} telescopes "
            f"({camera.model}), simulation models 8.0.0. Only the obdeect optics is tested here."
        ),
    ]
    hillas(page)
    chain(page)
    page.findings.insert(
        0,
        "These tests cover the obdeect optics only; the camera is simulated by sim_telarray.",
    )
    return page.write()
