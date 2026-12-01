"""Collect the CORSIKA shower pilot and timing into a readable report."""

import argparse
import json
import shutil
from pathlib import Path
from statistics import median


def _percent(metric):
    if "interval_95" not in metric:
        return metric["verdict"]
    lo, hi = metric["interval_95"]
    return f"{100 * metric['estimate']:+.1f}% [{100 * lo:+.1f}, {100 * hi:+.1f}]"


def _absolute(metric, unit):
    if "interval_95" not in metric:
        return metric["verdict"]
    lo, hi = metric["interval_95"]
    return f"{metric['estimate']:+.3f} [{lo:+.3f}, {hi:+.3f}] {unit}"


def write_report(bootstrap, timing, output):
    """Write a report from measured results without changing scientific verdicts."""
    comparison = json.loads(bootstrap.read_text())
    benchmark = json.loads(timing.read_text())
    output.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(bootstrap, output / "bootstrap-comparison.json")
    shutil.copyfile(timing, output / "timing.json")
    metrics = []
    for telescope in comparison["telescopes"].values():
        metrics.extend(
            telescope[key]
            for key in ("density_relative_difference", "arrival_difference_ns")
        )
        metrics.extend(
            telescope["camera"][key]
            for key in (
                "signal_relative_difference",
                "width_deg",
                "length_deg",
                "centroid_displacement_deg",
            )
        )
    outside = sum(item["verdict"] == "outside tolerance" for item in metrics)
    inconclusive = sum(
        item["verdict"] in ("inconclusive", "unqualified") for item in metrics
    )
    lines = [
        "# obdeect shower against CORSIKA",
        "",
        (
            f"**Pilot {'unqualified' if outside or inconclusive else 'within the tested tolerances'}.** "
            f"{outside} metrics are outside tolerance and {inconclusive} are inconclusive or unqualified."
        ),
        "The off-axis and energy matrix remains unrun.",
        "",
        "Twelve paired 1 TeV gamma showers at 20° zenith, 300–600 nm, with one core",
        "and 35 m collection spheres centred at 50, 100, and 150 m. Both paths use",
        "the same atmospheric profile and LSTN-01 7.0.0 camera. Camera readout was",
        "forced with night-sky background disabled. Results use 20,000 paired shower",
        "bootstrap resamples, seed 20261130. Brackets give 95% percentile intervals.",
        "",
        "| Core distance | Photon density | Camera signal | Camera width | Camera length | Centroid displacement | Arrival difference |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for telescope, distance in (("1", 50), ("2", 100), ("3", 150)):
        result = comparison["telescopes"][telescope]
        camera = result["camera"]
        lines.append(
            f"| {distance} m | {_percent(result['density_relative_difference'])} "
            f"| {_percent(camera['signal_relative_difference'])} "
            f"| {_percent(camera['width_deg'])} | {_percent(camera['length_deg'])} "
            f"| {_absolute(camera['centroid_displacement_deg'], '°')} "
            f"| {_absolute(result['arrival_difference_ns'], 'ns')} |"
        )
    lines += [
        "",
        "Density, signal, length and width are ratios of shower means minus one.",
        "Centroid is the mean magnitude of the paired displacement. Arrival is the",
        "mean paired candidate minus CORSIKA time at the telescope-centre plane.",
        "The tolerances are 20% for density, signal, width and length, 0.05° for",
        "centroid displacement and 2 ns for arrival time.",
        "",
        "| Core distance | Density | Signal | Width | Length | Centroid | Arrival |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for telescope, distance in (("1", 50), ("2", 100), ("3", 150)):
        result = comparison["telescopes"][telescope]
        camera = result["camera"]
        statuses = [
            result["density_relative_difference"]["verdict"],
            camera["signal_relative_difference"]["verdict"],
            camera["width_deg"]["verdict"],
            camera["length_deg"]["verdict"],
            camera["centroid_displacement_deg"]["verdict"],
            result["arrival_difference_ns"]["verdict"],
        ]
        lines.append(f"| {distance} m | " + " | ".join(statuses) + " |")
    lines += [
        "",
        "## Generation time",
        "",
        f"Three single-thread runs in the same container, {benchmark['events']} showers",
        "per run. Times include process startup and stream writing.",
        "",
        "| Stage | Median wall time | Median CPU time |",
        "| --- | ---: | ---: |",
    ]
    for key, label in (
        ("corsika", "CORSIKA generation"),
        ("import", "CORSIKA EventIO import to ground-frame PST"),
        ("obdeect_shower", "obdeect shower generation to sky-frame PST"),
        ("obdeect_to_ground", "obdeect propagation to ground-frame PST"),
    ):
        value = benchmark["medians_s"][key]
        lines.append(f"| {label} | {value['wall_s']:.3f} s | {value['cpu_s']:.3f} s |")
    trials = benchmark["repetitions"]
    reference = median(
        row["corsika"]["wall_s"] + row["import"]["wall_s"] for row in trials
    )
    candidate = median(
        row["obdeect_shower"]["wall_s"] + row["obdeect_to_ground"]["wall_s"]
        for row in trials
    )
    generation = median(row["obdeect_shower"]["wall_s"] for row in trials)
    lines += [
        "",
        f"CORSIKA plus import took {reference:.3f} s median. Obdeect shower generation",
        f"took {generation:.3f} s ({reference / generation:.2f}× faster) and generation",
        f"plus propagation took {candidate:.3f} s ({reference / candidate:.2f}× faster).",
        "The candidate is conditioned on the recorded CORSIKA first-interaction depths.",
        "The timings exclude model preparation, camera tracing and the full pipeline.",
        "",
        benchmark["scope"],
        "CORSIKA's EventIO file already contains propagation to the telescope.",
        "The candidate ground stream uses sphere rows, and CORSIKA uses plane rows.",
        "The benchmark is a workload comparison with matched primary events,",
        "atmosphere, telescope centres and sampling radii.",
        "The run used an arm64 Podman container with a one-CPU limit.",
        "",
        "[Bootstrap data](bootstrap-comparison.json) · [Timing data](timing.json)",
        "",
    ]
    (output / "README.md").write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", type=Path, required=True)
    parser.add_argument("--timing", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    write_report(args.bootstrap, args.timing, args.output)


if __name__ == "__main__":
    main()
