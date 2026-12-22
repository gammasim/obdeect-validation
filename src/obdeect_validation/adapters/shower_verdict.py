"""Report pilot results against CORSIKA with explicit scientific verdicts."""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

from obdeect_validation import gates
from obdeect_validation.adapters import common

#: Half-width of a two-sided 95 % interval in standard errors (the bootstrap interval is 2.5-97.5 %).
Z95 = 1.959964

RELATIVE_METRICS = (
    "density_relative_difference",
    "signal_relative_difference",
    "width_deg",
    "length_deg",
)


def evaluate(comparison):
    """Count the CORSIKA pilot's ground and camera metric verdicts."""
    counts = Counter()
    for telescope in comparison["telescopes"].values():
        for metric in ("density_relative_difference", "arrival_difference_ns"):
            counts[telescope[metric]["verdict"]] += 1
        for metric in (
            "signal_relative_difference",
            "width_deg",
            "length_deg",
            "centroid_displacement_deg",
        ):
            counts[telescope["camera"][metric]["verdict"]] += 1
    allowed = {"within tolerance", "outside tolerance", "inconclusive", "unqualified"}
    if counts.keys() - allowed:
        raise ValueError(f"unrecognized verdicts: {sorted(counts.keys() - allowed)}")
    metrics = {name.replace(" ", "_"): counts[name] for name in sorted(allowed)}
    metrics["events"] = comparison["events"]
    return metrics, comparison


def _rows(comparison, name, camera=False):
    """Estimate and standard error (interval half-width / 1.96) of one metric of every telescope.

    A metric without an interval (no qualifying bootstrap or non-finite replicates) raises: the
    comparison is then not a measurement and must not be gated.
    """
    rows = []
    for key, telescope in comparison["telescopes"].items():
        entry = (telescope["camera"] if camera else telescope)[name]
        if "interval_95" not in entry:
            raise ValueError(
                f"telescope {key}: {name} has no bootstrap interval ({entry['verdict']})"
            )
        low, high = entry["interval_95"]
        rows.append(
            {
                "value": entry["estimate"],
                "se": (high - low) / (2 * Z95),
                "telescope": key,
            }
        )
    return rows


def interval_metrics(
    comparison, relative_margin, centroid_margin_deg, arrival_margin_ns
):
    """Worst-by-verdict estimate and se per tolerance family (margins from the case).

    relative: density, signal, width and length differences of every telescope; centroid: camera
    centroid displacement (deg); arrival: ground arrival-time difference (ns). Raises if a metric
    has no bootstrap interval.
    """
    families = {
        "relative_difference": (
            relative_margin,
            [
                row
                for name in RELATIVE_METRICS
                for row in _rows(comparison, name, camera=name != RELATIVE_METRICS[0])
            ],
        ),
        "centroid_displacement_deg": (
            centroid_margin_deg,
            _rows(comparison, "centroid_displacement_deg", camera=True),
        ),
        "arrival_difference_ns": (
            arrival_margin_ns,
            _rows(comparison, "arrival_difference_ns"),
        ),
    }
    metrics = {}
    for name, (margin, rows) in families.items():
        worst = gates.worst_by_verdict(rows, margin)
        if not math.isfinite(worst["se"]):
            raise ValueError(f"{name}: non-finite standard error")
        metrics[f"{name}_worst"] = worst["value"]
        metrics[f"{name}_worst_se"] = worst["se"]
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", type=Path, required=True)
    parser.add_argument("--relative-margin", type=float, required=True)
    parser.add_argument("--centroid-margin-deg", type=float, required=True)
    parser.add_argument("--arrival-margin-ns", type=float, required=True)
    args = parser.parse_args()
    comparison = json.loads(args.bootstrap.read_text())
    metrics, details = evaluate(comparison)
    metrics.update(
        interval_metrics(
            comparison,
            args.relative_margin,
            args.centroid_margin_deg,
            args.arrival_margin_ns,
        )
    )
    common.write_results(metrics, details)


if __name__ == "__main__":
    main()
