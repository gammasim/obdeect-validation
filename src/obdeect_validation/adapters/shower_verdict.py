"""Report pilot results against CORSIKA with explicit scientific verdicts."""

import argparse
import json
from collections import Counter
from pathlib import Path

from obdeect_validation.adapters import common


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bootstrap", type=Path, required=True)
    args = parser.parse_args()
    metrics, details = evaluate(json.loads(args.bootstrap.read_text()))
    common.write_results(metrics, details)


if __name__ == "__main__":
    main()
