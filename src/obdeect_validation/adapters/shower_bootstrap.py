"""Estimate paired shower-level intervals for the on-axis pilot metrics."""

import argparse
import json
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common

#: Tolerances of the bootstrap verdicts (the case file passes them on the command line).
RELATIVE_TOLERANCE = (
    0.2  # relative difference of the totals (density, focal weight, signal)
)
CENTROID_TOLERANCE_DEG = 0.05
ARRIVAL_TOLERANCE_NS = 2.0
DEFAULT_TOLERANCES = {
    "relative": RELATIVE_TOLERANCE,
    "centroid_deg": CENTROID_TOLERANCE_DEG,
    "arrival_ns": ARRIVAL_TOLERANCE_NS,
}


def _interval(estimate, replicates, tolerance):
    finite = replicates[np.isfinite(replicates)]
    if len(finite) != len(replicates):
        return {"estimate": estimate, "verdict": "inconclusive"}
    low, high = map(float, np.quantile(finite, [0.025, 0.975]))
    verdict = "inconclusive"
    if low >= -tolerance and high <= tolerance:
        verdict = "within tolerance"
    elif low > tolerance or high < -tolerance:
        verdict = "outside tolerance"
    return {"estimate": estimate, "interval_95": [low, high], "verdict": verdict}


def _relative(reference, candidate, draws, tolerance=RELATIVE_TOLERANCE):
    reference, candidate = np.asarray(reference), np.asarray(candidate)
    if reference.sum() <= 0:
        return {"verdict": "inconclusive"}
    denominator = reference[draws].sum(axis=1)
    ratios = np.divide(
        candidate[draws].sum(axis=1),
        denominator,
        out=np.full(denominator.shape, np.nan),
        where=denominator > 0,
    )
    return _interval(
        float(candidate.sum() / reference.sum() - 1), ratios - 1, tolerance
    )


def _shape(
    rows,
    draws,
    centroid_tolerance=CENTROID_TOLERANCE_DEG,
    relative_tolerance=RELATIVE_TOLERANCE,
):
    metrics = {}
    for key in ("length_deg", "width_deg"):
        if any(
            key not in row[branch]
            for row in rows
            for branch in ("reference", "candidate")
        ):
            metrics[key] = {"verdict": "unqualified"}
        else:
            metrics[key] = _relative(
                [row["reference"][key] for row in rows],
                [row["candidate"][key] for row in rows],
                draws,
                relative_tolerance,
            )
    key = "centroid_deg"
    if any(
        key not in row[branch] for row in rows for branch in ("reference", "candidate")
    ):
        metrics["centroid_displacement_deg"] = {"verdict": "unqualified"}
    else:
        delta = np.array(
            [np.subtract(row["candidate"][key], row["reference"][key]) for row in rows]
        )
        values = np.linalg.norm(delta, axis=1)
        metrics["centroid_displacement_deg"] = _interval(
            float(values.mean()), values[draws].mean(axis=1), centroid_tolerance
        )
    return metrics


def summarize(
    arrivals,
    focal,
    *,
    seed,
    replicates,
    camera_readout=None,
    tolerances=None,
):
    """Use common resampled event IDs for all telescopes, with one core per event.

    tolerances: relative, centroid_deg, arrival_ns (the case file states them; defaults as before).
    """
    tol = {**DEFAULT_TOLERANCES, **(tolerances or {})}
    if not arrivals["all_geometry_matches"] or not arrivals["all_event_header_matches"]:
        raise ValueError("ground comparison has unmatched geometry or event headers")
    if replicates < 2:
        raise ValueError("at least two bootstrap replicates are required")
    ground = {
        (row["event_number"], row["telescope_id"]): row
        for row in arrivals["per_event_telescope"]
    }
    focal_plane = {(row["event"], row["telescope"]): row for row in focal}
    if ground.keys() != focal_plane.keys():
        raise ValueError("ground and focal-plane events must match")
    camera = None
    if camera_readout is not None:
        camera = {(row["event"], row["telescope"]): row for row in camera_readout}
        if ground.keys() != camera.keys():
            raise ValueError("ground and camera events must match")
    events = sorted({event for event, _ in ground})
    if len(events) < 2:
        raise ValueError("at least two independent showers are required")
    draws = np.random.default_rng(seed).integers(
        0, len(events), size=(replicates, len(events))
    )
    results = {}
    for telescope in sorted({telescope for _, telescope in ground}):
        g = [ground[event, telescope] for event in events]
        f = [focal_plane[event, telescope] for event in events]
        metrics = {
            "density_relative_difference": _relative(
                [row["reference_density_photons_m2"] for row in g],
                [row["candidate_density_photons_m2"] for row in g],
                draws,
                tol["relative"],
            ),
            "focal_weight_relative_difference": _relative(
                [row["reference"]["weight_photons"] for row in f],
                [row["candidate"]["weight_photons"] for row in f],
                draws,
                tol["relative"],
            ),
        }
        metrics.update(_shape(f, draws, tol["centroid_deg"], tol["relative"]))
        key = "arrival_difference_ns"
        values = np.array([row.get(key, np.nan) for row in g], dtype=float)
        metrics[key] = (
            _interval(
                float(values.mean()), values[draws].mean(axis=1), tol["arrival_ns"]
            )
            if np.isfinite(values).all()
            else {"verdict": "unqualified"}
        )
        if camera is not None:
            readout = [camera[event, telescope] for event in events]
            metrics["camera"] = {
                **_shape(readout, draws, tol["centroid_deg"], tol["relative"]),
                "signal_relative_difference": _relative(
                    [row["reference"]["signal_photoelectrons"] for row in readout],
                    [row["candidate"]["signal_photoelectrons"] for row in readout],
                    draws,
                    tol["relative"],
                ),
            }
        results[telescope] = metrics
    return {
        "events": len(events),
        "seed": seed,
        "replicates": replicates,
        "telescopes": results,
    }


def vary_candidate(arrivals, focal, readout, *, null=False, scale=1.0):
    """Harness variants on the loaded comparisons (in place).

    null: the candidate takes the reference values (compared with itself, all differences 0).
    scale: candidate densities, weights, signals, lengths and widths are multiplied by scale
    (an injected relative error of scale - 1).
    """
    for row in arrivals["per_event_telescope"]:
        if null:
            row["candidate_density_photons_m2"] = row["reference_density_photons_m2"]
            row["arrival_difference_ns"] = 0.0
        row["candidate_density_photons_m2"] *= scale
    scaled = ("weight_photons", "signal_photoelectrons", "length_deg", "width_deg")
    for rows in (focal, readout or []):
        for row in rows:
            for key, value in list(row["candidate"].items()):
                if null and key in row["reference"]:
                    row["candidate"][key] = value = row["reference"][key]
                if key in scaled:
                    row["candidate"][key] = value * scale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--replicates", type=int, default=20_000)
    parser.add_argument("--camera", type=Path, help="all-aperture camera report")
    parser.add_argument(
        "--output",
        type=Path,
        help="output path, default: work/bootstrap-comparison.json",
    )
    parser.add_argument(
        "--null-reference", action="store_true", help="variant: candidate := reference"
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="variant: multiply candidate totals and shape widths by this factor",
    )
    parser.add_argument("--relative-tolerance", type=float, default=RELATIVE_TOLERANCE)
    parser.add_argument(
        "--centroid-tolerance-deg", type=float, default=CENTROID_TOLERANCE_DEG
    )
    parser.add_argument(
        "--arrival-tolerance-ns", type=float, default=ARRIVAL_TOLERANCE_NS
    )
    args = parser.parse_args()
    arrivals = json.loads((args.work / "arrival-comparison.json").read_text())
    focal = json.loads((args.work / "focal-comparison.json").read_text())
    readout = json.loads(args.camera.read_text()) if args.camera else None
    if args.null_reference or args.inject_scale != 1.0:
        vary_candidate(
            arrivals, focal, readout, null=args.null_reference, scale=args.inject_scale
        )
    result = summarize(
        arrivals,
        focal,
        seed=args.seed,
        replicates=args.replicates,
        camera_readout=readout,
        tolerances={
            "relative": args.relative_tolerance,
            "centroid_deg": args.centroid_tolerance_deg,
            "arrival_ns": args.arrival_tolerance_ns,
        },
    )
    common.write_json(args.output or args.work / "bootstrap-comparison.json", result)


if __name__ == "__main__":
    main()
