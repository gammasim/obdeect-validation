"""Estimate paired shower-level intervals for the on-axis pilot metrics."""

import argparse
import json
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common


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


def _relative(reference, candidate, draws):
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
    return _interval(float(candidate.sum() / reference.sum() - 1), ratios - 1, 0.2)


def _shape(rows, draws):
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
            float(values.mean()), values[draws].mean(axis=1), 0.05
        )
    return metrics


def summarize(arrivals, focal, *, seed, replicates, camera_readout=None):
    """Use common resampled event IDs for all telescopes, with one core per event."""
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
            ),
            "focal_weight_relative_difference": _relative(
                [row["reference"]["weight_photons"] for row in f],
                [row["candidate"]["weight_photons"] for row in f],
                draws,
            ),
        }
        metrics.update(_shape(f, draws))
        key = "arrival_difference_ns"
        values = np.array([row.get(key, np.nan) for row in g], dtype=float)
        metrics[key] = (
            _interval(float(values.mean()), values[draws].mean(axis=1), 2.0)
            if np.isfinite(values).all()
            else {"verdict": "unqualified"}
        )
        if camera is not None:
            readout = [camera[event, telescope] for event in events]
            metrics["camera"] = {
                **_shape(readout, draws),
                "signal_relative_difference": _relative(
                    [row["reference"]["signal_photoelectrons"] for row in readout],
                    [row["candidate"]["signal_photoelectrons"] for row in readout],
                    draws,
                ),
            }
        results[telescope] = metrics
    return {
        "events": len(events),
        "seed": seed,
        "replicates": replicates,
        "telescopes": results,
    }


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
    args = parser.parse_args()
    arrivals = json.loads((args.work / "arrival-comparison.json").read_text())
    focal = json.loads((args.work / "focal-comparison.json").read_text())
    readout = json.loads(args.camera.read_text()) if args.camera else None
    result = summarize(
        arrivals,
        focal,
        seed=args.seed,
        replicates=args.replicates,
        camera_readout=readout,
    )
    common.write_json(args.output or args.work / "bootstrap-comparison.json", result)


if __name__ == "__main__":
    main()
