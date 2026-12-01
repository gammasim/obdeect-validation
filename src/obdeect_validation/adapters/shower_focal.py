"""Read weighted focal-plane moments from a shower stream for the pilot comparison.

These are focal-surface photons before camera pixel acceptance and photoelectron
conversion. Report their signal separately from a simulated camera signal.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from obdeect.stream import Reader


def image_shape(sums):
    """Return angular image moments from weighted sums of 1, x, y, xx, xy, yy."""
    weight, x, y, xx, xy, yy = sums
    if weight <= 0:
        return {}
    center = np.array([x, y]) / weight
    covariance = np.array([[xx, xy], [xy, yy]]) / weight - np.outer(center, center)
    width, length = np.sqrt(np.maximum(np.linalg.eigvalsh(covariance), 0.0))
    return {
        "centroid_deg": center.tolist(),
        "width_deg": float(width),
        "length_deg": float(length),
    }


def moments(path, focal_length_m):
    """Return focal-plane weight and standard image moments per shower and telescope."""
    if not np.isfinite(focal_length_m) or focal_length_m <= 0:
        raise ValueError("focal length must be finite and positive")
    result = {}
    for record in Reader(str(path)):
        kind = record["type"]
        if kind == "event":
            event = record["metadata"]["event_number"]
        elif kind == "telescope":
            telescope = record["metadata"]["telescope_id"]
            sums = np.zeros(6)
        elif kind == "photons":
            if record["frame"] != 3:
                raise ValueError(f"{path} must contain camera-frame photon chunks")
            if not record["columns"]:
                continue
            columns = record["columns"]
            w = np.asarray(columns["w"], dtype=np.float64)
            # Project focal-plane coordinates to angular tangent-plane coordinates.
            x, y = (
                np.degrees(
                    np.arctan(
                        np.asarray(columns[key], dtype=np.float64) / focal_length_m
                    )
                )
                for key in ("x", "y")
            )
            sums += (w.sum(), w @ x, w @ y, w @ (x * x), w @ (x * y), w @ (y * y))
        elif kind == "telescope_end":
            key = (event, telescope)
            if key in result:
                raise ValueError(
                    f"duplicate event and telescope {key}; use one core per shower"
                )
            result[key] = {"weight_photons": float(sums[0]), **image_shape(sums)}
    return result


def compare(reference, candidate, focal_length_m):
    """Compare matched events and telescopes without treating photon rows as showers."""
    left = moments(reference, focal_length_m)
    right = moments(candidate, focal_length_m)
    if left.keys() != right.keys() or not left:
        raise ValueError(
            "reference and candidate must have the same events and telescopes"
        )
    rows = []
    for (event, telescope), ref in sorted(left.items()):
        cand = right[event, telescope]
        row = {
            "event": event,
            "telescope": telescope,
            "reference": ref,
            "candidate": cand,
        }
        for key in ("weight_photons", "width_deg", "length_deg"):
            if ref.get(key, 0) > 0 and key in cand:
                row[f"{key}_relative_error"] = cand[key] / ref[key] - 1
        if "centroid_deg" in ref and "centroid_deg" in cand:
            row["centroid_displacement_deg"] = float(
                np.linalg.norm(np.subtract(ref["centroid_deg"], cand["centroid_deg"]))
            )
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--focal-length-m", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = compare(args.reference, args.candidate, args.focal_length_m)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
