"""Compare matched CORSIKA-reference and candidate ground-frame photon streams.

Arrival times in the imported CORSIKA stream are already relative to the primary front at the
observation plane. The comparison keeps that common zero and reports photon-weighted telescope
arrival times and densities using the telescope sampling radius in the run record.
"""

import argparse
from pathlib import Path

import numpy as np
from obdeect.stream import Reader

from obdeect_validation.adapters import common, physics_constants


def _json_value(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def _stream(path):
    """Read stream headers and reduce photon chunks to event/telescope summaries."""
    run = None
    events = {}
    current = None
    for record in Reader(str(path)):
        kind = record["type"]
        if kind == "run":
            run = {key: _json_value(value) for key, value in record["metadata"].items()}
        elif kind == "event":
            metadata = {
                key: _json_value(value) for key, value in record["metadata"].items()
            }
            current = int(metadata.get("event_number", len(events) + 1))
            if current in events:
                raise ValueError(f"duplicate event number {current} in {path}")
            events[current] = {"metadata": metadata, "telescopes": {}}
        elif kind == "telescope":
            telescope = int(record["metadata"]["telescope_id"])
            telescope_data = events[current]["telescopes"]
            if telescope in telescope_data:
                raise ValueError(f"{path} must contain one core per event")
            telescope_data[telescope] = {
                "bunches": 0,
                "weight": 0.0,
                "weighted_time": 0.0,
                "weighted_emission_height": 0.0,
                "non_downward_weight": 0.0,
                "wavelength_min_nm": None,
                "wavelength_max_nm": None,
                "zero_wavelength_bunches": 0,
            }
        elif kind == "event_end":
            current = None
        elif kind == "photons":
            if current is None:
                raise ValueError(f"photon record outside an event in {path}")
            telescope = int(record["telescope_id"])
            if record["frame"] != 1:
                raise ValueError(f"{path} must contain ground-frame photon chunks")
            columns = record["columns"]
            if not columns:
                continue
            item = events[current]["telescopes"][telescope]
            weights = np.asarray(columns["w"], dtype=np.float64)
            times = np.asarray(columns["t"], dtype=np.float64)
            heights = np.asarray(columns["zem"], dtype=np.float64)
            wavelengths = np.asarray(columns["wavelength"], dtype=np.float64)
            if not np.isfinite(weights).all() or (weights < 0).any():
                raise ValueError(f"invalid photon weight in {path}")
            if "z" in columns:
                cz = np.asarray(columns["cz"], dtype=np.float64)
                downward = cz < 0
                item["non_downward_weight"] += float(weights[~downward].sum())
                times = times[downward] - np.asarray(columns["z"], dtype=np.float64)[
                    downward
                ] / (cz[downward] * physics_constants.C_M_PER_NS)
                weights, heights, wavelengths = (
                    column[downward] for column in (weights, heights, wavelengths)
                )
            if not np.isfinite(times).all() or not np.isfinite(heights).all():
                raise ValueError(
                    f"non-finite arrival time or emission height in {path}"
                )
            item["bunches"] += len(weights)
            item["weight"] += float(weights.sum())
            item["weighted_time"] += float(weights @ times)
            item["weighted_emission_height"] += float(weights @ heights)
            if len(wavelengths):
                lower, upper = (
                    float(np.min(wavelengths)),
                    float(np.max(wavelengths)),
                )
                item["wavelength_min_nm"] = (
                    lower
                    if item["wavelength_min_nm"] is None
                    else min(item["wavelength_min_nm"], lower)
                )
                item["wavelength_max_nm"] = (
                    upper
                    if item["wavelength_max_nm"] is None
                    else max(item["wavelength_max_nm"], upper)
                )
                item["zero_wavelength_bunches"] += int(
                    np.count_nonzero(wavelengths == 0)
                )
    if run is None:
        raise ValueError(f"no run record in {path}")
    return run, events


def _close_array(left, right, *, atol=1e-6):
    a, b = np.asarray(left, dtype=float), np.asarray(right, dtype=float)
    return a.shape == b.shape and bool(np.allclose(a, b, rtol=0.0, atol=atol))


def _summarize(reference_path, candidate_path):
    ref_run, ref_events = _stream(reference_path)
    cand_run, cand_events = _stream(candidate_path)
    geometry_fields = (
        "observation_level_m",
        "n_telescopes",
        "telescope_x_m",
        "telescope_y_m",
        "telescope_z_m",
        "telescope_r_m",
        "wavelength_min_nm",
        "wavelength_max_nm",
        "refraction_applied",
        "curvature_applied",
    )
    geometry = {}
    for key in geometry_fields:
        if key not in ref_run or key not in cand_run:
            geometry[key] = {"available": False}
            continue
        left, right = ref_run[key], cand_run[key]
        matches = (
            _close_array(left, right)
            if isinstance(left, (list, tuple)) or isinstance(right, (list, tuple))
            else bool(np.isclose(float(left), float(right), rtol=0.0, atol=1e-6))
        )
        geometry[key] = {"reference": left, "candidate": right, "matches": matches}

    event_ids_match = set(ref_events) == set(cand_events)
    rows = []
    event_checks = []
    for event_id in sorted(set(ref_events) & set(cand_events)):
        ref_event, cand_event = ref_events[event_id], cand_events[event_id]
        ref_meta, cand_meta = ref_event["metadata"], cand_event["metadata"]
        header_checks = {}
        for key in ("energy_gev", "primary_id", "zenith_rad", "azimuth_rad"):
            header_checks[key] = False
            if key in ref_meta and key in cand_meta:
                header_checks[key] = bool(
                    np.isclose(
                        float(ref_meta[key]), float(cand_meta[key]), rtol=0.0, atol=1e-7
                    )
                )
        tel_ids_match = set(ref_event["telescopes"]) == set(cand_event["telescopes"])
        event_checks.append(
            {
                "event_number": event_id,
                "header_matches": header_checks,
                "telescope_ids_match": tel_ids_match,
                "reference_event": ref_meta,
                "candidate_event": cand_meta,
            }
        )
        for tel_id in sorted(
            set(ref_event["telescopes"]) & set(cand_event["telescopes"])
        ):
            ref = ref_event["telescopes"][tel_id]
            cand = cand_event["telescopes"][tel_id]
            radius_index = tel_id - 1
            radii = np.asarray(ref_run.get("telescope_r_m", []), dtype=float)
            radius_m = float(radii[radius_index]) if radius_index < len(radii) else None
            area_m2 = float(np.pi * radius_m**2) if radius_m and radius_m > 0 else None
            ref_mean_t = ref["weighted_time"] / ref["weight"] if ref["weight"] else None
            cand_mean_t = (
                cand["weighted_time"] / cand["weight"] if cand["weight"] else None
            )
            ref_density = ref["weight"] / area_m2 if area_m2 else None
            cand_density = cand["weight"] / area_m2 if area_m2 else None
            rows.append(
                {
                    "event_number": event_id,
                    "telescope_id": tel_id,
                    "reference_bunches": ref["bunches"],
                    "candidate_bunches": cand["bunches"],
                    "reference_weight_photons": ref["weight"],
                    "candidate_weight_photons": cand["weight"],
                    "reference_density_photons_m2": ref_density,
                    "candidate_density_photons_m2": cand_density,
                    "density_relative_difference": (
                        (cand_density - ref_density) / ref_density
                        if ref_density and cand_density is not None
                        else None
                    ),
                    "reference_non_downward_weight": ref["non_downward_weight"],
                    "candidate_non_downward_weight": cand["non_downward_weight"],
                    "reference_weighted_emission_height_m": (
                        ref["weighted_emission_height"] / ref["weight"]
                        if ref["weight"]
                        else None
                    ),
                    "candidate_weighted_emission_height_m": (
                        cand["weighted_emission_height"] / cand["weight"]
                        if cand["weight"]
                        else None
                    ),
                    "reference_weighted_arrival_ns": ref_mean_t,
                    "candidate_weighted_arrival_ns": cand_mean_t,
                    "arrival_difference_ns": (
                        cand_mean_t - ref_mean_t
                        if cand_mean_t is not None and ref_mean_t is not None
                        else None
                    ),
                    "telescope_radius_m": radius_m,
                    "aperture_area_m2": area_m2,
                    "reference_wavelength_range_nm": [
                        ref["wavelength_min_nm"],
                        ref["wavelength_max_nm"],
                    ],
                    "candidate_wavelength_range_nm": [
                        cand["wavelength_min_nm"],
                        cand["wavelength_max_nm"],
                    ],
                    "reference_zero_wavelength_bunches": ref["zero_wavelength_bunches"],
                    "candidate_zero_wavelength_bunches": cand[
                        "zero_wavelength_bunches"
                    ],
                }
            )

    summary = {
        "reference": str(reference_path),
        "candidate": str(candidate_path),
        "time_zero": "primary front at the observation plane; sphere rows projected along the ray to telescope centre plane at vacuum c",
        "density_definition": "sum(photon weights) / (pi * telescope_r_m^2)",
        "reference_run": ref_run,
        "candidate_run": cand_run,
        "geometry": geometry,
        "event_ids_match": event_ids_match,
        "reference_event_ids": sorted(ref_events),
        "candidate_event_ids": sorted(cand_events),
        "event_checks": event_checks,
        "per_event_telescope": rows,
    }
    summary["all_geometry_matches"] = all(
        item.get("matches", False) for item in geometry.values()
    )
    summary["all_event_header_matches"] = (
        all(
            all(item["header_matches"].values()) and item["telescope_ids_match"]
            for item in event_checks
        )
        and event_ids_match
    )
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    common.write_json(args.output, _summarize(args.reference, args.candidate))


if __name__ == "__main__":
    main()
