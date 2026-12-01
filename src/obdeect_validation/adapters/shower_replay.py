"""Create a fixed-depth toy-shower replay from one-core CORSIKA event headers."""

import argparse
import json
import math
from pathlib import Path

from obdeect.propagation import AtmosphereProfile
from obdeect.stream import Reader

from obdeect_validation.adapters import common


def replay(reference, template):
    """Match primary and telescope geometry and align the time origin at the primary front."""
    run = json.loads(template.read_text())
    for key in ("model", "atmosphere"):
        run[key] = str((template.parent / run[key]).resolve())
    profile = AtmosphereProfile(run["atmosphere"])
    run["events"] = []
    have_run = False
    for record in Reader(str(reference)):
        kind = record["type"]
        if kind == "run":
            if have_run:
                raise ValueError("expected one CORSIKA run")
            have_run = True
            metadata = record["metadata"]
            run["observation_level_m"] = metadata["observation_level_m"]
            run["wavelength_nm"] = [
                metadata["wavelength_min_nm"],
                metadata["wavelength_max_nm"],
            ]
            positions = zip(
                metadata["telescope_x_m"],
                metadata["telescope_y_m"],
                metadata["telescope_z_m"],
                metadata["telescope_r_m"],
                strict=True,
            )
            run["telescopes"] = [
                {
                    "id": i,
                    "centre_m": [float(x), float(y), float(z)],
                    "radius_m": float(radius),
                }
                for i, (x, y, z, radius) in enumerate(positions, 1)
            ]
        elif kind == "event":
            metadata = record["metadata"]
            zenith = metadata["zenith_rad"]
            if len(metadata["core_x_m"]) != 1 or len(metadata["core_y_m"]) != 1:
                raise ValueError("expected one core per shower")
            height = abs(metadata["first_interaction_m"])
            if (
                not run["observation_level_m"] < height <= profile.top_m
                or math.cos(zenith) <= 0
            ):
                raise ValueError(
                    "first interaction lies outside the supported flight path"
                )
            theta_deg = math.degrees(zenith)
            run["events"].append(
                {
                    "id": metadata["event_number"],
                    "energy_gev": metadata["energy_gev"],
                    # EVTH stores radians as float32.
                    "zenith_deg": round(theta_deg, 5),
                    "azimuth_deg": math.degrees(metadata["azimuth_rad"]),
                    "core_xy_m": [
                        float(metadata["core_x_m"][0]),
                        float(metadata["core_y_m"][0]),
                    ],
                    "first_interaction_g_cm2": profile.thickness(height)
                    / math.cos(zenith),
                }
            )
    if not run["events"]:
        raise ValueError("no CORSIKA showers found")
    return run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "reference", type=Path, help="CORSIKA-imported ground-frame .pst"
    )
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--empirical-depths", type=Path)
    args = parser.parse_args()
    config = replay(args.reference, args.template)
    common.write_json(args.output, config)
    if args.empirical_depths is not None:
        cells = {
            (event["energy_gev"], event["zenith_deg"]) for event in config["events"]
        }
        if len(cells) != 1:
            raise ValueError(
                "an empirical depth distribution needs one energy and zenith cell"
            )
        energy_gev, zenith_deg = cells.pop()
        common.write_json(
            args.empirical_depths,
            {
                "version": 1,
                "depths_g_cm2": [
                    event["first_interaction_g_cm2"] for event in config["events"]
                ],
                "provenance": {
                    "source_sha256": common.sha256(args.reference),
                    "energy_gev": energy_gev,
                    "zenith_deg": zenith_deg,
                },
            },
        )


if __name__ == "__main__":
    main()
