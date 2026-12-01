"""Run matched LST camera simulations on both pilot streams."""

import argparse
import json
from pathlib import Path

import numpy as np
from eventio import SimTelFile

from obdeect_validation.adapters import common
from obdeect_validation.adapters.chain_showers import camera_events
from obdeect_validation.adapters.shower_focal import image_shape


def _simulate(work, config, *, all_apertures):
    unit = common.write_zero_depth_table(
        work, common.VALIDATION / "fixtures/unit-transmission.dat"
    )
    defines = (f"-I{config.parent}", "-DTELESCOPE=1")
    options = {
        "maximum_telescopes": 1,
        "altitude": 2156,
        "telescope_theta": 20,
        "telescope_phi": 180,
        "Bypass_Optics": 1,
        "atmospheric_transmission": unit,
        "trigger_telescopes": 1,
    }
    if all_apertures:
        # These three collection apertures represent the same LST camera.
        text = config.read_text()
        clause = "#elif TELESCOPE == 1"
        if text.count(clause) != 1 or "# include <CTAO-LSTN-01.cfg>" not in text:
            raise ValueError(
                "the all-aperture pilot requires the single LSTN-01 array export"
            )
        config = work / "CTAO-all-apertures.cfg"
        config.write_text(text.replace(clause, "#else"))
        defines = defines[:1]
        options.update(
            maximum_telescopes=3,
            force_fake_trigger=1,
            fake_trigger=0,
            nsb_scaling_factor=0,
        )
    return {
        branch: common.sim_telarray(
            work,
            work / f"{branch}-camera-input.iact",
            f"{branch}-camera" + ("-all" if all_apertures else ""),
            options,
            config=config,
            defines=defines,
        )
        for branch in ("reference", "candidate")
    }


def run(work, config):
    """Use one camera configuration and seed for both camera-frame EventIO inputs."""
    branches = {}
    for branch, output in _simulate(work, config, all_apertures=False).items():
        events = camera_events(output)
        if not events:
            raise ValueError(f"{branch} has no camera event for the smoke check")
        branches[branch] = {}
        for event_id, event in events.items():
            photoelectrons = np.asarray(event["photoelectrons"][0]["photoelectrons"])
            branches[branch][event_id] = {
                "signal_photoelectrons": int(photoelectrons.sum()),
                "lit_pixels": int(np.count_nonzero(photoelectrons)),
                "total_pixels": int(photoelectrons.size),
            }
    if branches["reference"].keys() != branches["candidate"].keys():
        raise ValueError(
            "camera smoke check requires the same triggered event on both paths"
        )
    return branches


def _camera_images(path):
    """Read PE image moments using the simulated camera's pixel centres and focal length."""
    images = {}
    with SimTelFile(path) as stream:
        for event in stream:
            shower, reuse = divmod(event["event_id"], 100)
            if reuse != 0:
                raise ValueError("camera comparison expects one core per shower")
            for index, entry in event.get("photoelectrons", {}).items():
                telescope = int(index) + 1
                if (shower, telescope) in images:
                    raise ValueError(
                        f"duplicate camera image for shower {shower}, telescope {telescope}"
                    )
                settings = stream.telescope_descriptions[telescope]["camera_settings"]
                focus = settings["focal_length"]
                x, y = (
                    np.degrees(
                        np.arctan(np.asarray(settings[key], dtype=float) / focus)
                    )
                    for key in ("pixel_x", "pixel_y")
                )
                w = np.asarray(entry["photoelectrons"], dtype=float)
                count = int(w.sum())
                shape = (
                    image_shape(
                        (count, w @ x, w @ y, w @ (x * x), w @ (x * y), w @ (y * y))
                    )
                    if np.count_nonzero(w) >= 3
                    else {}
                )
                images[shower, telescope] = {"signal_photoelectrons": count, **shape}
    return images


def run_all(work, config):
    """Compare the full camera sample with forced readout and night-sky background disabled."""
    arrivals = json.loads((work / "arrival-comparison.json").read_text())
    expected = {
        (row["event_number"], row["telescope_id"])
        for row in arrivals["per_event_telescope"]
    }
    images = {
        branch: _camera_images(output)
        for branch, output in _simulate(work, config, all_apertures=True).items()
    }
    if not expected or any(branch.keys() != expected for branch in images.values()):
        raise ValueError(
            "camera readout must contain every expected shower and telescope"
        )
    return [
        {
            "event": event,
            "telescope": telescope,
            **{branch: records[event, telescope] for branch, records in images.items()},
        }
        for event, telescope in sorted(expected)
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument(
        "--all-apertures",
        action="store_true",
        help="pilot camera study without trigger selection",
    )
    args = parser.parse_args()
    work = args.work.resolve()
    if args.all_apertures:
        common.write_json(
            work / "camera-all-comparison.json", run_all(work, args.config.resolve())
        )
    else:
        common.write_json(
            work / "camera-comparison.json", run(work, args.config.resolve())
        )


if __name__ == "__main__":
    main()
