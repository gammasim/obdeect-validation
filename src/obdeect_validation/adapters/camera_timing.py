"""Trigger time in the photon frame: native camera vs sim_telarray mode 3 (NSB off).

Photon frame: the arrival time of the photons at the camera. sim_telarray: local trigger time plus
the time_offset of its event (both printed in the sim_telarray log, as in the MST comparison; the
EventIO telescope header version 4 is not decoded by obdeect's reader, so the readout time is not
used). Native: trigger_time of the npz (earliest group, ADC frame of the event) plus its time_origin
(photon frame), as sim_telarray's local trigger time plus time_offset.

Metrics:
- trigger_time_diff_ns (+ _se): mean over matched events of (native - sim); standard error over events.
- trigger_time_sd_sim_ns, trigger_time_sd_native_ns: spread of each side (information).
- trigger_time_matched_events: events with a trigger time on both sides.
- trigger_time_count_delta: triggered events on one side only.
- trigger_time_corr: correlation of event-by-event trigger times (information).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_chunks, common
from obdeect_validation.adapters import camera_common as cc

#: Photon-frame trigger times of a sim_telarray log (defined in camera_common, re-exported here).
sim_photon_frame_times = cc.sim_photon_frame_times


def timing_pairs(chain: dict, setup) -> tuple[np.ndarray, np.ndarray, int]:
    """Matched photon-frame trigger times (sim, native) and the count of events on one side only."""
    native = cc.read_camera_npz(chain["native"])
    native_row = {
        int(number): i
        for i, number in enumerate(native["event"])
        if native["triggered"][i]
    }
    # The log and EventIO use reference output order.
    sim_events = cc.telescope_events(
        cc.read_eventio(chain["simtel"]), setup.telescope_id
    )
    sim_numbers = [cc.sim_event_number(i) for i in sim_events]
    sim_times = sim_photon_frame_times(chain["simtel_log"].read_text(errors="replace"))
    if len(sim_times) != len(sim_numbers):
        raise RuntimeError(
            f"{len(sim_times)} sim_telarray trigger times for {len(sim_numbers)} triggered events"
        )
    pairs = [
        (
            t_sim,
            float(
                native["trigger_time"][native_row[n]]
                + native["time_origin"][native_row[n]]
                # analysis-level injection (candidate trigger time shift)
                + getattr(setup, "inject_time_shift_ns", 0.0)
            ),
        )
        for n, t_sim in zip(sim_numbers, sim_times)
        if n in native_row
    ]
    if len(pairs) < 2:
        raise RuntimeError(
            "trigger timing needs at least two events triggered on both sides"
        )
    count_delta = len(set(native_row).symmetric_difference(sim_numbers))
    return (
        np.array([p[0] for p in pairs]),
        np.array([p[1] for p in pairs]),
        count_delta,
    )


def timing_metrics(chain: dict, setup) -> dict:
    sim, nat, count_delta = timing_pairs(chain, setup)
    return camera_chunks.timing_metrics_from_data(
        camera_chunks.timing_event_data(sim, nat, count_delta)
    )


def main(argv=None) -> int:
    parser = cc.base_parser(
        "Photon-frame trigger time, native camera vs sim_telarray mode 3"
    )
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    metrics = {"candidate_pipeline_complete": 0}
    details = cc.collect_details(setup, {"case": "timing"})
    try:
        chain = cc.run_chain(
            setup, root, "timing", setup.photons, setup.events, nsb=False
        )
        sim, nat, count_delta = timing_pairs(chain, setup)
        data = camera_chunks.timing_event_data(sim, nat, count_delta)
        metrics.update(camera_chunks.timing_metrics_from_data(data))
        metrics["candidate_pipeline_complete"] = 1
    except (
        RuntimeError,
        OSError,
        ValueError,
    ) as error:  # reported in details, never a pass
        cc.write_blocked(root, metrics, details, error)
        return 0
    camera_chunks.save_chunk_data(root, data)
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
