"""Trigger time in the photon frame: native camera vs sim_telarray mode 3 (NSB off).

Photon frame: the arrival time of the photons at the camera. sim_telarray: local trigger time plus
the time_offset of its event (both printed in the sim_telarray log, as in the MST comparison; the
EventIO telescope header version 4 is not decoded by obdeect's reader, so the readout time is not
used). Native: trigger_time of the npz (earliest group, ADC frame of the event) plus its time_origin
(photon frame), as sim_telarray's local trigger time plus time_offset.

Metrics:
- trigger_time_bias_ns: mean over triggered events of (native - sim), limit
  |mean| <= max(0.05 ns, 3 se) (trigger_time_bias_limit_exceeded). Standard error over events.
- trigger_time_sd_sim_ns, trigger_time_sd_native_ns: spread of each side (information).
- trigger_time_matched_events: events with a trigger time on both sides.
- trigger_time_count_delta: triggered events on one side only.
- trigger_time_corr: correlation of event-by-event trigger times (information).
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common

LOCAL_TRIGGER = re.compile(r"trigger \(local\) time=\s*([-\d.]+)")
TIME_OFFSET = re.compile(r"time_offset=\s*([-\d.]+)")


def sim_photon_frame_times(log_text: str) -> list[float]:
    """Local trigger + time_offset of every triggered event, in the order of the log."""
    local, offset = [], []
    for line in log_text.splitlines():
        match = LOCAL_TRIGGER.search(line)
        if match:
            local.append(float(match.group(1)))
        if "time_offset=" in line and "nominal_delay" in line:
            found = TIME_OFFSET.search(line)
            if found:
                offset.append(float(found.group(1)))
    if len(local) != len(offset):
        raise RuntimeError(
            f"sim_telarray log: {len(local)} local trigger times but {len(offset)} time offsets"
        )
    return [a + b for a, b in zip(local, offset)]


def timing_metrics(chain: dict, setup) -> dict:
    native = cc.read_native(chain["native"])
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
            ),
        )
        for n, t_sim in zip(sim_numbers, sim_times)
        if n in native_row
    ]
    if len(pairs) < 2:
        raise RuntimeError(
            "trigger timing needs at least two events triggered on both sides"
        )
    sim = np.array([p[0] for p in pairs])
    nat = np.array([p[1] for p in pairs])
    mean, _, se = cc.paired_difference(sim, nat)
    return {
        "trigger_time_bias_ns": mean,
        "trigger_time_bias_se_ns": se,
        "trigger_time_bias_limit_exceeded": cc.time_bias_exceeded(mean, se),
        "trigger_time_sd_sim_ns": float(sim.std(ddof=1)),
        "trigger_time_sd_native_ns": float(nat.std(ddof=1)),
        "trigger_time_corr": float(np.corrcoef(sim, nat)[0, 1]),
        "trigger_time_matched_events": len(pairs),
        "trigger_time_count_delta": len(
            set(native_row).symmetric_difference(sim_numbers)
        ),
    }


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
        metrics.update(timing_metrics(chain, setup))
        metrics["candidate_pipeline_complete"] = 1
    except (
        RuntimeError,
        OSError,
        ValueError,
    ) as error:  # reported in details, never a pass
        cc.write_blocked(root, metrics, details, error)
        return 0
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
