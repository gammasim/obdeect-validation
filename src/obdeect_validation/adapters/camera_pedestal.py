"""Pedestal mean and RMS, with and without night-sky background (NSB): native camera vs sim_telarray.

The pedestal is taken from the samples before the LED pulse (case pedestal_samples, high gain) of
the same flasher events, so the NSB-off and NSB-on pedestals share one photon set. NSB-on runs
use the NSB of the model (native --nsb with the zenith auto-scale; sim_telarray with
nsb_scaling_factor=1, the same auto-scale). Reference = sim_telarray, candidate = native.

Metrics (per NSB setting, tag "off" or "nsb"; the case file holds the limits):
- pedestal_<tag>_mean_diff_adc (+ _se): mean over events of (native - sim) per-event pedestal mean.
- pedestal_<tag>_rms_ratio_minus_one (+ _se): median over pixels of the pedestal RMS, native/sim - 1;
  the se is a jackknife over events.
- pedestal_<tag>_event_count_delta: events on one side only.
"""

from __future__ import annotations

from pathlib import Path

from obdeect_validation.adapters import camera_chunks, common
from obdeect_validation.adapters import camera_common as cc


def pedestal_metrics(aligned: dict, pedestal, tag: str) -> dict:
    """Metrics of one NSB setting (the pooled-data formulas of camera_chunks, one chunk)."""
    data = camera_chunks.pedestal_event_data(aligned, pedestal, tag)
    return camera_chunks.pedestal_metrics_from_data(data, tag)


def main(argv=None) -> int:
    parser = cc.base_parser(
        "Pedestal mean and RMS with and without NSB, native vs sim_telarray mode 3"
    )
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    metrics = {"candidate_pipeline_complete": 0}
    details = cc.collect_details(
        setup, {"case": "pedestal", "nsb_zenith_deg": setup.zenith_deg}
    )
    chunk_data: dict = {}
    try:
        for tag, nsb in (("off", False), ("nsb", True)):
            chain = cc.run_chain(
                setup, root, f"ped-{tag}", setup.photons, setup.events, nsb=nsb
            )
            aligned = cc.aligned_events(chain, setup.telescope_id)
            data = camera_chunks.pedestal_event_data(
                aligned, setup.pedestal_samples, tag
            )
            chunk_data.update(data)
            metrics.update(camera_chunks.pedestal_metrics_from_data(data, tag))
        metrics["candidate_pipeline_complete"] = 1
    except (
        RuntimeError,
        OSError,
        ValueError,
    ) as error:  # reported in details, never a pass
        cc.write_blocked(root, metrics, details, error)
        return 0
    camera_chunks.save_chunk_data(root, chunk_data)
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
