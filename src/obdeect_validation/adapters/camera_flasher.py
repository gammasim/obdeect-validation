"""Flasher yield and charge: native camera vs sim_telarray (mode 3), identical camera-frame photons.

One LED per pixel at uniform random camera-frame positions; each event gives the same photons to
both simulators (camera_common.make_photons). Reference = sim_telarray, candidate = native.

Metrics (the case file holds every limit; the adapter writes values and standard errors only):
- candidate_pipeline_complete: 1 when both chains and the metrics ran.
- event_count_delta: events on one side only (native triggered events vs sim_telarray events).
- pe_bias, pe_bias_se: sum(native pe) / sum(sim pe) - 1 over matched events, with the
  cluster-robust standard error (clusters = events).
- pixel_zero_mismatch: pixels with signal on one side only (pixel assignment; expected 0).
- charge_bias, charge_bias_se: sum(native charge) / sum(sim charge) - 1, charge = high-gain window sum
  minus the pedestal (case window and pedestal_samples).
- pixel_ratio_median, pixel_ratio_std: per-pixel native/sim mean pe over pixels with >= 5 pe
  (information; the QE scatter of each simulator is the expected spread, see the design note).

Usage (inside the container, in an empty case directory): see cases/camera/*.json.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_chunks, common
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_event_data as ced


def event_charge(samples, pedestal, window) -> np.ndarray:
    """Charge above the pedestal per event and pixel, high gain: (events, pixels)."""
    return cc.gain_charge_array(samples, 0, pedestal, window)


def flasher_metrics(aligned: dict, pedestal, window) -> dict:
    """Metrics of one aligned flasher run (see the module docstring), from camera_event_data."""
    data = ced.flasher_arrays(aligned, pedestal, window)
    return ced.flasher_metrics_from_data(data)


def main(argv=None) -> int:
    parser = cc.base_parser(
        "Flasher yield and charge, native camera vs sim_telarray mode 3"
    )
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    metrics = {"candidate_pipeline_complete": 0}
    details = cc.collect_details(setup, {"case": "flasher"})
    try:
        chain = cc.run_chain(
            setup, root, "flasher", setup.photons, setup.events, nsb=False
        )
        aligned = cc.aligned_events(chain, setup.telescope_id)
        data = ced.flasher_arrays(aligned, setup.pedestal_samples, setup.window)
        metrics.update(ced.flasher_metrics_from_data(data))
        chunk_data = ced.with_params(
            data,
            {
                "pedestal": ced.slice_to_list(setup.pedestal_samples),
                "window": ced.slice_to_list(setup.window),
            },
        )
        camera_chunks.save_chunk_data(root, chunk_data)
        metrics["candidate_pipeline_complete"] = 1
        details["pixels"] = chain["pixels"]
        details["native_model"] = str(chain["model"])
        details["native_model_sha256"] = common.sha256(chain["model"])
        details["event_numbers_only_native"] = aligned["native_only_triggered"]
        details["event_numbers_only_reference"] = aligned["sim_only"]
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
