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

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common


def event_charge(samples, pedestal, window) -> np.ndarray:
    """Charge above the pedestal per event and pixel, high gain: (events, pixels)."""
    high = np.asarray(samples, dtype=float)[:, 0]
    width = len(range(*window.indices(high.shape[-1])))
    ped = high[..., pedestal].mean(axis=-1)
    return high[..., window].sum(axis=-1) - width * ped


def flasher_metrics(aligned: dict, pedestal, window) -> dict:
    """Metrics of one aligned flasher run (see the module docstring)."""
    native_pe_event = aligned["native_pe"].sum(axis=1)
    sim_pe_event = aligned["sim_pe"].sum(axis=1)
    pe_bias, pe_se = cc.clustered_ratio_bias(native_pe_event, sim_pe_event)
    native_charge = event_charge(aligned["native_samples"], pedestal, window).sum(
        axis=1
    )
    sim_charge = event_charge(aligned["sim_samples"], pedestal, window).sum(axis=1)
    charge_bias, charge_se = cc.clustered_ratio_bias(native_charge, sim_charge)
    pixels = cc.pixel_ratio_stats(
        aligned["sim_pe"].mean(axis=0), aligned["native_pe"].mean(axis=0)
    )
    return {
        "events_native": aligned["native_events"],
        "events_reference": aligned["sim_events"],
        "events_matched": len(aligned["numbers"]),
        "event_count_delta": len(aligned["native_only_triggered"])
        + len(aligned["sim_only"]),
        "pixel_zero_mismatch": pixels["zero_mismatch"],
        "pixel_ratio_median": pixels.get("median", float("nan")),
        "pixel_ratio_std": pixels.get("std", float("nan")),
        "adc_per_pe_native": float(native_charge.sum() / native_pe_event.sum()),
        "adc_per_pe_reference": float(sim_charge.sum() / sim_pe_event.sum()),
        # Gate quantities: signed relative difference native/sim - 1, event-cluster se, n events.
        "pe_bias": pe_bias,
        "pe_bias_se": pe_se,
        "pe_bias_n": len(native_pe_event),
        "charge_bias": charge_bias,
        "charge_bias_se": charge_se,
        "charge_bias_n": len(native_charge),
    }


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
        metrics.update(flasher_metrics(aligned, setup.pedestal_samples, setup.window))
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
