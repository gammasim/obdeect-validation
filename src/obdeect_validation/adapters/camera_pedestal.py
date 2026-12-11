"""Pedestal mean and RMS, with and without night-sky background (NSB): native camera vs sim_telarray.

The pedestal is taken from the samples before the LED pulse (case pedestal_samples, high gain) of
the same flasher events, so the NSB-off and NSB-on pedestals share one photon set. NSB-on runs
use the NSB of the model (native --nsb with the zenith auto-scale; sim_telarray with
nsb_scaling_factor=1, the same auto-scale). Reference = sim_telarray, candidate = native.

Metrics (per NSB setting, tag "off" or "nsb"):
- pedestal_<tag>_mean_difference_adc: mean over events of (native - sim) per-event pedestal mean,
  limit |mean| <= max(0.5 ADC, 3 se) (pedestal_<tag>_mean_difference_limit_exceeded).
- pedestal_<tag>_rms_relative: median over pixels of the pedestal RMS, native/sim - 1, limit 2 %
  (plan: pedestal RMS within 2 %; pedestal_<tag>_rms_limit_exceeded).
- pedestal_<tag>_event_count_delta: events on one side only.
"""

from __future__ import annotations

from pathlib import Path

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common


def pedestal_metrics(aligned: dict, pedestal, tag: str) -> dict:
    sim = cc.pedestal_summary(aligned["sim_samples"], pedestal)
    native = cc.pedestal_summary(aligned["native_samples"], pedestal)
    mean_diff, _, mean_se = cc.paired_difference(
        sim["per_event_mean_adc"], native["per_event_mean_adc"]
    )
    rms_relative = native["rms_adc_median"] / sim["rms_adc_median"] - 1.0
    n_events = len(sim["per_event_mean_adc"])

    def rms_ratio_minus_one(idx):
        s = cc.pedestal_summary(aligned["sim_samples"][idx], pedestal)
        n = cc.pedestal_summary(aligned["native_samples"][idx], pedestal)
        return n["rms_adc_median"] / s["rms_adc_median"] - 1.0

    rms_se = cc.jackknife_se(n_events, rms_ratio_minus_one)
    prefix = f"pedestal_{tag}"
    return {
        # Gate quantities: signed native - sim mean difference (ADC) and RMS ratio - 1, with
        # event-cluster standard errors (paired mean; jackknife over events for the median RMS).
        f"pedestal_{tag}_mean_diff_adc": mean_diff,
        f"pedestal_{tag}_mean_diff_adc_se": mean_se,
        f"pedestal_{tag}_mean_diff_adc_n": n_events,
        f"pedestal_{tag}_rms_ratio_minus_one": rms_relative,
        f"pedestal_{tag}_rms_ratio_minus_one_se": rms_se,
        f"pedestal_{tag}_rms_ratio_minus_one_n": n_events,
        f"{prefix}_mean_sim_adc": sim["mean_adc"],
        f"{prefix}_mean_native_adc": native["mean_adc"],
        f"{prefix}_mean_difference_adc": mean_diff,
        f"{prefix}_mean_difference_se_adc": mean_se,
        f"{prefix}_mean_difference_limit_exceeded": int(
            abs(mean_diff) > max(cc.PEDESTAL_MEAN_FLOOR_ADC, cc.SIGMA * mean_se)
        ),
        f"{prefix}_rms_sim_adc": sim["rms_adc_median"],
        f"{prefix}_rms_native_adc": native["rms_adc_median"],
        f"{prefix}_rms_relative": rms_relative,
        f"{prefix}_rms_limit_exceeded": int(abs(rms_relative) > cc.PEDESTAL_RMS_LIMIT),
        f"{prefix}_event_count_delta": len(aligned["native_only_triggered"])
        + len(aligned["sim_only"]),
    }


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
    try:
        for tag, nsb in (("off", False), ("nsb", True)):
            chain = cc.run_chain(
                setup, root, f"ped-{tag}", setup.photons, setup.events, nsb=nsb
            )
            aligned = cc.aligned_events(chain, setup.telescope_id)
            metrics.update(pedestal_metrics(aligned, setup.pedestal_samples, tag))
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
