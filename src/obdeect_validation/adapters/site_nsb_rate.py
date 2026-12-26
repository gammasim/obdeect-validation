"""SITE-NSB-01 / 06 / 09: NSB photoelectron rate from the pedestal variance, native vs sim_telarray.

Camera-only runs of camera_stimuli (same photon stream for both, forced readout) with NSB off and
with NSB at each multiplier and zenith angle. The pixel pedestal variance over events and pedestal
samples, averaged over pixels, minus its NSB-off value is proportional to the pixel p.e. rate (same
single-p.e. response in both tools), so

    rate_ratio_minus_one = (var_on - var_off)_native / (var_on - var_off)_sim_telarray - 1

with an event-jackknife standard error. At NSB x1 both tools apply the model's zenith auto-scale.
The pedestal RMS ratio with NSB on is written as mean_rms_ratio (root of the mean pixel variance;
its jackknife error is reliable, unlike that of the median pixel RMS of camera_chunks, which is
recorded too).
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_chunks, common
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_stimuli as stimuli


def mean_variance(sums, sumsq, samples: int) -> float:
    """Mean over pixels of the sample variance over events and pedestal samples."""
    n = sums.shape[0] * samples
    total, total_sq = sums.sum(axis=0), sumsq.sum(axis=0)
    return float(np.mean((total_sq - total**2 / n) / (n - 1)))


def rate_ratio(on: dict, off: dict) -> tuple[float, float]:
    """(native / sim NSB variance excess - 1, jackknife standard error) of two pedestal data sets."""
    samples = int(on["samples"])

    def excess(side, index):
        values = [
            mean_variance(
                data[f"{side}_sum"][index], data[f"{side}_sumsq"][index], samples
            )
            for data in (on, off)
        ]
        return values[0] - values[1]

    def statistic(index):
        return excess("native", index) / excess("sim", index) - 1.0

    events = len(on["sim_sum"])
    everything = np.arange(events)
    return statistic(everything), cc.jackknife_se(events, statistic)


def rms_ratio(on: dict) -> tuple[float, float]:
    """(native / sim pedestal RMS - 1, jackknife se), RMS = root of the mean pixel variance."""
    samples = int(on["samples"])

    def statistic(index):
        native, sim = (
            mean_variance(on[f"{s}_sum"][index], on[f"{s}_sumsq"][index], samples)
            for s in ("native", "sim")
        )
        return float(np.sqrt(native / sim)) - 1.0

    events = len(on["sim_sum"])
    everything = np.arange(events)
    return statistic(everything), cc.jackknife_se(events, statistic)


def pedestal_data(chain, setup, tag: str):
    """Per-event pedestal sums of one chain and the camera_chunks metrics of the setting."""
    aligned = cc.aligned_events(chain, setup.telescope_id)
    data = camera_chunks.pedestal_event_data(aligned, setup.pedestal_samples, tag)
    sep = camera_chunks.SEP
    out = {
        key: data[f"{tag}{sep}{key}"]
        for key in ("sim_sum", "sim_sumsq", "native_sum", "native_sumsq")
    }
    out["samples"] = data[f"{tag}{sep}ped_samples"]
    return out, camera_chunks.pedestal_metrics_from_data(data, tag)


def analyse(root: Path, args):
    setup = cc.setup_from_args(args)
    levels = [float(v) for v in args.nsb_levels.split(",")]
    zeniths = [float(v) for v in args.zeniths.split(",")]
    metrics, details = {}, cc.collect_details(setup, {"case": "nsb-rate"})

    def run(one, work, tag, scale):
        chain = stimuli.run_level(
            one, work, tag, one.photons, one.events, scale, forced_trigger=True
        )
        return pedestal_data(chain, one, tag)

    off, _ = run(setup, root / "nsb-off", "ped-off", 0.0)
    for zenith in zeniths:
        one = dataclasses.replace(setup, zenith_deg=zenith)
        for level in levels:
            tag = f"nsb{level:g}_z{zenith:g}"
            on, pedestal = run(one, root / tag, tag, level)
            value, se = rate_ratio(on, off)
            metrics[f"{tag}_rate_ratio_minus_one"] = value
            metrics[f"{tag}_rate_ratio_minus_one_se"] = se
            for name, number in pedestal.items():
                if name.startswith(f"pedestal_{tag}_rms_ratio_minus_one"):
                    metrics[name] = number
            value, se = rms_ratio(on)
            metrics[f"{tag}_mean_rms_ratio_minus_one"] = value
            metrics[f"{tag}_mean_rms_ratio_minus_one_se"] = se
            samples = int(on["samples"])
            for side in ("sim", "native"):
                metrics[f"{tag}_variance_excess_{side}_adc2"] = mean_variance(
                    on[f"{side}_sum"], on[f"{side}_sumsq"], samples
                ) - mean_variance(off[f"{side}_sum"], off[f"{side}_sumsq"], samples)
    return metrics, details


def main(argv=None) -> int:
    parser = cc.base_parser("NSB rate from pedestal variance, native vs sim_telarray")
    parser.add_argument("--nsb-levels", default="1")
    parser.add_argument("--zeniths", default="20")
    args = parser.parse_args(argv)
    root = Path.cwd().resolve()
    metrics, details = analyse(root, args)
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
