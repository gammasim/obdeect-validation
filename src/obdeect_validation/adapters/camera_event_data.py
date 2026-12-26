"""Per-event data and metrics of the chunkable camera modes: stimuli (single pe, pixel flat,
linearity, pedestal NSB), flasher and trigger turn-on.

Every mode is two steps. The event data are arrays whose first axis is the event (plus counts and
the run parameters); the metrics are computed from event data only. A single run computes its
metrics from its own event data. A chunk run saves its event data (chunk_data.npz) and the merge
(camera_chunks.main) pools the event data of the chunks with camera_chunks.merge_data and calls the
same metric function. Merged metrics therefore equal the metrics of one run on the same events
(means, standard errors and bootstrap replicas use the pooled events). Verdicts are never averaged.

Keys: per-level or per-intensity arrays are prefixed "<tag>__" (tags "single", "lin<level>",
"off", "nsb<k>", "i<photons>"). Counts named in camera_chunks.SUMMED_SUFFIXES are summed when merged;
"params" (JSON with the slices, levels, photons, bootstrap replicas) must agree between chunks.
"""

from __future__ import annotations

import json

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import camera_chunks as chunks
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_methods as cm
from obdeect_validation.adapters import camera_trigger as trigger

SEP = "__"
PARAMS = "params"


# --------------------------------------------------------------------------------------------
# Parameters
# --------------------------------------------------------------------------------------------


def encode_params(params: dict) -> np.ndarray:
    """Run parameters as a 0-d string array (stored in chunk_data.npz, must agree when merged)."""
    return np.array(json.dumps(params, sort_keys=True))


def decode_params(value) -> dict:
    return json.loads(str(value))


def slice_to_list(value: slice) -> list:
    return [value.start, value.stop, value.step]


def slice_from_list(value) -> slice:
    return slice(*value)


def with_params(data: dict, params: dict) -> dict:
    """Event data plus its run parameters (returned as a new dict)."""
    return {**data, PARAMS: encode_params(params)}


def _pedestal_moments(samples, pedestal) -> tuple[np.ndarray, np.ndarray]:
    """Per event and pixel: sum and sum of squares of the high-gain pedestal samples (events, pixels)."""
    arr = np.asarray(samples)
    sums = np.empty((arr.shape[0], arr.shape[2]))
    squares = np.empty((arr.shape[0], arr.shape[2]))
    for start, stop in cc.event_blocks(arr):
        high = np.asarray(arr[start:stop, 0][..., pedestal], dtype=float)
        sums[start:stop] = high.sum(axis=2)
        squares[start:stop] = (high**2).sum(axis=2)
    return sums, squares


def _ped_count(samples, pedestal) -> int:
    return len(range(*pedestal.indices(np.asarray(samples).shape[-1])))


# --------------------------------------------------------------------------------------------
# Single pe
# --------------------------------------------------------------------------------------------


def single_pe_arrays(aligned: dict, pedestal, window) -> dict:
    """Single-pe event data from aligned events (forced trigger: every event is read out)."""
    if np.size(aligned["native_samples"]) == 0 or np.size(aligned["sim_samples"]) == 0:
        raise RuntimeError(
            "no event triggered in both simulators at this photon count: "
            f"native {aligned['native_events']} events, sim_telarray {aligned['sim_events']} "
            "triggered events, 0 aligned (sim_telarray writes triggered events only); "
            "single-pe metrics need read-out events"
        )
    ped_n_sum, ped_n_sq = _pedestal_moments(aligned["native_samples"], pedestal)
    ped_s_sum, ped_s_sq = _pedestal_moments(aligned["sim_samples"], pedestal)
    return {
        "q_native": cc.gain_charge_array(
            aligned["native_samples"], 0, pedestal, window
        ),
        "q_sim": cc.gain_charge_array(aligned["sim_samples"], 0, pedestal, window),
        "pe_native": np.asarray(aligned["native_pe"], dtype=float),
        "pe_sim": np.asarray(aligned["sim_pe"], dtype=float),
        "ped_native_sum": ped_n_sum,
        "ped_native_sumsq": ped_n_sq,
        "ped_sim_sum": ped_s_sum,
        "ped_sim_sumsq": ped_s_sq,
        "ped_samples": np.array(_ped_count(aligned["native_samples"], pedestal)),
        "n_events": np.array(len(ped_n_sum)),
    }


def single_pe_metrics_from_data(data: dict, n_boot: int) -> dict:
    """Single-pe metrics from event data (see camera_stimuli module docstring)."""
    q_n, q_s = data["q_native"], data["q_sim"]
    if q_n.size == 0 or q_s.size == 0:
        raise RuntimeError("single-pe metrics need read-out events")
    samples = int(data["ped_samples"])
    ped_native = chunks._pixel_rms_median(
        data["ped_native_sum"], data["ped_native_sumsq"], samples
    )
    ped_sim = chunks._pixel_rms_median(
        data["ped_sim_sum"], data["ped_sim_sumsq"], samples
    )
    bias, se, n = cm.pe_relative_bias_per_event(q_n, q_s)
    spectrum = cm.spectrum_distribution_test(q_n, q_s)
    gain_native = cm.two_gaussian_spe_gain(q_n.ravel())
    gain_sim = cm.two_gaussian_spe_gain(q_s.ravel())
    if not (gain_native["fit_ok"] and gain_sim["fit_ok"]):
        # The gain is defined only when both two-Gaussian fits converge: no gate value otherwise.
        raise RuntimeError(
            "two-Gaussian gain fit did not converge: "
            f"native {bool(gain_native['fit_ok'])}, sim_telarray {bool(gain_sim['fit_ok'])}"
        )
    phot_native = cm.photostatistics_gain(
        q_n.var(ddof=1), ped_native**2, float(q_n.mean())
    )
    phot_sim = cm.photostatistics_gain(q_s.var(ddof=1), ped_sim**2, float(q_s.mean()))
    gain_diff = cm.gain_ratio_minus_one(q_n, q_s)
    gain_se = cm.paired_bootstrap_se(cm.gain_ratio_minus_one, [q_n, q_s], n_boot)
    phot_diff = cm.photostat_ratio_minus_one(q_n, q_s, ped_native**2, ped_sim**2)
    phot_se = cm.paired_bootstrap_se(
        lambda a, b: cm.photostat_ratio_minus_one(a, b, ped_native**2, ped_sim**2),
        [q_n, q_s],
        n_boot,
    )
    return {
        "spe_charge_bias": bias,
        "spe_charge_bias_se": se,
        "spe_charge_bias_n": n,
        "spe_spectrum_holm_min_p": spectrum["holm_min_p"],
        "spe_spectrum_min_p": spectrum["min_p"],
        "spe_pe_per_pixel_native": float(data["pe_native"].mean()),
        "spe_pe_per_pixel_sim": float(data["pe_sim"].mean()),
        "spe_gain_native_adc": gain_native["gain_adc_per_pe"],
        "spe_gain_sim_adc": gain_sim["gain_adc_per_pe"],
        "spe_gain_fit_converged": min(gain_native["fit_ok"], gain_sim["fit_ok"]),
        "spe_gain_rel_diff": gain_diff,
        "spe_gain_rel_diff_se": gain_se,
        "spe_photostat_gain_native_adc": phot_native,
        "spe_photostat_gain_sim_adc": phot_sim,
        "spe_photostat_rel_diff": phot_diff,
        "spe_photostat_rel_diff_se": phot_se,
        "spe_bootstrap_replicas": n_boot,
    }


# --------------------------------------------------------------------------------------------
# Pixel flat
# --------------------------------------------------------------------------------------------


def pixel_flat_arrays(aligned: dict, pedestal, window) -> dict:
    return {
        "q_native": cc.gain_charge_array(
            aligned["native_samples"], 0, pedestal, window
        ),
        "q_sim": cc.gain_charge_array(aligned["sim_samples"], 0, pedestal, window),
        "n_events": np.array(len(aligned["native_samples"])),
    }


def pixel_flat_metrics_from_data(data: dict, n_boot: int) -> dict:
    q_n, q_s = data["q_native"], data["q_sim"]

    def spread_ratio(a, b):
        return (
            cm.pixel_relative_spread(a.mean(axis=0))
            / cm.pixel_relative_spread(b.mean(axis=0))
            - 1.0
        )

    return {
        "pixel_spread_native": cm.pixel_relative_spread(q_n.mean(axis=0)),
        "pixel_spread_sim": cm.pixel_relative_spread(q_s.mean(axis=0)),
        "pixel_spread_rel_diff": spread_ratio(q_n, q_s),
        "pixel_spread_rel_diff_se": cm.paired_bootstrap_se(
            spread_ratio, [q_n, q_s], n_boot
        ),
        "pixel_spread_events": int(q_n.shape[0]),
        "pixel_flat_charge_native_adc": float(q_n.mean()),
        "pixel_flat_charge_sim_adc": float(q_s.mean()),
    }


# --------------------------------------------------------------------------------------------
# Flasher
# --------------------------------------------------------------------------------------------


def pulse_fwhm(samples, pedestal) -> np.ndarray:
    """FWHM of the high-gain pixel pulse [samples] per event: median over pixels (CAL-FL-06 / FL-11).

    samples: (events, gains, pixels, samples) or (events, pixels, samples). Half-maximum crossings are
    interpolated linearly; a pixel without both crossings inside the trace is left out.
    """
    samples = np.asarray(samples)
    traces = samples[:, 0] if samples.ndim == 4 else samples
    out = np.full(len(traces), np.nan)
    for i, event in enumerate(traces):
        x = event.astype(float)
        x -= x[:, pedestal].mean(axis=1, keepdims=True)
        peak = x.argmax(axis=1)
        half = x[np.arange(len(x)), peak] / 2.0
        below = x < half[:, None]
        t = np.arange(x.shape[1])
        left = np.where(below & (t < peak[:, None]), t, -1).max(axis=1)
        right = np.where(below & (t > peak[:, None]), t, x.shape[1]).min(axis=1)
        ok = (half > 0) & (left >= 0) & (right < x.shape[1])
        if not ok.any():
            continue
        rows, lo, hi, h = np.flatnonzero(ok), left[ok], right[ok], half[ok]
        t_lo = lo + (h - x[rows, lo]) / (x[rows, lo + 1] - x[rows, lo])
        t_hi = hi - (h - x[rows, hi]) / (x[rows, hi - 1] - x[rows, hi])
        out[i] = np.median(t_hi - t_lo)
    return out


def flasher_arrays(aligned: dict, pedestal, window) -> dict:
    return {
        "pe_native": np.asarray(aligned["native_pe"], dtype=float),
        "pe_sim": np.asarray(aligned["sim_pe"], dtype=float),
        "q_native": cc.gain_charge_array(
            aligned["native_samples"], 0, pedestal, window
        ),
        "q_sim": cc.gain_charge_array(aligned["sim_samples"], 0, pedestal, window),
        "fwhm_native": pulse_fwhm(aligned["native_samples"], pedestal),
        "fwhm_sim": pulse_fwhm(aligned["sim_samples"], pedestal),
        "event_count_delta": np.array(
            len(aligned["native_only_triggered"]) + len(aligned["sim_only"])
        ),
        "events_native": np.array(int(aligned["native_events"])),
        "events_reference": np.array(int(aligned["sim_events"])),
        "n_events": np.array(len(aligned["native_pe"])),
    }


def flasher_metrics_from_data(data: dict) -> dict:
    """Flasher metrics (see camera_flasher module docstring) from event data."""
    native_pe_event = data["pe_native"].sum(axis=1)
    sim_pe_event = data["pe_sim"].sum(axis=1)
    pe_bias, pe_se = cc.clustered_ratio_bias(native_pe_event, sim_pe_event)
    native_charge = data["q_native"].sum(axis=1)
    sim_charge = data["q_sim"].sum(axis=1)
    charge_bias, charge_se = cc.clustered_ratio_bias(native_charge, sim_charge)
    pixels = cc.pixel_ratio_stats(
        data["pe_sim"].mean(axis=0), data["pe_native"].mean(axis=0)
    )
    both = np.isfinite(data["fwhm_native"]) & np.isfinite(data["fwhm_sim"])
    fwhm_bias, fwhm_se = cc.clustered_ratio_bias(
        data["fwhm_native"][both], data["fwhm_sim"][both]
    )
    return {
        "events_native": int(data["events_native"]),
        "events_reference": int(data["events_reference"]),
        "events_matched": int(data["n_events"]),
        "event_count_delta": int(data["event_count_delta"]),
        "pixel_zero_mismatch": pixels["zero_mismatch"],
        "pixel_ratio_median": pixels.get("median", float("nan")),
        "pixel_ratio_std": pixels.get("std", float("nan")),
        "adc_per_pe_native": float(native_charge.sum() / native_pe_event.sum()),
        "adc_per_pe_reference": float(sim_charge.sum() / sim_pe_event.sum()),
        # Gate quantities (signed relative difference native/sim - 1, event-cluster se, n events).
        "pe_bias": pe_bias,
        "pe_bias_se": pe_se,
        "pe_bias_n": len(native_pe_event),
        "charge_bias": charge_bias,
        "charge_bias_se": charge_se,
        "charge_bias_n": len(native_charge),
        "pulse_fwhm_native_samples": float(data["fwhm_native"][both].mean()),
        "pulse_fwhm_reference_samples": float(data["fwhm_sim"][both].mean()),
        "pulse_fwhm_bias": fwhm_bias,
        "pulse_fwhm_bias_se": fwhm_se,
        "pulse_fwhm_bias_n": int(both.sum()),
    }


# --------------------------------------------------------------------------------------------
# Trigger turn-on (flags per event; the points are those of camera_trigger)
# --------------------------------------------------------------------------------------------


def trigger_flags(
    native_numbers, triggered_native, sim_numbers
) -> tuple[np.ndarray, np.ndarray, int]:
    """Per input event (native order): triggered on the reference and on the candidate; and the
    number of reference events without an input event."""
    sim = set(sim_numbers)
    hits = {n for n, t in zip(native_numbers, triggered_native) if t}
    ref = np.array([n in sim for n in native_numbers], dtype=bool)
    cand = np.array([n in hits for n in native_numbers], dtype=bool)
    return ref, cand, len(sim - set(native_numbers))


def trigger_arrays(native_numbers, triggered_native, sim_numbers, photons: int) -> dict:
    tag = f"i{photons}"
    ref, cand, unexpected = trigger_flags(native_numbers, triggered_native, sim_numbers)
    return {
        f"{tag}{SEP}ref": ref,
        f"{tag}{SEP}cand": cand,
        f"{tag}{SEP}unexpected": np.array(unexpected),
        "n_events": np.array(len(native_numbers)),
    }


def trigger_point(data: dict, photons: int) -> dict:
    """camera_trigger turn-on point of one intensity from its event flags."""
    tag = f"i{photons}{SEP}"
    return trigger.point_from_flags(
        np.asarray(data[f"{tag}ref"], dtype=bool),
        np.asarray(data[f"{tag}cand"], dtype=bool),
        int(data[f"{tag}unexpected"]),
    )


def trigger_metrics_from_data(data: dict, intensities, margin: float) -> dict:
    """turnon metrics of camera_trigger from the event flags of every intensity."""
    points = [
        {"photons_per_led": photons, **trigger_point(data, photons)}
        for photons in intensities
    ]
    metrics = trigger.turnon_metrics(points, margin)
    trigger.require_expected_events(metrics)
    return metrics


# --------------------------------------------------------------------------------------------
# Pedestal with NSB levels
# --------------------------------------------------------------------------------------------


def pedestal_nsb_arrays(aligned_by_tag: dict, pedestal) -> dict:
    """Pedestal data per NSB tag ("off", "nsb<k>") and afterpulse hits per event (LST-CAM-09)."""
    data: dict = {}
    for tag, aligned in aligned_by_tag.items():
        n_native, n_sim = len(aligned["native_samples"]), len(aligned["sim_samples"])
        if n_native == 0 or n_sim == 0:
            raise ValueError(
                f"pedestal level {tag}: no events aligned on both sides "
                f"(native {n_native}, sim {n_sim}); the level needs a forced trigger "
                "and at least one event"
            )
        data.update(chunks.pedestal_event_data(aligned, pedestal, tag))
        n_ev = len(aligned["native_pe"])
        pixels = int(np.asarray(aligned["native_pe"]).shape[1])
        data[f"{tag}{SEP}ap_native"] = cm.afterpulse_tail(
            aligned["native_pe"], cm.AFTERPULSE_PE
        )
        data[f"{tag}{SEP}ap_sim"] = cm.afterpulse_tail(
            aligned["sim_pe"], cm.AFTERPULSE_PE
        )
        data[f"{tag}{SEP}ap_pixels"] = np.full(n_ev, float(pixels))
    data["n_events"] = np.array(len(next(iter(aligned_by_tag.values()))["native_pe"]))
    return data


def pedestal_nsb_metrics_from_data(data: dict) -> dict:
    """Pedestal per NSB level, AC residual, DC baseline rise and NSB photoelectron tail (see camera_stimuli)."""
    tags = sorted(
        {key.split(SEP)[0] for key in data if SEP in key and not key.startswith(PARAMS)}
    )
    if "off" not in tags:
        raise ValueError("the NSB-off reference (tag off) is needed")
    metrics: dict = {}
    for tag in tags:
        metrics.update(chunks.pedestal_metrics_from_data(data, tag))
    mean_n = {tag: data[f"{tag}{SEP}native_mean"] for tag in tags}
    mean_s = {tag: data[f"{tag}{SEP}sim_mean"] for tag in tags}
    for tag in tags:
        if tag == "off":
            continue
        shift_n = float(mean_n[tag].mean() - mean_n["off"].mean())
        se_n = float(
            np.hypot(
                gates.cluster_mean_se(mean_n[tag])[1],
                gates.cluster_mean_se(mean_n["off"])[1],
            )
        )
        metrics[f"ac_residual_native_{tag}_adc"] = shift_n
        metrics[f"ac_residual_native_{tag}_adc_se"] = se_n
        metrics[f"ac_residual_sim_{tag}_adc"] = float(
            mean_s[tag].mean() - mean_s["off"].mean()
        )
    rises_native = {
        float(tag[3:]): float(mean_n[tag].mean() - mean_n["off"].mean())
        for tag in tags
        if tag.startswith("nsb")
    }
    if 1.0 in rises_native and len(rises_native) >= 2:
        metrics["dc_rise_linearity_native"] = cm.dc_rise_linearity(rises_native)
    # LST-CAM-09: pixel-events with >= 4 pe in the NSB x1 events (LED light is ~1 photon per LED).
    if f"nsb1{SEP}ap_native" in data:
        hits_n = data[f"nsb1{SEP}ap_native"]
        hits_s = data[f"nsb1{SEP}ap_sim"]
        tot_n = data[f"nsb1{SEP}ap_pixels"]
        tot_s = data[f"nsb1{SEP}ap_pixels"]
        try:
            value, se = cm.cluster_ratio_of_sums(hits_n, tot_n, hits_s, tot_s)
            metrics["nsb_tail_ge4pe_rel"] = value
            metrics["nsb_tail_ge4pe_rel_se"] = se
        except ValueError:  # no tail on the sim side: no ratio (not a pass)
            pass
        metrics["nsb_tail_ge4pe_native_fraction"] = float(hits_n.sum() / tot_n.sum())
        metrics["nsb_tail_ge4pe_sim_fraction"] = float(hits_s.sum() / tot_s.sum())
    return metrics


# --------------------------------------------------------------------------------------------
# Linearity (one tag per intensity level)
# --------------------------------------------------------------------------------------------


def linearity_arrays(
    tag: str, aligned: dict, pedestal, window, fadc_max, timing_pairs
) -> dict:
    """Linearity event data of one level. timing_pairs: (sim, native) matched trigger times, or
    None when the level has too few triggers (camera_timing raises for those)."""
    native, sim = aligned["native_samples"], aligned["sim_samples"]
    q_n = cc.gain_charge_array(native, 0, pedestal, window)
    q_s = cc.gain_charge_array(sim, 0, pedestal, window)
    out = {
        f"{tag}{SEP}q_native": q_n,
        f"{tag}{SEP}q_sim": q_s,
        f"{tag}{SEP}pe_native": np.asarray(aligned["native_pe"], dtype=float),
        f"{tag}{SEP}pe_sim": np.asarray(aligned["sim_pe"], dtype=float),
        f"{tag}{SEP}event_count_delta": np.array(
            len(aligned["native_only_triggered"]) + len(aligned["sim_only"])
        ),
        f"{tag}{SEP}n_events": np.array(len(q_n)),
    }
    sim_t, nat_t = (np.empty(0), np.empty(0)) if timing_pairs is None else timing_pairs
    out[f"{tag}{SEP}t_sim"] = np.asarray(sim_t, dtype=float)
    out[f"{tag}{SEP}t_native"] = np.asarray(nat_t, dtype=float)
    if native.shape[1] >= 2 and fadc_max is not None:
        out[f"{tag}{SEP}sw_native"] = cm.switch_fraction(native[:, 0], fadc_max)
        out[f"{tag}{SEP}sw_sim"] = cm.switch_fraction(sim[:, 0], fadc_max)
        clip = cm.clipping_mismatch(native[:, 0], sim[:, 0], fadc_max)
        out[f"{tag}{SEP}clip_above"] = np.array(clip["above_max"])
        out[f"{tag}{SEP}clip_mismatch"] = np.array(clip["clip_mismatch"])
        out[f"{tag}{SEP}lg_native"] = cc.gain_charge_array(native, 1, pedestal, window)
        out[f"{tag}{SEP}hg_clipped_native"] = native[:, 0].max(axis=-1) >= fadc_max
        out[f"{tag}{SEP}lg_sim"] = cc.gain_charge_array(sim, 1, pedestal, window)
        out[f"{tag}{SEP}hg_clipped_sim"] = sim[:, 0].max(axis=-1) >= fadc_max
    return out


def hg_lg_ratio_metrics(data: dict, levels) -> dict:
    """HG/LG charge ratio of both tools and its relative difference (NC-REQ-02).

    Pixel-events with truth pe in cm.HG_LG_OVERLAP_PE and an unclipped high gain, pooled over the
    levels; the standard error is clustered by event (paired events of the two tools).
    """
    lo, hi = cm.HG_LG_OVERLAP_PE
    sums: dict[str, list] = {
        f"{gain}_{tool}": [] for tool in ("native", "sim") for gain in ("hg", "lg")
    }
    for level in levels:
        tag = f"lin{level:g}{SEP}"
        if f"{tag}lg_sim" not in data:
            return {}
        for tool in ("native", "sim"):
            pe = data[f"{tag}pe_{tool}"]
            keep = (
                (pe >= lo) & (pe <= hi) & ~data[f"{tag}hg_clipped_{tool}"].astype(bool)
            )
            sums[f"hg_{tool}"].append(
                np.where(keep, data[f"{tag}q_{tool}"], 0).sum(axis=1)
            )
            sums[f"lg_{tool}"].append(
                np.where(keep, data[f"{tag}lg_{tool}"], 0).sum(axis=1)
            )
    total = {key: np.concatenate(value) for key, value in sums.items()}
    if not (total["lg_native"].sum() > 0 and total["lg_sim"].sum() > 0):
        return {}
    value, se = gates.paired_ratio_difference(
        total["hg_native"], total["lg_native"], total["hg_sim"], total["lg_sim"]
    )
    return {
        "hg_lg_ratio_native": float(
            total["hg_native"].sum() / total["lg_native"].sum()
        ),
        "hg_lg_ratio_sim": float(total["hg_sim"].sum() / total["lg_sim"].sum()),
        "hg_lg_ratio_rel_diff": value,
        "hg_lg_ratio_rel_diff_se": se,
    }


def linearity_metrics_from_data(data: dict, params: dict) -> dict:
    """Linearity, gain switching, timing, intensity resolution and transfer function (see camera_stimuli)."""
    n_boot = int(params["n_boot"])
    margins = params["margins"]
    cells = float(params["cells"])
    photons_by_level = {float(k): int(v) for k, v in params["photons_by_level"].items()}
    levels = sorted(float(x) for x in params["levels"])
    metrics: dict = {}
    rows: dict[str, list[dict]] = {"charge": [], "switch": [], "resolution": []}
    pe_native_mean: dict[float, float] = {}
    pe_sim_mean: dict[float, float] = {}
    pe_sum_native: list[np.ndarray] = []
    pe_sum_sim: list[np.ndarray] = []
    for level in levels:
        tag = f"lin{level:g}"
        key = lambda name, t=tag: f"{t}{SEP}{name}"
        q_n = data[key("q_native")]
        q_s = data[key("q_sim")]
        pe_n, pe_s = data[key("pe_native")], data[key("pe_sim")]
        qsum_n, qsum_s = q_n.sum(axis=1), q_s.sum(axis=1)
        bias, se = cc.clustered_ratio_bias(qsum_n, qsum_s)
        pe_n_sum, pe_s_sum = pe_n.sum(axis=1), pe_s.sum(axis=1)
        pe_bias, pe_se = cc.clustered_ratio_bias(pe_n_sum, pe_s_sum)
        pe_native_mean[level] = float(pe_n.mean())
        pe_sim_mean[level] = float(pe_s.mean())
        pe_sum_native.append(pe_n_sum)
        pe_sum_sim.append(pe_s_sum)
        n = len(qsum_n)
        metrics.update(
            {
                f"{tag}_charge_bias": bias,
                f"{tag}_charge_bias_se": se,
                f"{tag}_charge_bias_n": n,
                f"{tag}_pe_bias": pe_bias,
                f"{tag}_pe_bias_se": pe_se,
                f"{tag}_pe_native_mean": pe_native_mean[level],
                f"{tag}_pe_sim_mean": pe_sim_mean[level],
                f"{tag}_event_count_delta": int(data[key("event_count_delta")]),
            }
        )
        rows["charge"].append({"value": bias, "se": se, "level": level, "n": n})
        # Intensity resolution (B-TEL-1010): sigma/mean of the charge sum per event, relative diff.
        if n >= 2 and qsum_s.size >= 2 and qsum_n.mean() > 0 and qsum_s.mean() > 0:
            res_n = float(qsum_n.std(ddof=1) / qsum_n.mean())
            res_s = float(qsum_s.std(ddof=1) / qsum_s.mean())
            res_diff = res_n / res_s - 1.0
            res_se = cm.paired_bootstrap_se(
                lambda a, b: (
                    (a.std(ddof=1) / a.mean()) / (b.std(ddof=1) / b.mean()) - 1.0
                ),
                [qsum_n, qsum_s],
                n_boot,
            )
            metrics[f"{tag}_resolution_native"] = res_n
            metrics[f"{tag}_resolution_sim"] = res_s
            metrics[f"{tag}_resolution_rel_diff"] = res_diff
            metrics[f"{tag}_resolution_rel_diff_se"] = res_se
            rows["resolution"].append(
                {"value": res_diff, "se": res_se, "level": level, "n": n}
            )
        # Trigger time per intensity (LST-CAM-06, NC-CAM-04, SST-CAM-06): camera_timing's metric
        # (record only here: the timing case gates it).
        if data[key("t_sim")].size >= 2:
            t = chunks.timing_metrics_from_data(
                chunks.timing_event_data(data[key("t_sim")], data[key("t_native")], 0)
            )
            metrics[f"{tag}_trigger_time_diff_ns"] = t["trigger_time_diff_ns"]
            metrics[f"{tag}_trigger_time_diff_ns_se"] = t["trigger_time_diff_ns_se"]
            metrics[f"{tag}_trigger_time_diff_ns_n"] = t["trigger_time_diff_ns_n"]
        else:  # too few triggers at this level: no gate value
            metrics[f"{tag}_trigger_time_note"] = 0
        if key("sw_native") in data:
            pix = pe_n.shape[1]
            sw_n, sw_s = data[key("sw_native")], data[key("sw_sim")]
            diff, diff_se = cm.fraction_difference(
                sw_n * pix,
                np.full(sw_n.size, float(pix)),
                sw_s * pix,
                np.full(sw_s.size, float(pix)),
            )
            metrics[f"{tag}_switch_fraction_diff"] = diff
            metrics[f"{tag}_switch_fraction_diff_se"] = diff_se
            metrics[f"{tag}_switch_fraction_native"] = float(sw_n.mean())
            metrics[f"{tag}_switch_fraction_sim"] = float(sw_s.mean())
            rows["switch"].append(
                {"value": diff, "se": diff_se, "level": level, "n": n}
            )
            metrics[f"{tag}_clip_mismatch"] = int(data[key("clip_mismatch")])
            metrics[f"{tag}_above_max"] = int(data[key("clip_above")])
            try:
                metrics[f"{tag}_lg_hg_ratio_native"] = cm.lg_hg_ratio(
                    pe_n, data[key("lg_native")], q_n, data[key("hg_clipped_native")]
                )
            except ValueError:
                pass  # no pixel-events in the overlap window at this level
    metrics.update(hg_lg_ratio_metrics(data, levels))
    for name, key in (
        ("lin_charge_bias_worst", "charge"),
        ("lin_resolution_rel_worst", "resolution"),
        ("lin_switch_fraction_diff_worst", "switch"),
    ):
        if not rows[key]:
            continue
        if key not in margins:
            raise ValueError(f"linearity: margin {key!r} missing (case --margins)")
        worst = gates.worst_by_verdict(rows[key], margins[key])
        metrics[name] = worst["value"]
        metrics[f"{name}_se"] = worst["se"]
        metrics[f"{name}_n"] = worst["n"]
        metrics[f"{name}_level"] = worst["level"]
    # B-TEL-1390 transfer function: output pe sum per event against the photon count (input).
    if len(levels) >= 3:
        photons = [float(photons_by_level[lv]) for lv in levels]
        dev_n, dev_s, tf_se = cm.transfer_difference_bootstrap(
            pe_sum_native, pe_sum_sim, photons, n_boot=n_boot
        )
        metrics["tf_dev_native"] = dev_n
        metrics["tf_dev_sim"] = dev_s
        metrics["tf_dev_diff"] = dev_n - dev_s
        metrics["tf_dev_diff_se"] = tf_se
    # Saturation scale (SiPM cells): pe per level relative to the linear expectation from photons.
    if cells > 0 and levels:
        base = levels[0]
        pe_linear = {
            lv: pe_native_mean[base] * photons_by_level[lv] / photons_by_level[base]
            for lv in levels
        }
        pe_lin = np.array([pe_linear[lv] for lv in levels])
        pe_obs_n = np.array([pe_native_mean[lv] for lv in levels])
        pe_obs_s = np.array([pe_sim_mean[lv] for lv in levels])
        metrics["sat_scale_dev_native"] = cm.saturation_deviation(
            pe_obs_n, pe_lin, cells
        )
        metrics["sat_scale_dev_sim"] = cm.saturation_deviation(pe_obs_s, pe_lin, cells)
    return metrics
