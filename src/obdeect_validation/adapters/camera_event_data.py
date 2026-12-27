"""Per-event data and metrics of the chunkable camera modes (stimuli, flasher, trigger turn-on).

Each mode has an *_arrays function (first axis: event, plus counts) and a *_metrics_from_data
function, used by single runs and by the chunk merge (camera_chunks) alike. Per-level arrays are
prefixed "<tag>__" (tags "single", "lin<level>", "off", "nsb<k>", "i<photons>"); "params" (JSON with
slices, levels, photons, bootstrap replicas) must agree between chunks.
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
TOOLS = ("native", "sim")


def decode_params(value) -> dict:
    return json.loads(str(value))


def slice_to_list(value: slice) -> list:
    return [value.start, value.stop, value.step]


def window_params(setup) -> dict:
    """Pedestal samples and charge window of a run (must agree between chunks)."""
    return {
        "pedestal": slice_to_list(setup.pedestal_samples),
        "window": slice_to_list(setup.window),
    }


def with_params(data: dict, params: dict) -> dict:
    """Event data plus its run parameters as a 0-d JSON string array (a new dict)."""
    return {**data, PARAMS: np.array(json.dumps(params, sort_keys=True))}


def _charges(aligned: dict, pedestal, window) -> dict:
    """High-gain charge per event and pixel of both tools (q_native, q_sim)."""
    return {
        f"q_{tool}": cc.gain_charge_array(
            aligned[f"{tool}_samples"], 0, pedestal, window
        )
        for tool in TOOLS
    }


def _pe(aligned: dict) -> dict:
    return {
        f"pe_{tool}": np.asarray(aligned[f"{tool}_pe"], dtype=float) for tool in TOOLS
    }


def _count_delta(aligned: dict) -> np.ndarray:
    return np.array(len(aligned["native_only_triggered"]) + len(aligned["sim_only"]))


def single_pe_arrays(aligned: dict, pedestal, window) -> dict:
    """Single-pe event data from aligned events (forced trigger: every event is read out)."""
    if any(np.size(aligned[f"{tool}_samples"]) == 0 for tool in TOOLS):
        raise RuntimeError(
            "no event triggered in both simulators at this photon count: "
            f"native {aligned['native_events']} events, sim_telarray {aligned['sim_events']} "
            "triggered events, 0 aligned (sim_telarray writes triggered events only); "
            "single-pe metrics need read-out events"
        )
    data = {**_charges(aligned, pedestal, window), **_pe(aligned)}
    for tool in TOOLS:
        data[f"ped_{tool}_sum"], data[f"ped_{tool}_sumsq"] = cc.pedestal_moments(
            aligned[f"{tool}_samples"], pedestal
        )
    n_samples = np.shape(aligned["native_samples"])[-1]
    data["ped_samples"] = np.array(len(range(*pedestal.indices(n_samples))))
    data["n_events"] = np.array(len(data["q_native"]))
    return data


def single_pe_metrics_from_data(data: dict, n_boot: int) -> dict:
    """Single-pe metrics from event data (see camera_stimuli module docstring)."""
    q_n, q_s = data["q_native"], data["q_sim"]
    if q_n.size == 0 or q_s.size == 0:
        raise RuntimeError("single-pe metrics need read-out events")
    ped_n, ped_s = (
        chunks.pixel_rms_median(
            data[f"ped_{tool}_sum"],
            data[f"ped_{tool}_sumsq"],
            int(data["ped_samples"]),
        )
        for tool in TOOLS
    )
    bias, se, n = cm.pe_relative_bias_per_event(q_n, q_s)
    spectrum = cm.spectrum_distribution_test(q_n, q_s)
    gain_n, gain_s = (cm.two_gaussian_spe_gain(q.ravel()) for q in (q_n, q_s))
    if not (gain_n["fit_ok"] and gain_s["fit_ok"]):
        # The gain is defined only when both two-Gaussian fits converge: no gate value otherwise.
        raise RuntimeError(
            "two-Gaussian gain fit did not converge: "
            f"native {bool(gain_n['fit_ok'])}, sim_telarray {bool(gain_s['fit_ok'])}"
        )

    def photostat_diff(a, b):
        return cm.photostat_ratio_minus_one(a, b, ped_n**2, ped_s**2)

    return {
        "spe_charge_bias": bias,
        "spe_charge_bias_se": se,
        "spe_charge_bias_n": n,
        "spe_spectrum_holm_min_p": spectrum["holm_min_p"],
        "spe_spectrum_min_p": spectrum["min_p"],
        "spe_pe_per_pixel_native": float(data["pe_native"].mean()),
        "spe_pe_per_pixel_sim": float(data["pe_sim"].mean()),
        "spe_gain_native_adc": gain_n["gain_adc_per_pe"],
        "spe_gain_sim_adc": gain_s["gain_adc_per_pe"],
        "spe_gain_fit_converged": min(gain_n["fit_ok"], gain_s["fit_ok"]),
        "spe_gain_rel_diff": cm.gain_ratio_minus_one(q_n, q_s),
        "spe_gain_rel_diff_se": cm.paired_bootstrap_se(
            cm.gain_ratio_minus_one, [q_n, q_s], n_boot
        ),
        "spe_photostat_gain_native_adc": cm.photostatistics_gain(
            q_n.var(ddof=1), ped_n**2, float(q_n.mean())
        ),
        "spe_photostat_gain_sim_adc": cm.photostatistics_gain(
            q_s.var(ddof=1), ped_s**2, float(q_s.mean())
        ),
        "spe_photostat_rel_diff": photostat_diff(q_n, q_s),
        "spe_photostat_rel_diff_se": cm.paired_bootstrap_se(
            photostat_diff, [q_n, q_s], n_boot
        ),
        "spe_bootstrap_replicas": n_boot,
    }


def pixel_flat_arrays(aligned: dict, pedestal, window) -> dict:
    return {
        **_charges(aligned, pedestal, window),
        "n_events": np.array(len(aligned["native_samples"])),
    }


def pixel_flat_metrics_from_data(data: dict, n_boot: int) -> dict:
    q_n, q_s = data["q_native"], data["q_sim"]
    spread_n, spread_s = (cm.pixel_relative_spread(q.mean(axis=0)) for q in (q_n, q_s))

    def spread_ratio(a, b):
        return (
            cm.pixel_relative_spread(a.mean(axis=0))
            / cm.pixel_relative_spread(b.mean(axis=0))
            - 1.0
        )

    return {
        "pixel_spread_native": spread_n,
        "pixel_spread_sim": spread_s,
        "pixel_spread_rel_diff": spread_ratio(q_n, q_s),
        "pixel_spread_rel_diff_se": cm.paired_bootstrap_se(
            spread_ratio, [q_n, q_s], n_boot
        ),
        "pixel_spread_events": int(q_n.shape[0]),
        "pixel_flat_charge_native_adc": float(q_n.mean()),
        "pixel_flat_charge_sim_adc": float(q_s.mean()),
    }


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
        **_pe(aligned),
        **_charges(aligned, pedestal, window),
        **{
            f"fwhm_{tool}": pulse_fwhm(aligned[f"{tool}_samples"], pedestal)
            for tool in TOOLS
        },
        "event_count_delta": _count_delta(aligned),
        "events_native": np.array(int(aligned["native_events"])),
        "events_reference": np.array(int(aligned["sim_events"])),
        "n_events": np.array(len(aligned["native_pe"])),
    }


def flasher_metrics_from_data(data: dict) -> dict:
    """Flasher metrics (see camera_flasher module docstring) from event data."""
    pe_n, pe_s = (data[f"pe_{tool}"].sum(axis=1) for tool in TOOLS)
    q_n, q_s = (data[f"q_{tool}"].sum(axis=1) for tool in TOOLS)
    pixels = cc.pixel_ratio_stats(
        data["pe_sim"].mean(axis=0), data["pe_native"].mean(axis=0)
    )
    both = np.isfinite(data["fwhm_native"]) & np.isfinite(data["fwhm_sim"])
    fwhm_n, fwhm_s = data["fwhm_native"][both], data["fwhm_sim"][both]
    # Gate quantities: signed relative difference native/sim - 1, event-cluster se, n events.
    pe_bias, pe_se = cc.clustered_ratio_bias(pe_n, pe_s)
    charge_bias, charge_se = cc.clustered_ratio_bias(q_n, q_s)
    fwhm_bias, fwhm_se = cc.clustered_ratio_bias(fwhm_n, fwhm_s)
    return {
        "events_native": int(data["events_native"]),
        "events_reference": int(data["events_reference"]),
        "events_matched": int(data["n_events"]),
        "event_count_delta": int(data["event_count_delta"]),
        "pixel_zero_mismatch": pixels["zero_mismatch"],
        "pixel_ratio_median": pixels.get("median", float("nan")),
        "pixel_ratio_std": pixels.get("std", float("nan")),
        "adc_per_pe_native": float(q_n.sum() / pe_n.sum()),
        "adc_per_pe_reference": float(q_s.sum() / pe_s.sum()),
        "pe_bias": pe_bias,
        "pe_bias_se": pe_se,
        "pe_bias_n": len(pe_n),
        "charge_bias": charge_bias,
        "charge_bias_se": charge_se,
        "charge_bias_n": len(q_n),
        "pulse_fwhm_native_samples": float(fwhm_n.mean()),
        "pulse_fwhm_reference_samples": float(fwhm_s.mean()),
        "pulse_fwhm_bias": fwhm_bias,
        "pulse_fwhm_bias_se": fwhm_se,
        "pulse_fwhm_bias_n": len(fwhm_n),
    }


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
    tag = f"i{photons}{SEP}"
    ref, cand, unexpected = trigger_flags(native_numbers, triggered_native, sim_numbers)
    return {
        f"{tag}ref": ref,
        f"{tag}cand": cand,
        f"{tag}unexpected": np.array(unexpected),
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
    points = [{"photons_per_led": p, **trigger_point(data, p)} for p in intensities]
    metrics = trigger.turnon_metrics(points, margin)
    trigger.require_expected_events(metrics)
    return metrics


def pedestal_nsb_arrays(aligned_by_tag: dict, pedestal) -> dict:
    """Pedestal data per NSB tag ("off", "nsb<k>") and afterpulse hits per event (LST-CAM-09)."""
    data: dict = {}
    for tag, aligned in aligned_by_tag.items():
        n_native, n_sim = (len(aligned[f"{tool}_samples"]) for tool in TOOLS)
        if n_native == 0 or n_sim == 0:
            raise ValueError(
                f"pedestal level {tag}: no events aligned on both sides "
                f"(native {n_native}, sim {n_sim}); the level needs a forced trigger "
                "and at least one event"
            )
        data.update(chunks.pedestal_event_data(aligned, pedestal, tag))
        n_events, pixels = np.shape(aligned["native_pe"])
        for tool in TOOLS:
            data[f"{tag}{SEP}ap_{tool}"] = cm.afterpulse_tail(
                aligned[f"{tool}_pe"], cm.AFTERPULSE_PE
            )
        data[f"{tag}{SEP}ap_pixels"] = np.full(n_events, float(pixels))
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
    rises_native = {}
    off_n, off_s = (data[f"off{SEP}{tool}_mean"] for tool in TOOLS)
    for tag in tags:
        if tag == "off":
            continue
        mean_n, mean_s = (data[f"{tag}{SEP}{tool}_mean"] for tool in TOOLS)
        shift_n = float(mean_n.mean() - off_n.mean())
        metrics[f"ac_residual_native_{tag}_adc"] = shift_n
        metrics[f"ac_residual_native_{tag}_adc_se"] = float(
            np.hypot(gates.cluster_mean_se(mean_n)[1], gates.cluster_mean_se(off_n)[1])
        )
        metrics[f"ac_residual_sim_{tag}_adc"] = float(mean_s.mean() - off_s.mean())
        if tag.startswith("nsb"):
            rises_native[float(tag[3:])] = shift_n
    if 1.0 in rises_native and len(rises_native) >= 2:
        metrics["dc_rise_linearity_native"] = cm.dc_rise_linearity(rises_native)
    # LST-CAM-09: pixel-events with >= 4 pe in the NSB x1 events (LED light is ~1 photon per LED).
    if f"nsb1{SEP}ap_native" in data:
        hits_n, hits_s = (data[f"nsb1{SEP}ap_{tool}"] for tool in TOOLS)
        total = data[f"nsb1{SEP}ap_pixels"]
        try:
            (
                metrics["nsb_tail_ge4pe_rel"],
                metrics["nsb_tail_ge4pe_rel_se"],
            ) = cm.cluster_ratio_of_sums(hits_n, total, hits_s, total)
        except ValueError:  # no tail on the sim side: no ratio (not a pass)
            pass
        metrics["nsb_tail_ge4pe_native_fraction"] = float(hits_n.sum() / total.sum())
        metrics["nsb_tail_ge4pe_sim_fraction"] = float(hits_s.sum() / total.sum())
    return metrics


def linearity_arrays(
    tag: str, aligned: dict, pedestal, window, fadc_max, timing_pairs
) -> dict:
    """Linearity event data of one level. timing_pairs: (sim, native) matched trigger times, or
    None when the level has too few triggers (camera_timing raises for those)."""
    native, sim = aligned["native_samples"], aligned["sim_samples"]
    sim_t, nat_t = (np.empty(0), np.empty(0)) if timing_pairs is None else timing_pairs
    out = {
        **_charges(aligned, pedestal, window),
        **_pe(aligned),
        "event_count_delta": _count_delta(aligned),
        "t_sim": np.asarray(sim_t, dtype=float),
        "t_native": np.asarray(nat_t, dtype=float),
    }
    out["n_events"] = np.array(len(out["q_native"]))
    if native.shape[1] >= 2 and fadc_max is not None:
        clip = cm.clipping_mismatch(native[:, 0], sim[:, 0], fadc_max)
        out["clip_above"] = np.array(clip["above_max"])
        out["clip_mismatch"] = np.array(clip["clip_mismatch"])
        for tool, samples in (("native", native), ("sim", sim)):
            out[f"sw_{tool}"] = cm.switch_fraction(samples[:, 0], fadc_max)
            out[f"lg_{tool}"] = cc.gain_charge_array(samples, 1, pedestal, window)
            out[f"hg_clipped_{tool}"] = samples[:, 0].max(axis=-1) >= fadc_max
    return {f"{tag}{SEP}{name}": value for name, value in out.items()}


def hg_lg_ratio_metrics(data: dict, levels) -> dict:
    """HG/LG charge ratio of both tools and its relative difference (NC-REQ-02).

    Pixel-events with truth pe in cm.HG_LG_OVERLAP_PE and an unclipped high gain, pooled over the
    levels; the standard error is clustered by event (paired events of the two tools).
    """
    lo, hi = cm.HG_LG_OVERLAP_PE
    sums: dict[str, list] = {f"{g}_{tool}": [] for tool in TOOLS for g in ("hg", "lg")}
    for level in levels:
        tag = f"lin{level:g}{SEP}"
        if f"{tag}lg_sim" not in data:
            return {}
        for tool in TOOLS:
            pe = data[f"{tag}pe_{tool}"]
            clipped = data[f"{tag}hg_clipped_{tool}"].astype(bool)
            keep = (pe >= lo) & (pe <= hi) & ~clipped
            for gain, charge in (("hg", "q"), ("lg", "lg")):
                selected = np.where(keep, data[f"{tag}{charge}_{tool}"], 0)
                sums[f"{gain}_{tool}"].append(selected.sum(axis=1))
    total = {key: np.concatenate(value) for key, value in sums.items()}
    if not (total["lg_native"].sum() > 0 and total["lg_sim"].sum() > 0):
        return {}
    value, se = gates.paired_ratio_difference(
        total["hg_native"], total["lg_native"], total["hg_sim"], total["lg_sim"]
    )
    return {
        **{
            f"hg_lg_ratio_{tool}": float(
                total[f"hg_{tool}"].sum() / total[f"lg_{tool}"].sum()
            )
            for tool in TOOLS
        },
        "hg_lg_ratio_rel_diff": value,
        "hg_lg_ratio_rel_diff_se": se,
    }


def _resolution_difference(a, b):
    """Relative difference of the intensity resolution (sigma/mean) of two charge sums."""
    return (a.std(ddof=1) / a.mean()) / (b.std(ddof=1) / b.mean()) - 1.0


def linearity_metrics_from_data(data: dict, params: dict) -> dict:
    """Linearity, gain switching, timing, intensity resolution and transfer function (see camera_stimuli)."""
    n_boot = int(params["n_boot"])
    margins = params["margins"]
    cells = float(params["cells"])
    photons_by_level = {float(k): int(v) for k, v in params["photons_by_level"].items()}
    levels = sorted(float(x) for x in params["levels"])
    metrics: dict = {}
    rows: dict[str, list[dict]] = {"charge": [], "switch": [], "resolution": []}
    pe_mean: dict[str, list] = {tool: [] for tool in TOOLS}
    pe_sum: dict[str, list] = {tool: [] for tool in TOOLS}

    def row(name, value, se, level, n):
        rows[name].append({"value": value, "se": se, "level": level, "n": n})

    for level in levels:
        tag = f"lin{level:g}"
        prefix = f"{tag}{SEP}"
        level_data = {
            key[len(prefix) :]: value
            for key, value in data.items()
            if key.startswith(prefix)
        }
        q_n, q_s = level_data["q_native"], level_data["q_sim"]
        pe_n, pe_s = level_data["pe_native"], level_data["pe_sim"]
        qsum_n, qsum_s = q_n.sum(axis=1), q_s.sum(axis=1)
        for tool, pe in zip(TOOLS, (pe_n, pe_s)):
            pe_mean[tool].append(float(pe.mean()))
            pe_sum[tool].append(pe.sum(axis=1))
        n = len(qsum_n)
        bias, se = cc.clustered_ratio_bias(qsum_n, qsum_s)
        pe_bias, pe_se = cc.clustered_ratio_bias(
            pe_sum["native"][-1], pe_sum["sim"][-1]
        )
        metrics |= {
            f"{tag}_charge_bias": bias,
            f"{tag}_charge_bias_se": se,
            f"{tag}_charge_bias_n": n,
            f"{tag}_pe_bias": pe_bias,
            f"{tag}_pe_bias_se": pe_se,
            f"{tag}_pe_native_mean": pe_mean["native"][-1],
            f"{tag}_pe_sim_mean": pe_mean["sim"][-1],
            f"{tag}_event_count_delta": int(level_data["event_count_delta"]),
        }
        row("charge", bias, se, level, n)
        # Intensity resolution (B-TEL-1010): sigma/mean of the charge sum per event, relative diff.
        if n >= 2 and qsum_s.size >= 2 and qsum_n.mean() > 0 and qsum_s.mean() > 0:
            res_diff = _resolution_difference(qsum_n, qsum_s)
            res_se = cm.paired_bootstrap_se(
                _resolution_difference, [qsum_n, qsum_s], n_boot
            )
            metrics |= {
                f"{tag}_resolution_native": float(qsum_n.std(ddof=1) / qsum_n.mean()),
                f"{tag}_resolution_sim": float(qsum_s.std(ddof=1) / qsum_s.mean()),
                f"{tag}_resolution_rel_diff": res_diff,
                f"{tag}_resolution_rel_diff_se": res_se,
            }
            row("resolution", res_diff, res_se, level, n)
        # Trigger time per intensity (LST-CAM-06, NC-CAM-04, SST-CAM-06): camera_timing's metric
        # (record only here: the timing case gates it).
        if level_data["t_sim"].size >= 2:
            t = chunks.timing_metrics_from_data(
                chunks.timing_event_data(level_data["t_sim"], level_data["t_native"], 0)
            )
            for name in ("diff_ns", "diff_ns_se", "diff_ns_n"):
                metrics[f"{tag}_trigger_time_{name}"] = t[f"trigger_time_{name}"]
        else:  # too few triggers at this level: no gate value
            metrics[f"{tag}_trigger_time_note"] = 0
        if "sw_native" not in level_data:
            continue
        pix = pe_n.shape[1]
        sw_n, sw_s = level_data["sw_native"], level_data["sw_sim"]
        total = np.full(sw_n.size, float(pix))
        diff, diff_se = cm.fraction_difference(
            sw_n * pix, total, sw_s * pix, np.full(sw_s.size, float(pix))
        )
        metrics |= {
            f"{tag}_switch_fraction_diff": diff,
            f"{tag}_switch_fraction_diff_se": diff_se,
            f"{tag}_switch_fraction_native": float(sw_n.mean()),
            f"{tag}_switch_fraction_sim": float(sw_s.mean()),
            f"{tag}_clip_mismatch": int(level_data["clip_mismatch"]),
            f"{tag}_above_max": int(level_data["clip_above"]),
        }
        row("switch", diff, diff_se, level, n)
        try:
            metrics[f"{tag}_lg_hg_ratio_native"] = cm.lg_hg_ratio(
                pe_n, level_data["lg_native"], q_n, level_data["hg_clipped_native"]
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
        for suffix in ("se", "n", "level"):
            metrics[f"{name}_{suffix}"] = worst[suffix]
    # B-TEL-1390 transfer function: output pe sum per event against the photon count (input).
    if len(levels) >= 3:
        photons = [float(photons_by_level[lv]) for lv in levels]
        dev_n, dev_s, tf_se = cm.transfer_difference_bootstrap(
            pe_sum["native"], pe_sum["sim"], photons, n_boot=n_boot
        )
        metrics |= {
            "tf_dev_native": dev_n,
            "tf_dev_sim": dev_s,
            "tf_dev_diff": dev_n - dev_s,
            "tf_dev_diff_se": tf_se,
        }
    # Saturation scale (SiPM cells): pe per level relative to the linear expectation from photons.
    if cells > 0 and levels:
        base = levels[0]
        pe_lin = np.array(
            [
                pe_mean["native"][0] * photons_by_level[lv] / photons_by_level[base]
                for lv in levels
            ]
        )
        for tool in TOOLS:
            metrics[f"sat_scale_dev_{tool}"] = cm.saturation_deviation(
                np.array(pe_mean[tool]), pe_lin, cells
            )
    return metrics
