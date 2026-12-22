"""Camera stage S3 stimuli: single pe, flat-field linearity and gain switching, NSB pedestal levels,
pixel-to-pixel flat field.

Native camera (obdeect camera run) and sim_telarray camera-only mode (Bypass_Optics=3) see the same
photon stream (camera_common.make_photons). Reference = sim_telarray, candidate = native. The
building blocks (model export, photons, aligned events, null and injection variants) are those of
camera_common; this module adds a per-run NSB scale (sim_telarray nsb_scaling_factor and the native
--nsb-scale) so that NSB levels x1, x3, x10 (x5, x20 for SST) can be run.

Modes (--mode):
- single-pe: charge spectrum at the given LED photon count (case: photon count for ~0.1 pe/pixel).
  Charge bias per event (paired, cluster se), Anderson-Darling per pixel group with Holm, two-Gaussian
  gain and photostatistics gain per tool with paired-bootstrap relative difference (NC-REQ-05/06).
- linearity: one run per level (pe per pixel levels, photons = level x --photons-per-pe). Charge bias per
  level, worst level; HG->LG switch fraction (two-gain cameras); clipping; SiPM saturation scale (--cells);
  trigger time per level (camera_timing.timing_metrics; LST-CAM-06, NC-CAM-04, SST-CAM-06); intensity
  resolution per level (B-TEL-1010); transfer-function deviation (B-TEL-1390).
- pedestal-nsb: pedestal per NSB multiplier (0 = off, then --levels such as 1,3,10), pedestal_metrics of
  camera_pedestal per level, AC residual (zero analytically), DC baseline rise linearity, NSB photoelectron tail
  fraction >= 4 pe in the NSB x1 events (LST-CAM-09; LED light is 1 photon per LED here).
- pixel-flat: flat field of --photons-per-pe x pe-level photons; pixel-to-pixel spread of the mean charge
  per pixel (LST-CAM-05, NC-REQ-08), paired-bootstrap relative difference.

The pure functions are in camera_methods.py.
"""

from __future__ import annotations

import json
import math
import os
import re
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_methods as cm
from obdeect_validation.adapters import camera_pedestal as pedestal
from obdeect_validation.adapters import camera_timing as timing
from obdeect_validation.adapters import common, site_nsb
from obdeect_validation.adapters import obdeect_cli as cli

MODES = ("single-pe", "linearity", "pedestal-nsb", "pixel-flat")
#: Pe threshold of the NSB photoelectron tail (LST-CAM-09).
AFTERPULSE_PE = cm.AFTERPULSE_PE


# --------------------------------------------------------------------------------------------
# Runs with a per-run NSB scale (the camera_common run functions take a boolean NSB switch only)
# --------------------------------------------------------------------------------------------


def nsb_autoscale(model: Path, zenith_deg: float) -> float:
    """Zenith NSB auto-scale of the camera model (obdeect definition, site_nsb.autoscale_formula)."""
    electronics = json.loads(Path(model).read_text(encoding="utf-8")).get(
        "electronics", {}
    )
    airglow, extinction = electronics.get("nsb_autoscale_airmass", [0.0, 0.0])
    return float(
        site_nsb.autoscale_formula(math.radians(zenith_deg), airglow, extinction)
    )


def native_argv(
    setup,
    model: Path,
    pst: Path,
    out: Path,
    nsb_scale: float,
    forced_trigger: bool = False,
    forced_time_ns: float | None = None,
) -> list:
    """obdeect camera run command line (see native_run)."""
    # obdeect takes --nsb-scale or --zenith-deg, not both, and an explicit scale replaces the
    # zenith auto-scale: give the auto-scale at this zenith times the level.
    scaled = nsb_scale > 0 and nsb_scale != 1.0
    return cli.camera_run(
        model,
        pst,
        seed=setup.seed,
        telescope=setup.telescope_id,
        output=out,
        nsb=nsb_scale > 0,
        nsb_scale=(
            f"{nsb_autoscale(model, setup.zenith_deg) * nsb_scale:g}"
            if scaled
            else None
        ),
        zenith_deg=None if scaled else f"{setup.zenith_deg:g}",
        readout_all=forced_trigger,
        forced_readout_time=(
            f"{forced_time_ns:g}"
            if forced_trigger and forced_time_ns is not None
            else None
        ),
    )


def native_run(
    setup,
    model: Path,
    pst: Path,
    out: Path,
    nsb_scale: float,
    forced_trigger: bool = False,
    forced_time_ns: float | None = None,
) -> Path:
    """obdeect camera run with NSB off (scale 0), the model's NSB (scale 1) or scale k (other).

    forced_trigger: read out every event (--readout-all), as sim_telarray's forced fake trigger.
    forced_time_ns: its readout time (trigger-time equivalent); sim_telarray's fake trigger fires at
    the median photoelectron time, the native default (trace start) would miss the pulse.
    """
    out.unlink(missing_ok=True)
    argv = native_argv(
        setup, model, pst, out, nsb_scale, forced_trigger, forced_time_ns
    )
    common.command(argv, out.with_suffix(".log"))
    return out


def simtel_run(
    setup,
    iact: Path,
    out_dir: Path,
    nsb_scale: float,
    seed: int,
    forced_trigger: bool = False,
) -> Path:
    """sim_telarray camera-only run with nsb_scaling_factor = nsb_scale; returns its EventIO output."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for stale in (out_dir / "sim.simtel", out_dir / "sim.hdata"):
        stale.unlink(missing_ok=True)
    argv = cc.simtel_argv(
        setup, iact, out_dir, nsb_scale, seed=seed, forced_trigger=forced_trigger
    )
    common.command(argv, out_dir / "sim_telarray.log", cwd=out_dir)
    output = out_dir / "sim.simtel"
    if not output.is_file():
        raise RuntimeError(f"no sim_telarray output: {out_dir / 'sim_telarray.log'}")
    dropped = common.simtel_dropped_input(
        (out_dir / "sim_telarray.log").read_text(errors="replace")
    )
    if dropped:
        raise RuntimeError(f"sim_telarray dropped input ({dropped[0]})")
    return output


FAKE_TRIGGER_TIME = re.compile(r"Trigger on median time = ([-+0-9.eE]+) ns")


def fake_trigger_time(log: Path) -> float | None:
    """Mean trigger time (ns) of sim_telarray's forced fake trigger, from its log (None: none)."""
    times = [
        float(x)
        for x in FAKE_TRIGGER_TIME.findall(Path(log).read_text(errors="replace"))
    ]
    return float(np.mean(times)) if times else None


def remove_inputs(*paths: Path) -> None:
    """Delete the photon streams of one level once both simulators have read them.

    Linearity levels write photon streams of more than 1 GB each; keeping all levels of a case
    would need tens of GB. KEEP_INTERMEDIATE=1 keeps them.
    """
    if os.environ.get("KEEP_INTERMEDIATE") == "1":
        return
    for path in paths:
        Path(path).unlink(missing_ok=True)


def run_level(
    setup,
    work: Path,
    tag: str,
    photons: int,
    events: int,
    nsb_scale: float,
    forced_trigger: bool = False,
    pixel_split: bool = False,
) -> dict:
    """One photon set through both simulators at one NSB scale; variants as in camera_common.run_chain.

    forced_trigger: every event is read out on both sides (single pe: the light is far below the
    trigger threshold, so a trigger would select nothing).
    pixel_split: the injected error (inject_scale) scales every second pixel instead of all pixels
    (pixel-flat: a uniform scale does not change the relative pixel spread).
    """
    work.mkdir(parents=True, exist_ok=True)
    model = work / "model.json"
    if not model.is_file():
        cc.export_model(setup, model)
    pst, iact, n_pixels = cc.make_photons(setup, work, tag, photons, events)
    cc.require_same_stimulus(
        setup,
        native_argv(
            setup, model, pst, work / f"{tag}-native.npz", nsb_scale, forced_trigger
        ),
        cc.simtel_argv(
            setup,
            iact,
            work / f"{tag}-sim",
            nsb_scale,
            seed=cc.SIMTEL_RANDOM_SEED,
            forced_trigger=forced_trigger,
        ),
    )
    simtel = simtel_run(
        setup,
        iact,
        work / f"{tag}-sim",
        nsb_scale,
        cc.SIMTEL_RANDOM_SEED,
        forced_trigger,
    )
    forced_time = (
        fake_trigger_time(simtel.parent / "sim_telarray.log")
        if forced_trigger
        else None
    )
    native = native_run(
        setup,
        model,
        pst,
        work / f"{tag}-native.npz",
        nsb_scale,
        forced_trigger,
        forced_time,
    )
    if setup.null_reference:
        null_dir = work / f"{tag}-sim-null"
        second = simtel_run(
            setup,
            iact,
            null_dir,
            nsb_scale,
            cc.SIMTEL_RANDOM_SEED + cc.NULL_SEED_OFFSET,
            forced_trigger,
        )
        native = cc.simtel_as_native(
            native,
            second,
            null_dir / "sim_telarray.log",
            setup.telescope_id,
            work / f"{tag}-null-as-native.npz",
        )
        simtel = second
    if setup.inject_scale != 1.0:
        inject = (
            cc.injection_pixel_split_native
            if pixel_split
            else cc.injection_scale_native
        )
        native = inject(native, setup.inject_scale, work / f"{tag}-injected-native.npz")
    remove_inputs(pst, iact)
    return {
        "native": native,
        "simtel": simtel,
        "simtel_log": simtel.parent / "sim_telarray.log",
        "pixels": n_pixels,
    }


# --------------------------------------------------------------------------------------------
# Per-gain charges
# --------------------------------------------------------------------------------------------


def gain_charge(samples, gain: int, pedestal, window) -> np.ndarray:
    """Charge above the pedestal per event and pixel for one gain: (events, pixels)."""
    samples = np.asarray(samples, dtype=float)
    if samples.ndim != 4:
        raise ValueError(
            f"no read-out events: samples of shape {samples.shape}, expected "
            "(events, gains, pixels, samples)"
        )
    trace = samples[:, gain]
    width = len(range(*window.indices(trace.shape[-1])))
    ped = trace[..., pedestal].mean(axis=-1)
    return trace[..., window].sum(axis=-1) - width * ped


# --------------------------------------------------------------------------------------------
# Modes
# --------------------------------------------------------------------------------------------


def single_pe_metrics(
    aligned: dict, setup, n_boot: int = cm.BOOTSTRAP_REPLICAS
) -> dict:
    """Single-pe metrics (see the module docstring)."""
    if np.size(aligned["native_samples"]) == 0 or np.size(aligned["sim_samples"]) == 0:
        raise RuntimeError(
            "no event triggered in both simulators at this photon count: "
            f"native {aligned['native_events']} events, sim_telarray {aligned['sim_events']} "
            "triggered events, 0 aligned (sim_telarray writes triggered events only); "
            "single-pe metrics need read-out events"
        )
    ped, win = setup.pedestal_samples, setup.window
    q_native = gain_charge(aligned["native_samples"], 0, ped, win)
    q_sim = gain_charge(aligned["sim_samples"], 0, ped, win)
    bias, se, n = cm.pe_relative_bias_per_event(q_native, q_sim)
    spectrum = cm.spectrum_distribution_test(q_native, q_sim)
    gain_native = cm.two_gaussian_spe_gain(q_native.ravel())
    gain_sim = cm.two_gaussian_spe_gain(q_sim.ravel())
    if not (gain_native["fit_ok"] and gain_sim["fit_ok"]):
        # The gain is defined only when both two-Gaussian fits converge: no gate value otherwise.
        raise RuntimeError(
            "two-Gaussian gain fit did not converge: "
            f"native {bool(gain_native['fit_ok'])}, sim_telarray {bool(gain_sim['fit_ok'])}"
        )
    ped_native = cc.pedestal_summary(aligned["native_samples"], ped)["rms_adc_median"]
    ped_sim = cc.pedestal_summary(aligned["sim_samples"], ped)["rms_adc_median"]
    phot_native = cm.photostatistics_gain(
        q_native.var(ddof=1), ped_native**2, float(q_native.mean())
    )
    phot_sim = cm.photostatistics_gain(
        q_sim.var(ddof=1), ped_sim**2, float(q_sim.mean())
    )
    gain_diff = cm.gain_ratio_minus_one(q_native, q_sim)
    gain_se = cm.paired_bootstrap_se(cm.gain_ratio_minus_one, [q_native, q_sim], n_boot)
    phot_diff = cm.photostat_ratio_minus_one(q_native, q_sim, ped_native**2, ped_sim**2)
    phot_se = cm.paired_bootstrap_se(
        lambda a, b: cm.photostat_ratio_minus_one(a, b, ped_native**2, ped_sim**2),
        [q_native, q_sim],
        n_boot,
    )
    return {
        "spe_charge_bias": bias,
        "spe_charge_bias_se": se,
        "spe_charge_bias_n": n,
        "spe_spectrum_holm_min_p": spectrum["holm_min_p"],
        "spe_spectrum_min_p": spectrum["min_p"],
        "spe_pe_per_pixel_native": float(aligned["native_pe"].mean()),
        "spe_pe_per_pixel_sim": float(aligned["sim_pe"].mean()),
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


def pixel_flat_metrics(
    aligned: dict, setup, n_boot: int = cm.BOOTSTRAP_REPLICAS
) -> dict:
    """Pixel-to-pixel spread of the mean charge per pixel, native and sim, with paired bootstrap."""
    ped, win = setup.pedestal_samples, setup.window
    q_n = gain_charge(aligned["native_samples"], 0, ped, win)
    q_s = gain_charge(aligned["sim_samples"], 0, ped, win)

    def spread_ratio(a, b):
        return (
            cm.pixel_relative_spread(a.mean(axis=0))
            / cm.pixel_relative_spread(b.mean(axis=0))
            - 1.0
        )

    spread_n = cm.pixel_relative_spread(q_n.mean(axis=0))
    spread_s = cm.pixel_relative_spread(q_s.mean(axis=0))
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


def linearity_metrics(
    setup,
    chains: dict[float, dict],
    photons_by_level: dict[float, int],
    fadc_max,
    cells: float,
    margins: dict[str, float],
    n_boot: int = cm.BOOTSTRAP_REPLICAS,
) -> dict:
    """Linearity, gain switching, timing, intensity resolution and transfer function (see docstring).

    margins: equivalence margins of the worst-point gates ("charge", "resolution", "switch"); the
    worst point of each is the one with the worst verdict (gates.worst_by_verdict).
    """
    ped, win = setup.pedestal_samples, setup.window
    metrics: dict = {}
    rows: dict[str, list[dict]] = {"charge": [], "switch": [], "resolution": []}
    pe_native_mean: dict[float, float] = {}
    pe_sim_mean: dict[float, float] = {}
    pe_sum_native: list[np.ndarray] = []
    pe_sum_sim: list[np.ndarray] = []
    levels = sorted(chains)
    for level in levels:
        chain = chains[level]
        aligned = cc.aligned_events(chain, setup.telescope_id)
        tag = f"lin{level:g}"
        q_n = gain_charge(aligned["native_samples"], 0, ped, win).sum(axis=1)
        q_s = gain_charge(aligned["sim_samples"], 0, ped, win).sum(axis=1)
        bias, se = cc.clustered_ratio_bias(q_n, q_s)
        pe_n_sum = aligned["native_pe"].sum(axis=1)
        pe_s_sum = aligned["sim_pe"].sum(axis=1)
        pe_bias, pe_se = cc.clustered_ratio_bias(pe_n_sum, pe_s_sum)
        pe_native_mean[level] = float(aligned["native_pe"].mean())
        pe_sim_mean[level] = float(aligned["sim_pe"].mean())
        pe_sum_native.append(pe_n_sum)
        pe_sum_sim.append(pe_s_sum)
        n = len(q_n)
        metrics.update(
            {
                f"{tag}_charge_bias": bias,
                f"{tag}_charge_bias_se": se,
                f"{tag}_charge_bias_n": n,
                f"{tag}_pe_bias": pe_bias,
                f"{tag}_pe_bias_se": pe_se,
                f"{tag}_pe_native_mean": pe_native_mean[level],
                f"{tag}_pe_sim_mean": pe_sim_mean[level],
                f"{tag}_event_count_delta": len(aligned["native_only_triggered"])
                + len(aligned["sim_only"]),
            }
        )
        rows["charge"].append({"value": bias, "se": se, "level": level, "n": n})
        # Intensity resolution (B-TEL-1010): sigma/mean of the charge sum per event, relative diff.
        if q_n.size >= 2 and q_s.size >= 2 and q_n.mean() > 0 and q_s.mean() > 0:
            res_n = float(q_n.std(ddof=1) / q_n.mean())
            res_s = float(q_s.std(ddof=1) / q_s.mean())
            res_diff = res_n / res_s - 1.0
            res_se = cm.paired_bootstrap_se(
                lambda a, b: (
                    (a.std(ddof=1) / a.mean()) / (b.std(ddof=1) / b.mean()) - 1.0
                ),
                [q_n, q_s],
                n_boot,
            )
            metrics[f"{tag}_resolution_native"] = res_n
            metrics[f"{tag}_resolution_sim"] = res_s
            metrics[f"{tag}_resolution_rel_diff"] = res_diff
            metrics[f"{tag}_resolution_rel_diff_se"] = res_se
            rows["resolution"].append(
                {"value": res_diff, "se": res_se, "level": level, "n": len(q_n)}
            )
        # Trigger time per intensity (LST-CAM-06, NC-CAM-04, SST-CAM-06); camera_timing's metric
        # (record only here: the timing case gates it).
        try:
            t = timing.timing_metrics(chain, setup)
            metrics[f"{tag}_trigger_time_diff_ns"] = t["trigger_time_diff_ns"]
            metrics[f"{tag}_trigger_time_diff_ns_se"] = t["trigger_time_diff_ns_se"]
            metrics[f"{tag}_trigger_time_diff_ns_n"] = t["trigger_time_diff_ns_n"]
        except RuntimeError:  # too few triggers at this level: no gate value
            metrics[f"{tag}_trigger_time_note"] = 0
        n_gains = aligned["native_samples"].shape[1]
        if n_gains >= 2 and fadc_max is not None:
            sw_n = cm.switch_fraction(aligned["native_samples"][:, 0], fadc_max)
            sw_s = cm.switch_fraction(aligned["sim_samples"][:, 0], fadc_max)
            pix = aligned["native_samples"].shape[2]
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
            clip = cm.clipping_mismatch(
                aligned["native_samples"][:, 0], aligned["sim_samples"][:, 0], fadc_max
            )
            metrics[f"{tag}_clip_mismatch"] = clip["clip_mismatch"]
            metrics[f"{tag}_above_max"] = clip["above_max"]
            hg_clipped_n = aligned["native_samples"][:, 0].max(axis=-1) >= fadc_max
            lg_n = gain_charge(aligned["native_samples"], 1, ped, win)
            hg_n = gain_charge(aligned["native_samples"], 0, ped, win)
            try:
                metrics[f"{tag}_lg_hg_ratio_native"] = cm.lg_hg_ratio(
                    aligned["native_pe"], lg_n, hg_n, hg_clipped_n
                )
            except ValueError:
                pass  # no pixel-events in the overlap window at this level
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


def pedestal_nsb_metrics(setup, chains: dict[str, dict]) -> dict:
    """Pedestal per NSB tag (off, nsb1, nsb3, ...), AC residual, DC rise and afterpulse tail."""
    metrics: dict = {}
    summary: dict[str, dict] = {}
    aligned_by_tag: dict[str, dict] = {}
    for tag, chain in chains.items():
        aligned = cc.aligned_events(chain, setup.telescope_id)
        aligned_by_tag[tag] = aligned
        metrics.update(pedestal.pedestal_metrics(aligned, setup.pedestal_samples, tag))
        summary[tag] = {
            "native": cc.pedestal_summary(
                aligned["native_samples"], setup.pedestal_samples
            ),
            "sim": cc.pedestal_summary(aligned["sim_samples"], setup.pedestal_samples),
        }
    if "off" not in summary:
        raise ValueError("the NSB-off reference (tag off) is needed")
    off = summary["off"]
    for tag, s in summary.items():
        if tag == "off":
            continue
        shift_n = s["native"]["mean_adc"] - off["native"]["mean_adc"]
        se_n = float(
            np.hypot(
                gates.cluster_mean_se(s["native"]["per_event_mean_adc"])[1],
                gates.cluster_mean_se(off["native"]["per_event_mean_adc"])[1],
            )
        )
        metrics[f"ac_residual_native_{tag}_adc"] = float(shift_n)
        metrics[f"ac_residual_native_{tag}_adc_se"] = se_n
        metrics[f"ac_residual_sim_{tag}_adc"] = float(
            s["sim"]["mean_adc"] - off["sim"]["mean_adc"]
        )
    rises_native = {
        float(tag[3:]): summary[tag]["native"]["mean_adc"] - off["native"]["mean_adc"]
        for tag in summary
        if tag.startswith("nsb")
    }
    if 1.0 in rises_native and len(rises_native) >= 2:
        metrics["dc_rise_linearity_native"] = cm.dc_rise_linearity(rises_native)
    # LST-CAM-09: pixel-events with >= 4 pe in the NSB x1 events (LED light is ~1 photon per LED).
    # No afterpulse model: the tail is the NSB photoelectron tail above 4 pe.
    if "nsb1" in aligned_by_tag:
        a = aligned_by_tag["nsb1"]
        try:
            value, se = cm.afterpulse_tail_ratio(
                a["native_pe"], a["sim_pe"], AFTERPULSE_PE
            )
            metrics["nsb_tail_ge4pe_rel"] = value
            metrics["nsb_tail_ge4pe_rel_se"] = se
        except ValueError:  # no tail on the sim side: no ratio (not a pass)
            pass
        metrics["nsb_tail_ge4pe_native_fraction"] = float(
            cm.afterpulse_tail(a["native_pe"], AFTERPULSE_PE).sum()
            / a["native_pe"].size
        )
        metrics["nsb_tail_ge4pe_sim_fraction"] = float(
            cm.afterpulse_tail(a["sim_pe"], AFTERPULSE_PE).sum() / a["sim_pe"].size
        )
    return metrics


# --------------------------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------------------------


def parse_levels(text: str) -> list[float]:
    return [float(x) for x in str(text).split(",") if x.strip()]


def main(argv=None) -> int:
    parser = cc.base_parser(
        "Camera S3 stimuli: single pe, linearity, NSB levels, pixel flat field"
    )
    parser.add_argument("--mode", choices=MODES, required=True)
    parser.add_argument(
        "--levels",
        default="1",
        help="linearity: pe per pixel; pedestal-nsb: NSB multipliers (0 = off always run)",
    )
    parser.add_argument(
        "--photons-per-pe",
        type=float,
        default=4.0,
        help="linearity / pixel-flat: LED photons per pixel per pe of the level (calibrated in the container)",
    )
    parser.add_argument(
        "--fadc-max", type=float, default=None, help="fadc_max_signal (clipping)"
    )
    parser.add_argument(
        "--cells", type=float, default=0.0, help="SiPM pixel_cells (SST saturation)"
    )
    parser.add_argument(
        "--margins",
        default="{}",
        help='linearity: equivalence margins of the worst-point gates, JSON, e.g. {"charge": 0.01}',
    )
    parser.add_argument(
        "--bootstrap",
        type=int,
        default=cm.BOOTSTRAP_REPLICAS,
        help="bootstrap replicas",
    )
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    metrics: dict = {"candidate_pipeline_complete": 0}
    details = cc.collect_details(setup, {"case": args.mode, "levels": args.levels})
    details["stimulus_mode"] = args.mode
    details["bootstrap_replicas"] = args.bootstrap
    try:
        work = root / "work"
        if args.mode == "single-pe":
            chain = run_level(
                setup,
                work,
                "spe",
                setup.photons,
                setup.events,
                0.0,
                forced_trigger=True,
            )
            aligned = cc.aligned_events(chain, setup.telescope_id)
            metrics.update(single_pe_metrics(aligned, setup, args.bootstrap))
            details["photons_per_led"] = setup.photons
        elif args.mode == "pixel-flat":
            level = 50.0
            n_photons = max(1, round(level * args.photons_per_pe))
            chain = run_level(
                setup, work, "flat", n_photons, setup.events, 0.0, pixel_split=True
            )
            aligned = cc.aligned_events(chain, setup.telescope_id)
            metrics.update(pixel_flat_metrics(aligned, setup, args.bootstrap))
            details["photons_per_led"] = n_photons
        elif args.mode == "linearity":
            levels = parse_levels(args.levels)
            chains, photons = {}, {}
            for level in levels:
                n_photons = max(1, round(level * args.photons_per_pe))
                tag = f"lin{level:g}"
                chains[level] = run_level(
                    setup, work, tag, n_photons, setup.events, 0.0
                )
                photons[level] = n_photons
            metrics.update(
                linearity_metrics(
                    setup,
                    chains,
                    photons,
                    args.fadc_max,
                    args.cells,
                    json.loads(args.margins),
                    args.bootstrap,
                )
            )
            details["photons_by_level"] = {f"{k:g}": v for k, v in photons.items()}
        else:
            chains = {}
            nsb_levels = parse_levels(args.levels)
            chains["off"] = run_level(
                setup, work, "ped-off", setup.photons, setup.events, 0.0
            )
            for k in nsb_levels:
                if k <= 0:
                    continue
                chains[f"nsb{k:g}"] = run_level(
                    setup, work, f"ped-nsb{k:g}", setup.photons, setup.events, k
                )
            metrics.update(pedestal_nsb_metrics(setup, chains))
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
