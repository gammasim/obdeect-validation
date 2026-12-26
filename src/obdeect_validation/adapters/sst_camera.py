"""SST camera checks, native obdeect camera vs sim_telarray mode 3 on the same photons.

Checks (``--check``):
  baseline    SST-CAM-04: baseline before and after a bright flash at NSB x20 (AC coupled)
  range       SST-CAM-05: charge from 1 to 5000 pe per pixel, ADC clipping
  timing      SST-CAM-06 (flasher) and SST-REQ-05 (--conditions): per pixel pulse time spread
  resolution  SST-REQ-04: intensity resolution up to 4000 photons at NSB 40 and 750 MHz
  turnon      SST-TRG-02, SST-REQ-03: trigger turn-on of a compact image, 50 % point
  moon        SST-CAM-08: pedestal, accidental trigger rate and flash trigger fraction per NSB level

The turn-on runs and the moon trigger runs switch off the random channel-to-channel spreads of both
tools (CHANNEL_SPREADS): each draws its own realisation, which moves the turn-on of one compact image
by several percent. sim_telarray against itself with a second seed differs by -12 % in the turn-on
trigger fraction and by 14 % in the accidental rate.

Every illuminated pixel gets the same number of LED photons (except the trigger stream of the moon
check).
Reference = sim_telarray, candidate = native.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import os
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_event_data as ced
from obdeect_validation.adapters import camera_stimuli as cst
from obdeect_validation.adapters import camera_trigger as ct
from obdeect_validation.adapters import chain_optics as co
from obdeect_validation.adapters import common
from obdeect_validation.adapters import trigger_bias_run as bias

#: LED photons per pixel and photoelectron (camera_stimuli linearity).
PHOTONS_PER_PE = 4.0
#: Compact image of the turn-on check: pixels within IMAGE_RADIUS_CM of IMAGE_CENTRE_CM.
IMAGE_CENTRE_CM = (3.0, 3.0)
IMAGE_RADIUS_CM = 1.1
#: Samples searched around the mean pulse peak for the pulse of one pixel.
SEARCH_SAMPLES = 10


def nominal_nsb_ghz(setup) -> float:
    """NSB photoelectron rate per pixel of the model (nightsky_background, pe/ns)."""
    text = (setup.config_dir / f"CTAO-{setup.telescope}.cfg").read_text(
        encoding="utf-8"
    )
    return float(
        co.cfg_value(text, "nightsky_background").replace("all:", "").split()[0]
    )


def nsb_scale(setup, text: str) -> float:
    """NSB multiplier: a number, or a pixel rate such as 40MHz."""
    if text.endswith("MHz"):
        return float(text[:-3]) * 1e-3 / nominal_nsb_ghz(setup)
    return float(text)


def traces(setup, work, tag, photons, events, scale) -> dict:
    """Both tools' samples (events, pixels, samples) of one forced-read-out run, HG."""
    # sim_telarray's logged median time includes the NSB photoelectrons, so it moves with the NSB
    # level while its own read-out window does not: place the native window as without NSB
    reference = work / "off-sim" / "sim_telarray.log"
    forced = cst.fake_trigger_time(reference) if scale and reference.is_file() else None
    chain = cst.run_level(
        setup,
        work,
        tag,
        photons,
        events,
        scale,
        forced_trigger=True,
        pixel_split=True,
        forced_time_ns=forced,
    )
    aligned = cc.aligned_events(chain, setup.telescope_id)
    return {
        "cand": np.asarray(aligned["native_samples"])[:, 0],
        "sim": np.asarray(aligned["sim_samples"])[:, 0],
    }


def pulse_times(samples: np.ndarray, pedestal: slice) -> np.ndarray:
    """50 % leading-edge time [samples] of the pulse of every (event, pixel).

    The peak is searched within SEARCH_SAMPLES of the peak of the mean trace.
    """
    trace = samples.astype(np.float32)
    trace = trace - trace[..., pedestal].mean(axis=-1, keepdims=True)
    centre = int(np.argmax(trace.mean(axis=(0, 1))))
    start = max(centre - SEARCH_SAMPLES, 0)
    stop = min(centre + SEARCH_SAMPLES + 1, trace.shape[-1])
    peak = start + np.argmax(trace[..., start:stop], axis=-1)
    half = 0.5 * np.take_along_axis(trace, peak[..., None], axis=-1)
    index = np.arange(trace.shape[-1])
    below = (trace < half) & (index <= peak[..., None])
    last = np.where(below, index, -1).max(axis=-1)
    last = np.clip(last, 0, trace.shape[-1] - 2)
    low = np.take_along_axis(trace, last[..., None], axis=-1)[..., 0]
    high = np.take_along_axis(trace, last[..., None] + 1, axis=-1)[..., 0]
    step = np.where(high > low, high - low, 1.0)
    return last + np.clip((half[..., 0] - low) / step, 0.0, 1.0)


def time_spread(times: np.ndarray) -> np.ndarray:
    """Per pixel spread (half the central 68 % range) over events, event median removed."""
    residual = times - np.median(times, axis=1, keepdims=True)
    low, high = np.percentile(residual, [15.87, 84.13], axis=0)
    return 0.5 * (high - low)


def mean_se(values: np.ndarray) -> float:
    return float(values.std(ddof=1) / np.sqrt(values.size))


def check_timing(setup, work, args) -> tuple[dict, dict]:
    """Conditions "name:photons:nsb": spread of both tools, difference and relative difference."""
    rng = np.random.default_rng(setup.seed)
    metrics, rows_abs, rows_rel = {}, [], []
    traces(setup, work, "off", 1, 2, 0.0)
    for condition in args.conditions.split(","):
        name, photons, scale = condition.split(":")
        data = traces(
            setup, work, name, int(photons), args.events, nsb_scale(setup, scale)
        )
        times = {k: pulse_times(v, setup.pedestal_samples) for k, v in data.items()}
        times["cand"] = times["cand"] + args.inject_jitter_ns * rng.standard_normal(
            times["cand"].shape
        )
        spread = {k: time_spread(v) for k, v in times.items()}  # 1 sample = 1 ns
        sim, cand = spread["sim"].mean(), spread["cand"].mean()
        se = mean_se(spread["cand"] - spread["sim"])
        metrics[f"time_spread_sim_{name}_ns"] = float(sim)
        metrics[f"time_spread_cand_{name}_ns"] = float(cand)
        rows_abs.append({"value": float(cand - sim), "se": se, "condition": name})
        rows_rel.append(
            {"value": float(cand / sim - 1.0), "se": se / float(sim), "condition": name}
        )
    for key, rows, margin in (
        ("time_spread_diff_worst_ns", rows_abs, 0.05),
        ("time_spread_rel_worst", rows_rel, 0.03),
    ):
        worst = gates.worst_by_verdict(rows, margin)
        metrics[key] = worst["value"]
        metrics[f"{key}_se"] = worst["se"]
    return metrics, {"differences_ns": rows_abs, "relative": rows_rel}


def charges(samples: np.ndarray, pedestal_mean: np.ndarray) -> np.ndarray:
    """Charge (events, pixels) in 16 samples around the mean pulse peak, above the NSB-off level."""
    trace = samples.astype(np.float32) - pedestal_mean[None, :, None]
    centre = int(np.argmax(trace.mean(axis=(0, 1))))
    start = max(centre - 5, 0)
    return trace[..., start : start + 16].sum(axis=-1, dtype=np.float64)


def check_resolution(setup, work, args) -> tuple[dict, dict]:
    """std/mean of the charge over events per pixel, mean over pixels, per NSB and photon level."""
    os.environ["MAX_PHOTOELECTRONS"] = (
        "20000000"  # 4000 photons exceed the default limit
    )
    rng = np.random.default_rng(setup.seed)
    off = traces(setup, work, "off", 1, args.events, 0.0)
    pedestal = {
        k: v[..., setup.pedestal_samples].mean(axis=(0, 2)) for k, v in off.items()
    }
    metrics, rows_res, rows_bias, table = {}, [], [], []
    for nsb in args.nsb.split(","):
        for photons in (int(p) for p in args.levels.split(",")):
            name = f"{nsb}-{photons}ph"
            data = traces(
                setup, work, name, photons, args.events, nsb_scale(setup, nsb)
            )
            q = {k: charges(v, pedestal[k]) for k, v in data.items()}
            q["cand"] = q["cand"] * (
                1.0 + args.inject_smear * rng.standard_normal(q["cand"].shape)
            )
            use = (q["sim"].mean(axis=0) > 0) & (q["cand"].mean(axis=0) > 0)
            res = {
                k: v[:, use].std(axis=0, ddof=1) / v[:, use].mean(axis=0)
                for k, v in q.items()
            }
            sim, cand = res["sim"].mean(), res["cand"].mean()
            se = mean_se(res["cand"] - res["sim"]) / float(sim)
            rows_res.append(
                {"value": float(cand / sim - 1.0), "se": se, "condition": name}
            )
            ratio = q["cand"].sum(axis=1) / q["sim"].sum(axis=1)
            rows_bias.append({"value": float(ratio.mean() - 1.0), "se": mean_se(ratio)})
            table.append(
                {
                    "nsb": nsb,
                    "photons": photons,
                    "resolution_sim": float(sim),
                    "resolution_cand": float(cand),
                    "pixels": int(use.sum()),
                }
            )
    for key, rows, margin in (
        ("resolution_rel_worst", rows_res, 0.03),
        ("charge_bias_worst", rows_bias, 0.01),
    ):
        worst = gates.worst_by_verdict(rows, margin)
        metrics[key] = worst["value"]
        metrics[f"{key}_se"] = worst["se"]
    top = [t for t in table if t["photons"] == max(x["photons"] for x in table)]
    metrics["resolution_cand_top_level_worst"] = max(t["resolution_cand"] for t in top)
    return metrics, {"table": table, "relative": rows_res}


def check_range(setup, work, args) -> tuple[dict, dict]:
    """Charge bias per level up to 5000 pe (above the sim_telarray default p.e. limit)."""
    os.environ["MAX_PHOTOELECTRONS"] = "20000000"
    metrics, rows, table = {}, [], []
    for level in (float(x) for x in args.levels.split(",")):
        photons = round(level * PHOTONS_PER_PE)
        # low levels need more events for the same precision
        events = max(args.events, min(500, int(2000 / level)))
        data = traces(setup, work, f"range{level:g}", photons, events, 0.0)
        q = {
            k: cc.gain_charge_array(v[:, None], 0, setup.pedestal_samples, setup.window)
            for k, v in data.items()
        }
        ratio = args.inject_charge * q["cand"].sum(axis=1) / q["sim"].sum(axis=1)
        rows.append(
            {"value": float(ratio.mean() - 1.0), "se": mean_se(ratio), "level": level}
        )
        table.append(
            {
                "level_pe": level,
                "photons_per_pixel": photons,
                "bias": rows[-1]["value"],
                "max_sample_sim": int(data["sim"].max()),
                "max_sample_cand": int(data["cand"].max()),
                "events": events,
            }
        )
    worst = gates.worst_by_verdict(rows, 0.01)
    metrics["range_charge_bias_worst"] = worst["value"]
    metrics["range_charge_bias_worst_se"] = worst["se"]
    metrics["max_sample_sim"] = table[-1]["max_sample_sim"]
    metrics["max_sample_cand"] = table[-1]["max_sample_cand"]
    return metrics, {"table": table}


def check_baseline(setup, work, args) -> tuple[dict, dict]:
    """Baseline shift against NSB off, before the pulse and at the end of the read-out."""
    off = traces(setup, work, "off", 1, args.events, 0.0)
    on = traces(setup, work, "flash", args.photons, args.events, args.nsb_scale)
    # the tail is taken at a fixed delay after the pulse peak of each tool
    peaks = {k: int(np.argmax(v.mean(axis=(0, 1)))) for k, v in on.items()}
    metrics = {}
    shifts = {}
    for region in ("pre", "tail"):
        for tool in ("sim", "cand"):
            tail = slice(peaks[tool] + 55, peaks[tool] + 65)
            samples = setup.pedestal_samples if region == "pre" else tail
            if region == "tail" and tail.stop > on[tool].shape[-1]:
                raise RuntimeError(
                    f"pulse too late for the tail samples: peak {peaks[tool]}"
                )
            reference = off[tool][..., samples].mean()
            per_event = on[tool][..., samples].mean(axis=(1, 2)) - reference
            if tool == "cand":
                per_event = per_event + args.inject_offset_adc
            shifts[region, tool] = per_event
            metrics[f"baseline_{region}_shift_{tool}_adc"] = float(per_event.mean())
        difference = shifts[region, "cand"] - shifts[region, "sim"]
        metrics[f"baseline_{region}_diff_adc"] = float(difference.mean())
        metrics[f"baseline_{region}_diff_adc_se"] = mean_se(difference)
    metrics["flash_max_sample_sim"] = int(on["sim"].max())
    return metrics, {
        "nsb_scale": args.nsb_scale,
        "photons_per_pixel": args.photons,
        "peaks": peaks,
    }


def half_point(amplitudes: np.ndarray, fractions: np.ndarray) -> float:
    """Amplitude at 50 % trigger efficiency (linear in ln amplitude between the scan points)."""
    above = np.flatnonzero(fractions >= 0.5)
    if not above.size or above[0] == 0:
        raise ValueError(
            f"the scan does not bracket 50 % efficiency: {fractions.tolist()}"
        )
    i = int(above[0])
    weight = (0.5 - fractions[i - 1]) / (fractions[i] - fractions[i - 1])
    low, high = np.log(amplitudes[i - 1]), np.log(amplitudes[i])
    return float(np.exp(low + weight * (high - low)))


def half_point_ratio(
    amplitudes, sim: np.ndarray, cand: np.ndarray, rng, replicas: int = 200
):
    """Candidate / reference 50 % point - 1 and its event bootstrap error (flags: level x event)."""
    value = (
        half_point(amplitudes, cand.mean(axis=1))
        / half_point(amplitudes, sim.mean(axis=1))
        - 1
    )
    samples = []
    for _ in range(replicas):
        pick = rng.integers(0, sim.shape[1], sim.shape[1])
        try:
            samples.append(
                half_point(amplitudes, cand[:, pick].mean(axis=1))
                / half_point(amplitudes, sim[:, pick].mean(axis=1))
                - 1
            )
        except ValueError:
            continue
    return value, float(np.std(samples, ddof=1))


#: Random per channel spreads: sim_telarray configuration key and obdeect model key. One realisation
#: per program and run; they do not average out over the few channels of one compact image.
CHANNEL_SPREADS = {
    "gain_variation": "gain_relative_sigma",
    "qe_variation": "qe_relative_sigma",
    "discriminator_var_threshold": "discriminator_threshold_sigma",
    "discriminator_var_gate_length": "discriminator_gate_length_sigma",
}


def ideal_channels(setup, work: Path, model_path: Path):
    """Setup and obdeect model (dict and file) of a camera without channel-to-channel spreads."""
    config_dir = work / "ideal-cfg"
    if config_dir.exists():
        shutil.rmtree(config_dir)
    shutil.copytree(setup.config_dir, config_dir, symlinks=True)
    telescope = config_dir / f"CTAO-{setup.telescope}.cfg"
    zeros = "".join(f"{key} = 0\n" for key in CHANNEL_SPREADS)
    telescope.write_text(
        telescope.read_text(encoding="utf-8") + "\n" + zeros, encoding="utf-8"
    )
    model = json.loads(model_path.read_text(encoding="utf-8"))
    model["variations"].update(dict.fromkeys(CHANNEL_SPREADS.values(), 0.0))
    out = work / "ideal-model.json"
    out.write_text(json.dumps(model), encoding="utf-8")
    return dataclasses.replace(setup, config=config_dir / setup.config.name), model, out


def image_setup(setup, work: Path, pixels: int):
    """Setup whose LED list is only the first `pixels` Pixel lines (one LED per image position)."""
    lines = setup.camera_file.read_text(encoding="utf-8").splitlines()
    camera = work / "image-leds-camera.dat"
    selected = [line for line in lines if line.startswith("Pixel ")][:pixels]
    camera.write_text("\n".join(selected) + "\n", encoding="utf-8")
    led_setup = type(
        "ImageSetup", (cc.Setup,), {"camera_file": property(lambda _: camera)}
    )
    return led_setup(**setup.__dict__)


def image_chain(setup, work, model, tag, photons, positions, events) -> dict:
    """Self-triggered run of one image amplitude on both tools (NSB off)."""
    leds, setup = setup
    work.mkdir(parents=True, exist_ok=True)
    pst, iact, _ = cc.make_photons(leds, work, tag, photons, events, positions)
    native_pst = pst
    if setup.inject_scale != 1.0:
        scaled = max(1, round(photons * setup.inject_scale))
        native_pst, _, _ = cc.make_photons(
            leds, work, f"{tag}-inj", scaled, events, positions
        )
    native = cc.run_native(
        setup, model, native_pst, work / f"{tag}-native.npz", nsb=False
    )
    seed = cc.simtel_seed(setup)
    simtel = cc.run_simtel(setup, iact, work / f"{tag}-sim", nsb=False, seed=seed)
    if setup.null_reference:
        null_dir = work / f"{tag}-sim-null"
        second = cc.run_simtel(
            setup, iact, null_dir, nsb=False, seed=seed + cc.NULL_SEED_OFFSET
        )
        native = cc.simtel_as_native(
            native,
            second,
            null_dir / "sim_telarray.log",
            setup.telescope_id,
            work / f"{tag}-null-as-native.npz",
        )
    for path in (pst, iact, native_pst):
        cst.remove_inputs(path)
    return {
        "native": native,
        "simtel": simtel,
        "simtel_log": work / f"{tag}-sim" / "sim_telarray.log",
    }


def check_turnon(setup, work, args) -> tuple[dict, dict]:
    """Trigger fraction of a compact image vs amplitude (photons in the image), paired by event."""
    work.mkdir(parents=True, exist_ok=True)
    export = cc.export_model(setup, work / "model.json")
    pixels = json.loads(Path(export["path"]).read_text(encoding="utf-8"))["pixels"]
    xy = 100.0 * np.column_stack([pixels["x"], pixels["y"]])
    positions = xy[np.linalg.norm(xy - IMAGE_CENTRE_CM, axis=1) < IMAGE_RADIUS_CM]
    levels = [int(x) for x in args.levels.split(",")]
    setup, _, model_path = ideal_channels(setup, work, Path(export["path"]))
    leds = image_setup(setup, work, len(positions))

    def point(photons):
        # one directory per point: the runs write files with fixed names
        chain = image_chain(
            (leds, setup),
            work / f"image-{photons}",
            model_path,
            f"image-{photons}",
            photons,
            positions,
            args.events,
        )
        return ced.trigger_flags(*ct.turnon_flags(chain, setup))

    with ThreadPoolExecutor(len(levels)) as pool:
        results = list(pool.map(point, levels))
    flags, points = [], []
    for photons, (reference, candidate, unexpected) in zip(
        levels, results, strict=True
    ):
        flags.append((np.asarray(reference, float), np.asarray(candidate, float)))
        points.append(
            {
                "photons_per_pixel": photons,
                **ct.point_from_flags(reference, candidate, unexpected),
            }
        )
    worst = ct.turnon_metrics(points, 0.02)
    ct.require_expected_events(worst)
    amplitudes = np.array(levels, float) * len(positions)
    sim, cand = (np.array([f[i] for f in flags]) for i in (0, 1))
    rel, se = half_point_ratio(amplitudes, sim, cand, np.random.default_rng(setup.seed))
    metrics = {
        "trigger_fraction_diff_worst": worst["trigger_fraction_diff_worst"],
        "trigger_fraction_diff_worst_se": worst["trigger_fraction_diff_worst_se"],
        "turnon_transition_points": worst["turnon_transition_points"],
        "half_point_rel": rel,
        "half_point_rel_se": se,
        "half_point_sim_photons": half_point(amplitudes, sim.mean(axis=1)),
        "half_point_cand_photons": half_point(amplitudes, cand.mean(axis=1)),
    }
    return metrics, {"points": points, "image_pixels": len(positions)}


def rate_ratio(n_cand: int, n_ref: int, events: int) -> tuple[float, float]:
    """Ratio of Poisson rates -ln(1 - n/events) from counts of triggered events, and its error."""
    if not (0 < n_cand < events and 0 < n_ref < events):
        raise ValueError(
            f"trigger counts {n_cand}, {n_ref} of {events} events give no rate"
        )
    p = np.array([n_cand, n_ref]) / events
    rate = -np.log1p(-p)
    relative = np.sqrt(p / (events * (1 - p))) / rate
    ratio = float(rate[0] / rate[1])
    return ratio, float(ratio * np.hypot(*relative))


def check_moon(setup, work, args) -> tuple[dict, dict]:
    """Per NSB level: pedestal (forced read-out), accidental rate and flash trigger fraction."""
    levels = [float(x) for x in args.nsb.split(",")]
    thresholds = dict(
        zip(levels, (float(x) for x in args.thresholds.split(",")), strict=True)
    )
    chains = {
        tag: cst.run_level(
            setup, work, f"ped-{tag}", 1, args.events, scale, forced_trigger=True
        )
        for tag, scale in [("off", 0.0), *((f"nsb{k:g}", k) for k in levels)]
    }
    aligned = {
        tag: cc.aligned_events(c, setup.telescope_id) for tag, c in chains.items()
    }
    pedestal = ced.pedestal_nsb_metrics_from_data(
        ced.pedestal_nsb_arrays(aligned, setup.pedestal_samples)
    )
    metrics = {k: v for k, v in pedestal.items() if k.startswith("pedestal_nsb")}
    export = cc.export_model(setup, work / "trigger-model.json")
    model = json.loads(Path(export["path"]).read_text(encoding="utf-8"))
    key = bias.THRESHOLD_KEY[model["trigger"]["kind"]]
    empty = bias.empty_stream(setup, work / "empty", args.rate_events)
    # flash: the compact image of the turn-on check, near half efficiency at every threshold
    pixels = model["pixels"]
    xy = 100.0 * np.column_stack([pixels["x"], pixels["y"]])
    image = xy[np.linalg.norm(xy - IMAGE_CENTRE_CM, axis=1) < IMAGE_RADIUS_CM]
    (work / "signal").mkdir(parents=True, exist_ok=True)
    ideal, ideal_model, _ = ideal_channels(setup, work, Path(export["path"]))
    leds = image_setup(ideal, work / "signal", len(image))
    photons = dict(
        zip(levels, (int(x) for x in args.flash_photons.split(",")), strict=True)
    )
    flash = {
        k: cc.make_photons(
            leds,
            work / "signal",
            f"signal-x{k:g}",
            photons[k],
            args.flash_events,
            image,
        )[:2]
        for k in levels
    }

    def run(job):
        kind, level = job
        events, stream = (
            (args.rate_events, empty)
            if kind == "rate"
            else (args.flash_events, flash[level])
        )
        run_setup = dataclasses.replace(ideal, events=events)
        tag = f"{kind}-x{level:g}"
        return bias.run_point(
            run_setup,
            *stream,
            ideal_model,
            work,
            tag,
            thresholds[level],
            level,
            key,
            args.workers,
        )

    jobs = [(kind, level) for kind in ("rate", "flash") for level in levels]
    with ThreadPoolExecutor(len(jobs)) as pool:
        results = dict(zip(jobs, pool.map(run, jobs), strict=True))
    counts = []
    for level in levels:
        n_cand, n_sim = results["rate", level]
        ratio, se = rate_ratio(n_cand, n_sim, args.rate_events)
        metrics[f"rate_ratio_minus_one_x{level:g}"] = ratio - 1.0
        metrics[f"rate_ratio_minus_one_x{level:g}_se"] = se
        f_cand, f_sim = results["flash", level]
        p_cand, p_sim = f_cand / args.flash_events, f_sim / args.flash_events
        metrics[f"trigger_fraction_diff_x{level:g}"] = p_cand - p_sim
        metrics[f"trigger_fraction_diff_x{level:g}_se"] = float(
            np.sqrt((p_cand * (1 - p_cand) + p_sim * (1 - p_sim)) / args.flash_events)
        )
        metrics[f"trigger_fraction_sim_x{level:g}"] = p_sim
        counts.append(
            {
                "nsb": level,
                "threshold": thresholds[level],
                "rate_counts": [n_cand, n_sim],
                "flash_counts": [f_cand, f_sim],
            }
        )
    return metrics, {"counts": counts, "flash_photons_per_pixel": args.flash_photons}


CHECKS = {
    "baseline": check_baseline,
    "range": check_range,
    "timing": check_timing,
    "resolution": check_resolution,
    "turnon": check_turnon,
    "moon": check_moon,
}


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--check", required=True, choices=sorted(CHECKS))
    parser.add_argument(
        "--conditions", help="timing: name:photons:nsb, comma separated"
    )
    parser.add_argument(
        "--levels", help="range: pe per pixel; resolution: photons per pixel"
    )
    parser.add_argument(
        "--nsb", help="resolution/moon: NSB multipliers or rates (40MHz)"
    )
    parser.add_argument(
        "--nsb-scale", type=float, default=20.0, help="baseline: NSB multiplier"
    )
    parser.add_argument("--thresholds", help="moon: trigger threshold per NSB level")
    parser.add_argument(
        "--rate-events", type=int, default=20000, help="moon: empty events"
    )
    parser.add_argument(
        "--flash-events", type=int, default=20000, help="moon: flash events"
    )
    parser.add_argument(
        "--flash-photons", help="moon: photons per image pixel and NSB level"
    )
    parser.add_argument("--workers", type=int, default=4, help="moon: native workers")
    parser.add_argument("--inject-jitter-ns", type=float, default=0.0)
    parser.add_argument("--inject-smear", type=float, default=0.0)
    parser.add_argument("--inject-offset-adc", type=float, default=0.0)
    parser.add_argument("--inject-charge", type=float, default=1.0)


def main(argv=None) -> int:
    parser = cc.base_parser("SST camera checks, native camera vs sim_telarray mode 3")
    add_arguments(parser)
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    details = cc.collect_details(setup, {"case": args.check})
    metrics, more = CHECKS[args.check](setup, root / "work", args)
    details.update(more)
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
