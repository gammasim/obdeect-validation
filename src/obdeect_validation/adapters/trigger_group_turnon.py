"""Trigger turn-on of one trigger group, native camera vs sim_telarray mode 3, NSB on.

Only the pixels of one group near the camera centre are flashed: the 21 pixels of an LST analog
sum, the 9 pixels of a FlashCam digital-sum patch, or three neighbouring pixels of a NectarCAM
3NN group. The night-sky background of the model is on and the trigger is the telescope's own.
Pixel-to-pixel variations are switched off on both sides: with them the two tools draw different
thresholds and gains for the few flashed pixels, and the turn-on of one group would compare the
draws and not the trigger.

Metrics (level = mean photons per flashed pixel, given as photo-electrons x --photons-per-pe):
- trigger_fraction_diff_worst (+ _se): paired triggered-fraction difference of the worst level;
- turnon_half_point_rel_diff (+ _se): 50 % point (interpolated in the level) native / sim - 1,
  standard error from a paired event bootstrap;
- turnon_transition_points: levels with a reference fraction between 2 % and 98 %.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_event_data as ced
from obdeect_validation.adapters import camera_stimuli as cs
from obdeect_validation.adapters import camera_trigger, common
from obdeect_validation.adapters import pixel_pairs as pp

#: sim_telarray settings that switch the pixel-to-pixel variations off.
SIM_NOMINAL_PIXELS = (
    "qe_variation=0",
    "gain_variation=0",
    "pm_voltage_variation=0",
    "fadc_var_sensitivity=0",
    "fadc_lg_var_sensitivity=0",
    "fadc_var_pedestal=0",
    "fadc_lg_var_pedestal=0",
    "discriminator_var_threshold=0",
    "discriminator_var_gate_length=0",
    "discriminator_var_time_over_threshold=0",
    "discriminator_var_sigsum_over_threshold=0",
    "discriminator_output_var_percent=0",
    "transit_time_error=0",
)
#: The same on the native model (event-level spreads stay on both sides).
NATIVE_PIXEL_VARIATIONS = (
    "qe_relative_sigma",
    "gain_relative_sigma",
    "voltage_relative_sigma",
    "sensitivity_relative_sigma",
    "pedestal_sigma",
    "pedestal_calibration_sigma",
    "discriminator_threshold_sigma",
    "discriminator_gate_length_sigma",
    "discriminator_time_over_threshold_sigma",
    "discriminator_output_var_percent",
    "transit_time_error",
)
BOOTSTRAP = 200


def nominal_pixels(variations: dict) -> None:
    """Set every run-level pixel variation of the native model to zero."""
    for name in NATIVE_PIXEL_VARIATIONS:
        if name in variations:
            value = variations[name]
            variations[name] = [0.0] * len(value) if isinstance(value, list) else 0.0


def flashed_pixels(model: dict) -> list[int]:
    """Pixel indices of the flashed group (the group closest to the camera centre)."""
    x, y = np.asarray(model["pixels"]["x"]), np.asarray(model["pixels"]["y"])
    enabled = np.asarray(model["pixels"]["enabled"], dtype=bool)
    groups = []
    for group in model["trigger"]["groups"]:
        members = set(group["pixels"])
        for sources in group.get("presum_from") or []:
            members.update(sources)
        if all(enabled[i] for i in members):
            members = sorted(members)
            groups.append(
                (np.hypot(x[members].mean(), y[members].mean()), members, group)
            )
    if not groups:
        raise RuntimeError("no trigger group with all pixels enabled")
    _, members, group = min(groups, key=lambda item: item[0])
    if model["trigger"]["kind"] != "majority":
        return members
    # three mutually neighbouring pixels: the required (head) pixel and two adjacent members
    head = group["pixels"][int(np.argmax(group["required"]))]
    pitch = 1.1 * model["pixel_size"]

    def near(a, b):
        return np.hypot(x[a] - x[b], y[a] - y[b]) <= pitch

    others = [i for i in members if i != head and near(i, head)]
    for a in others:
        for b in others:
            if a < b and near(a, b):
                return sorted([head, a, b])
    raise RuntimeError("no three mutually neighbouring pixels in the group")


def half_point(levels, fractions) -> float:
    """Level of 50 % trigger fraction, linear between the two levels around the first crossing."""
    for i in range(1, len(levels)):
        if fractions[i - 1] < 0.5 <= fractions[i]:
            step = (0.5 - fractions[i - 1]) / (fractions[i] - fractions[i - 1])
            return float(levels[i - 1] + step * (levels[i] - levels[i - 1]))
    raise ValueError("the levels do not bracket a trigger fraction of 50 %")


def half_point_difference(levels, flags, seed: int = 1, replicas: int = BOOTSTRAP):
    """(native / sim - 1 of the 50 % point, bootstrap se); flags: per level (sim, native) bools."""

    def value(sample):
        sim = half_point(levels, [s.mean() for s, _ in sample])
        native = half_point(levels, [n.mean() for _, n in sample])
        return native / sim - 1.0, sim, native

    central, sim, native = value(flags)
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(replicas):
        sample = []
        for s, n in flags:
            index = rng.integers(0, len(s), len(s))
            sample.append((s[index], n[index]))
        try:
            draws.append(value(sample)[0])
        except ValueError:
            continue
    if len(draws) < replicas // 2:
        raise ValueError("the 50 % point is not stable under resampling")
    return central, float(np.std(draws, ddof=1)), sim, native


def led_stream(setup, work, tag, positions, use, photons, events, wavelength) -> Path:
    leds = work / f"{tag}-leds.dat"
    _, radius = cc.uniform_led_file(setup.camera_file, leds, 1.0, positions)
    pst = work / f"{tag}.pst"
    common.command(
        [
            "obdeect", "sources", "run", "led",
            "--camera-file", leds,
            "--mirror-class", "1",
            "--use", " ".join(str(i) for i in use),
            "--require", "0",
            "--observation-level", setup.altitude_m,
            "--seed", setup.seed,
            "--atmosphere-id", "-1",
            "--events", events,
            "--spectrum", f"fixed:wavelength_nm={wavelength:g}",
            "--pulse", "gauss:sigma_ns=0.5,mean_ns=30",
            "--photons", photons,
            "--camera-radius", f"{radius:.4f}",
            "-o", pst,
        ],
        work / f"{tag}-led.log",
    )  # fmt: skip
    return pst


def main(argv=None) -> int:
    parser = cc.base_parser(
        "Turn-on of one trigger group, native camera vs sim_telarray"
    )
    parser.add_argument("--levels", required=True, help="p.e. per flashed pixel")
    parser.add_argument("--photons-per-pe", type=float, default=4.0)
    parser.add_argument(
        "--wavelength",
        type=float,
        default=400.0,
        help="LED wavelength [nm]; a lower QE gives finer steps of the photo-electron level",
    )
    parser.add_argument("--block", type=int, default=5000, help="events per run")
    parser.add_argument("--inject-threshold-factor", type=float, default=1.0)
    parser.add_argument("--inject-threshold-add", type=float, default=0.0)
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    work = root / "work"
    details = cc.collect_details(setup, {"case": "trigger group turn-on", "nsb": "on"})

    def edit(model):
        nominal_pixels(model["variations"])
        trigger = model["trigger"]
        trigger["threshold"] = (
            trigger["threshold"] * args.inject_threshold_factor
            + args.inject_threshold_add
        )

    model, data = pp.model_dict(setup, work, edit)
    positions = pp.pixel_positions_cm(data)
    use = flashed_pixels(data)
    levels = [float(x) for x in args.levels.split(",")]
    block = min(args.block, setup.events)
    flags, points, unexpected = [], [], 0
    for level_index, level in enumerate(levels):
        photons = max(1, round(level * args.photons_per_pe))
        sim_flags, native_flags = [], []
        for part in range(max(1, setup.events // block)):
            tag = f"l{level_index}-{part}"
            pst = led_stream(
                setup, work, tag, positions, use, photons, block, args.wavelength
            )
            chain = pp.run_pair(
                setup, model, pst, work, tag, nsb_scale=1.0, forced=False,
                seed_offset=100 * level_index + part,
                sim_extra=list(SIM_NOMINAL_PIXELS),
            )  # fmt: skip
            reference, candidate, extra = ced.trigger_flags(
                *camera_trigger.turnon_flags(chain, setup)
            )
            sim_flags.append(reference)
            native_flags.append(candidate)
            unexpected += extra
            cs.remove_inputs(
                pst, chain["native"], chain["simtel"], work / f"{tag}-sim" / "sim.hdata"
            )
        reference, candidate = np.concatenate(sim_flags), np.concatenate(native_flags)
        flags.append((reference, candidate))
        points.append(
            {"pe": level, "photons": photons}
            | camera_trigger.point_from_flags(reference, candidate, 0)
        )
    metrics = camera_trigger.turnon_metrics(points, 0.02)
    metrics["turnon_unexpected_reference_events"] = unexpected
    camera_trigger.require_expected_events(metrics)
    details["flashed_pixels"] = use
    details["threshold_native"] = data["trigger"]["threshold"]
    details["points"] = points
    try:
        value, se, sim, native = half_point_difference(levels, flags)
    except ValueError as error:
        details["half_point"] = str(error)
    else:
        metrics |= {
            "turnon_half_point_rel_diff": value,
            "turnon_half_point_rel_diff_se": se,
            "turnon_half_point_pe_sim": sim,
            "turnon_half_point_pe_native": native,
        }
    common.write_results(metrics, json.loads(json.dumps(details, default=float)), root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
