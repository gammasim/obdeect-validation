"""Pixel-level camera tests, native camera vs sim_telarray camera-only mode (Bypass_Optics=3).

Modes (--mode):
- qe-groups (LST-CAM-07): the same photons on every pixel centre, pixel-to-pixel QE scatter switched
  off on both sides; photo-electron ratio of the low-QE to the high-QE pixel group against the value
  of the validation plan.
- angle (LST-CAM-08): parallel light on every pixel at the incidence angles --angles (random
  azimuth); photo-electrons relative to normal incidence, native minus sim_telarray, worst angle.
- peak-time (FC-CAM-05): flat flashes of --levels pe per pixel, read out at a fixed time; peak time
  of every pixel (sample of the maximum, and a fit of the model pulse shape), mean and RMS over
  pixels, native against sim_telarray, worst level.
- flatfield (NC-CAM-05): photons of the flasher element --element, flat-field coefficient
  (camera mean charge / pixel mean charge) of every pixel; distributions of both simulators over
  --realisations pixel realisations.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import cal_flasher, common
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_stimuli as cs
from obdeect_validation.adapters import pixel_pairs as pp

MODES = ("qe-groups", "angle", "peak-time", "flatfield")
WAVELENGTH_NM = 400.0
PULSE_MEAN_NS = 30.0
#: Fit grid around the peak sample [ns] and the samples of the fitted segment on each side.
FIT_STEP_NS = 0.05
FIT_SEGMENT = 4


def led_stream(setup, work: Path, tag: str, positions_cm, photons: int, events: int):
    """One LED on every pixel position (camera frame); at most 20 bunches per pixel and event."""
    leds = work / f"{tag}-leds.dat"
    n, radius = cc.uniform_led_file(
        setup.camera_file, leds, setup.leds_fraction, positions_cm
    )
    pst = work / f"{tag}.pst"
    common.command(
        [
            "obdeect", "sources", "run", "led",
            "--camera-file", leds,
            "--mirror-class", "1",
            "--use", " ".join(str(i) for i in range(n)),
            "--require", "0",
            "--observation-level", setup.altitude_m,
            "--seed", setup.seed,
            "--atmosphere-id", "-1",
            "--events", events,
            "--spectrum", f"fixed:wavelength_nm={WAVELENGTH_NM:g}",
            "--pulse", f"gauss:sigma_ns=0.5,mean_ns={PULSE_MEAN_NS:g}",
            "--photons", photons,
            "--bunch-size", max(1, photons // 20),
            "--camera-radius", f"{radius:.4f}",
            "--max-rows", "200000000",
            "-o", pst,
        ],
        work / f"{tag}-led.log",
    )  # fmt: skip
    return pst


def tilt_stream(source: Path, out: Path, angle_deg: float, seed: int) -> Path:
    """Copy of a stream with every photon at the angle angle_deg to the camera axis (random azimuth)."""
    from obdeect.stream import Reader, Writer

    rng = np.random.default_rng(seed)
    theta = np.radians(angle_deg)
    writer = None
    for record in Reader(str(source)):
        kind = record["type"]
        if kind == "stream":
            writer = Writer(str(out), record["metadata"]["producer"])
        elif kind == "photons":
            columns = dict(record["columns"])
            phi = rng.uniform(0.0, 2.0 * np.pi, len(columns["cx"]))
            sign = np.sign(columns["cz"])
            columns["cx"] = (np.sin(theta) * np.cos(phi)).astype(np.float32)
            columns["cy"] = (np.sin(theta) * np.sin(phi)).astype(np.float32)
            columns["cz"] = (sign * np.cos(theta)).astype(np.float32)
            writer.write_photons(
                record["telescope_id"], record["frame"], record["first_index"], columns
            )
        else:
            writer.write(kind, record["metadata"])
    writer.close()
    return out


# ---------------------------------------------------------------- qe-groups


def group_ratio(pe: np.ndarray, low: np.ndarray) -> tuple[float, float]:
    """Mean p.e. of the low group over that of the high group, with the standard error over events."""
    numerator = pe[:, low].mean(axis=1)
    denominator = pe[:, ~low].mean(axis=1)
    bias, se = gates.ratio_bias(numerator, denominator)
    return 1.0 + bias, se


def run_qe_groups(setup, args, work: Path, details: dict) -> dict:
    _, nominal = pp.model_dict(setup, work)
    scale = np.asarray(nominal["pixels"]["qe_scale"], dtype=float)
    low = scale < 0.5 * (scale.min() + scale.max())
    if low.all() or not low.any():
        raise RuntimeError("the camera model has a single QE group")

    def edit(model):
        model["variations"]["qe_relative_sigma"] = 0.0
        if args.inject:
            model["pixels"]["qe_scale"] = list(np.where(low, 1.01 * scale, scale))

    model, _ = pp.model_dict(setup, work, edit)
    pst = led_stream(
        setup, work, "qe", pp.pixel_positions_cm(nominal), args.photons, setup.events
    )
    chain = pp.run_pair(setup, model, pst, work, "qe", sim_extra=["qe_variation=0"])
    aligned = cc.aligned_events(chain, setup.telescope_id)
    native, se_native = group_ratio(aligned["native_pe"], low)
    sim, se_sim = group_ratio(aligned["sim_pe"], low)
    details["pixels_low_high"] = [int(low.sum()), int((~low).sum())]
    details["model_qe_scales"] = sorted(float(x) for x in set(scale))
    return {
        "qe_ratio_native": native,
        "qe_ratio_native_se": se_native,
        "qe_ratio_sim": sim,
        "qe_ratio_sim_se": se_sim,
        "qe_ratio_native_minus_plan": native - args.expected_ratio,
        "qe_ratio_sim_minus_plan": sim - args.expected_ratio,
        "events_matched": len(aligned["numbers"]),
    }


# ---------------------------------------------------------------- angle


def run_angle(setup, args, work: Path, details: dict) -> dict:
    def edit(model):
        if args.inject:
            guide = model["detection"]["light_guide"]
            guide["y"] = [
                y * 0.98 if x > 0.01 else y for x, y in zip(guide["x"], guide["y"])
            ]

    model, nominal = pp.model_dict(setup, work, edit)
    positions = pp.pixel_positions_cm(nominal)
    base = led_stream(setup, work, "normal", positions, args.photons, setup.events)
    angles = [0.0] + [float(a) for a in args.angles.split(",") if float(a) > 0]
    sums = {}
    for index, angle in enumerate(angles):
        tag = f"a{angle:g}"
        pst = tilt_stream(base, work / f"{tag}.pst", angle, setup.seed + index)
        chain = pp.run_pair(setup, model, pst, work, tag, seed_offset=index)
        aligned = cc.aligned_events(chain, setup.telescope_id)
        sums[angle] = {
            side: aligned[f"{side}_pe"].sum(axis=1) for side in ("native", "sim")
        }
        cs.remove_inputs(pst)
    rows = []
    for angle in angles[1:]:
        relative, errors = {}, {}
        for side in ("native", "sim"):
            top, bottom = sums[angle][side], sums[0.0][side]
            ratio = top.sum() / bottom.sum()
            relative[side] = ratio
            errors[side] = ratio * np.hypot(
                top.std(ddof=1) / (top.mean() * np.sqrt(top.size)),
                bottom.std(ddof=1) / (bottom.mean() * np.sqrt(bottom.size)),
            )
        rows.append(
            {
                "angle_deg": angle,
                "value": float(relative["native"] - relative["sim"]),
                "se": float(np.hypot(errors["native"], errors["sim"])),
                "relative_native": float(relative["native"]),
                "relative_sim": float(relative["sim"]),
            }
        )
    details["angles"] = rows
    worst = gates.worst_by_verdict(rows, args.margin)
    return {
        "angle_response_diff_worst": worst["value"],
        "angle_response_diff_worst_se": worst["se"],
        "angle_worst_deg": worst["angle_deg"],
        "angle_points": len(rows),
    }


# ---------------------------------------------------------------- peak-time


def pulse_templates(shape_x, shape_y, interval: float):
    """Fit templates: (offsets [ns] of the pulse from the segment's peak sample, unit-norm samples)."""
    x, y = np.asarray(shape_x, float), np.asarray(shape_y, float)
    peak = x[np.argmax(y)]
    offsets = np.arange(-interval, interval + FIT_STEP_NS / 2, FIT_STEP_NS)
    k = np.arange(-FIT_SEGMENT, FIT_SEGMENT + 1) * interval
    templates = np.array(
        [np.interp(k - d + peak, x, y, left=0.0, right=0.0) for d in offsets]
    )
    templates -= templates.mean(axis=1, keepdims=True)
    templates /= np.linalg.norm(templates, axis=1, keepdims=True)
    return offsets, templates


def peak_times(traces: np.ndarray, offsets, templates, interval: float):
    """Per pixel: time of the maximum sample and of the best-fitting pulse shape (ns, window frame).

    traces: (pixels, samples). The fit is a shape-only least-squares fit (free offset and scale) of
    the segment around the maximum.
    """
    peak = traces.argmax(axis=1)
    index = peak[:, None] + np.arange(-FIT_SEGMENT, FIT_SEGMENT + 1)[None, :]
    index = np.clip(index, 0, traces.shape[1] - 1)
    segment = np.take_along_axis(traces, index, axis=1).astype(float)
    best = np.argmax(segment @ templates.T, axis=1)
    return peak * interval, peak * interval + offsets[best]


def time_statistics(samples, offsets, templates, interval: float) -> np.ndarray:
    """(events, 4): mean and RMS over pixels of the peak-sample time and of the fitted time."""
    out = np.empty((len(samples), 4))
    for i, event in enumerate(samples):
        sample_time, fit_time = peak_times(event[0], offsets, templates, interval)
        out[i] = (
            sample_time.mean(),
            sample_time.std(),
            fit_time.mean(),
            fit_time.std(),
        )
    return out


def time_rows(level: float, native: np.ndarray, sim: np.ndarray) -> dict:
    """Differences (native - sim) of the peak-time mean and relative RMS of one level, with se."""
    n = len(native)
    rows = {}
    for name, column in (("peak", 0), ("fit", 2)):
        diff = native[:, column].mean() - sim[:, column].mean()
        se = np.sqrt(
            native[:, column].var(ddof=1) / n + sim[:, column].var(ddof=1) / len(sim)
        )
        rows[f"{name}_mean"] = {
            "level_pe": level,
            "value": float(diff),
            "se": float(se),
        }
        a, b = native[:, column + 1], sim[:, column + 1]
        ratio = a.mean() / b.mean()
        se = ratio * np.sqrt(
            a.var(ddof=1) / (n * a.mean() ** 2)
            + b.var(ddof=1) / (len(b) * b.mean() ** 2)
        )
        rows[f"{name}_rms"] = {
            "level_pe": level,
            "value": float(ratio - 1.0),
            "se": float(se),
            "rms_native_ns": float(a.mean()),
            "rms_sim_ns": float(b.mean()),
        }
    return rows


def run_peak_time(setup, args, work: Path, details: dict) -> dict:
    model, nominal = pp.model_dict(setup, work)
    # Both tools place their readout window relative to their own trigger, so a delay common to all
    # pixels is not seen: the injected error shifts the candidate times at analysis level.
    shift = 0.3 if args.inject else 0.0
    positions = pp.pixel_positions_cm(nominal)
    electronics = nominal["electronics"]
    interval = 1.0 / electronics["sampling_rate"]
    shape = electronics["gains"][0]["pulse_shape"]
    offsets, templates = pulse_templates(shape["x"], shape["y"], interval)
    block = min(args.block, setup.events)
    collected: dict[str, list] = {}
    for level_index, level in enumerate(float(x) for x in args.levels.split(",")):
        photons = max(1, round(level * args.photons_per_pe))
        stats = {"native": [], "sim": []}
        for part in range(max(1, setup.events // block)):
            tag = f"l{level_index}-{part}"
            pst = led_stream(setup, work, tag, positions, photons, block)
            chain = pp.run_pair(
                setup, model, pst, work, tag, forced=False,
                seed_offset=100 * level_index + part,
            )  # fmt: skip
            aligned = cc.aligned_events(chain, setup.telescope_id)
            for side, series in stats.items():
                values = time_statistics(
                    aligned[f"{side}_samples"], offsets, templates, interval
                )
                if side == "native":
                    values[:, [0, 2]] += shift
                series.append(values)
            cs.remove_inputs(
                pst, chain["native"], chain["simtel"], work / f"{tag}-sim" / "sim.hdata"
            )
        rows = time_rows(level, *(np.concatenate(stats[s]) for s in ("native", "sim")))
        for name, row in rows.items():
            collected.setdefault(name, []).append(row)
    details["levels"] = collected
    metrics = {}
    for name, key, margin in (
        ("peak_mean", "peak_time_mean_diff_ns", 0.1),
        ("peak_rms", "peak_time_rms_rel", 0.03),
        ("fit_mean", "fit_time_mean_diff_ns", 0.1),
        ("fit_rms", "fit_time_rms_rel", 0.03),
    ):
        worst = gates.worst_by_verdict(collected[name], margin)
        metrics[key] = worst["value"]
        metrics[f"{key}_se"] = worst["se"]
    return metrics


# ---------------------------------------------------------------- flatfield


def coefficients(samples, pedestal, window) -> np.ndarray:
    """Flat-field coefficient per pixel: camera mean charge / pixel mean charge (high gain)."""
    charge = cc.gain_charge_array(samples, 0, pedestal, window).mean(axis=0)
    return charge.mean() / charge


def run_flatfield(setup, args, work: Path, details: dict) -> dict:
    params = cal_flasher.element_parameters(args.element)
    angular, _ = cal_flasher.angular_spec(params, directory=work)
    pulse, _ = cal_flasher.pulse_spec(params)

    def edit(model):
        if args.inject:
            model["variations"]["gain_relative_sigma"] *= 3.0

    model, _ = pp.model_dict(setup, work, edit)
    pooled = {"native": [], "sim": []}
    for index in range(args.realisations):
        tag = f"ff{index}"
        pst = work / f"{tag}.pst"
        common.command(
            cal_flasher.flasher_argv(
                args.element, params, pst, args.photons, setup.events, 1.2,
                angular, pulse, seed=cal_flasher.SEED + index,
            ),
            work / f"{tag}-flasher.log",
        )  # fmt: skip
        chain = pp.run_pair(setup, model, pst, work, tag, seed_offset=index)
        aligned = cc.aligned_events(chain, setup.telescope_id)
        for side, series in pooled.items():
            series.append(
                coefficients(
                    aligned[f"{side}_samples"], setup.pedestal_samples, setup.window
                )
            )
        details.setdefault("mean_pe_per_pixel", []).append(
            float(aligned["sim_pe"].mean())
        )
        cs.remove_inputs(pst)
    native, sim = (np.concatenate(pooled[s]) for s in ("native", "sim"))
    rng = np.random.default_rng(1)
    ratios = [
        rng.choice(native, native.size).std() / rng.choice(sim, sim.size).std()
        for _ in range(200)
    ]
    return {
        "ff_coefficient_ad_p": gates.distribution_pvalue(native, sim)["pvalue"],
        "ff_coefficient_mean_diff": float(native.mean() - sim.mean()),
        "ff_coefficient_mean_diff_se": float(
            np.hypot(native.std() / np.sqrt(native.size), sim.std() / np.sqrt(sim.size))
        ),
        "ff_coefficient_rms_rel": float(native.std() / sim.std() - 1.0),
        "ff_coefficient_rms_rel_se": float(np.std(ratios, ddof=1)),
        "ff_coefficient_rms_native": float(native.std()),
        "ff_coefficient_rms_sim": float(sim.std()),
    }


def main(argv=None) -> int:
    parser = cc.base_parser("Pixel-level camera tests, native camera vs sim_telarray")
    parser.add_argument("--mode", choices=MODES, required=True)
    parser.add_argument("--expected-ratio", type=float, help="qe-groups: plan value")
    parser.add_argument("--angles", default="5,10,15,20,25,30", help="angle: deg")
    parser.add_argument("--margin", type=float, default=0.005, help="angle: margin")
    parser.add_argument("--levels", default="5,10,20,50,200", help="peak-time: pe")
    parser.add_argument("--photons-per-pe", type=float, default=4.0)
    parser.add_argument(
        "--block", type=int, default=500, help="peak-time: events per run"
    )
    parser.add_argument("--element", help="flatfield: flasher element")
    parser.add_argument("--realisations", type=int, default=5)
    parser.add_argument(
        "--inject", action="store_true", help="injected error on the native model"
    )
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    work = root / "work"
    work.mkdir(parents=True, exist_ok=True)
    details = cc.collect_details(setup, {"case": args.mode, "injected": args.inject})
    run = {
        "qe-groups": run_qe_groups,
        "angle": run_angle,
        "peak-time": run_peak_time,
        "flatfield": run_flatfield,
    }[args.mode]
    metrics = run(setup, args, work, details)
    common.write_results(metrics, json.loads(json.dumps(details, default=float)), root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
