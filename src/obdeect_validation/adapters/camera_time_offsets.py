"""FlashCam pulse sampling and per-pixel time offsets of the native camera.

Modes (--mode):
- sampling (FC-CAM-03): one photo-electron per pixel at fixed times spread over the 4 ns sample,
  noise-free readout; every ADC sample against the model's pulse table (value at the end of the
  sample bin, photo-electron time quantised to 1/40 of a sample).
- offsets (FC-CAM-06, FC-CAM-07): per-pixel time offsets (transit time after compensation) of the
  realised native camera, against the offsets sim_telarray draws (CHANNEL_SAVE_RESTORE file) and
  against an independent Monte Carlo of the transit-time and compensation formula evaluated from
  the model parameters.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common
from obdeect_validation.adapters import pixel_pairs as pp

PHASES = 40  # phase bins per FADC sample (the row: 1/40 phase quantisation)
AMPLITUDE = 30000.0  # counts per p.e. at the peak: rounding is below 2e-5 of it
PEDESTAL = 200.0
PHOTON_TIME_NS = 80.0
INJECT_SHIFT_NS = 0.11
PHOTONS_PER_PIXEL = 40  # offsets: every pixel gets a photo-electron
ANALYTIC_DRAWS = 400_000


def _flat_detection(model: dict, qe: float) -> None:
    """Flat detection efficiency qe for every photon, without time jitter."""
    detection = model["detection"]
    detection["quantum_efficiency"] = {"x": [200.0, 900.0], "y": [qe, qe]}
    detection.pop("filter", None)
    detection.pop("light_guide", None)
    detection["collection_efficiency"] = 1.0
    model["spe"]["time_jitter"] = 0.0


def _photons(pixels: dict, index: np.ndarray, times: np.ndarray) -> dict:
    """Photons at normal incidence on the pixel centres of ``index`` at ``times`` (float32 columns)."""
    n = len(index)
    columns = {
        "x": np.asarray(pixels["x"])[index],
        "y": np.asarray(pixels["y"])[index],
        "cx": np.zeros(n),
        "cy": np.zeros(n),
        "cz": np.ones(n),
        "t": times,
        "w": np.ones(n),
        "wavelength": np.full(n, 400.0),
    }
    return {k: np.ascontiguousarray(v, dtype=np.float32) for k, v in columns.items()}


# ---------------------------------------------------------------- sampling (FC-CAM-03)


def expected_samples(
    pe_time, readout_start, n_samples, interval, shape_x, shape_y
) -> np.ndarray:
    """(pixels, samples) analytic ADC values: pedestal + amplitude x pulse at the end of each bin.

    pe_time and readout_start in the ADC frame [ns]; the grid origin is that of readout_start.
    """
    quantum = interval / PHASES
    phase = np.floor((pe_time - readout_start) / quantum)
    quantised = readout_start + (phase + 0.5) * quantum
    end = readout_start + (np.arange(n_samples) + 1) * interval
    values = np.interp(
        end[None, :] - quantised[:, None], shape_x, shape_y, left=0.0, right=0.0
    )
    return PEDESTAL + AMPLITUDE * values


def run_sampling(setup, args, work: Path, details: dict) -> dict:
    from obdeect.camera import simulate

    def edit(model):
        _flat_detection(model, 1.0)
        model.pop("variations", None)
        model["spe"]["amplitude_pdf"] = {"x": [0.999999, 1.000001], "y": [1.0, 1.0]}
        model["spe"].pop("amplitude_pdf_nsb", None)
        model["pixels"]["qe_scale"] = [1.0] * len(model["pixels"]["x"])
        model["pixels"]["gain_scale"] = [1.0] * len(model["pixels"]["x"])
        model["pixels"]["time_offset"] = [0.0] * len(model["pixels"]["x"])
        model["electronics"].pop("pixel_current", None)
        gain = model["electronics"]["gains"][0]
        gain.update(
            noise=0.0, pedestal=PEDESTAL, amplitude=AMPLITUDE, max_signal=65535.0
        )

    _, model = pp.model_dict(setup, work, edit)
    electronics = model["electronics"]
    interval = 1.0 / electronics["sampling_rate"]
    shape = electronics["gains"][0]["pulse_shape"]
    index = np.flatnonzero(model["pixels"]["enabled"])
    n_pixels = len(index)
    # fixed sub-sample times: a step of 1/(PHASES * 4) sample per pixel, over several samples
    offsets = (np.arange(n_pixels) % (PHASES * 8)) * interval / (PHASES * 4)
    times = (PHOTON_TIME_NS + offsets).astype(np.float32)
    camera = simulate.compile_camera(model, nominal=True, nsb_scale=0.0)
    # first call: the time origin and grid of the event (they do not depend on the readout time)
    probe = simulate.simulate_telescope(
        camera, _photons(model["pixels"], index, times),
        seed=setup.seed, event=1, telescope=1, readout=False,
    )  # fmt: skip
    result = simulate.simulate_telescope(
        camera, _photons(model["pixels"], index, times),
        seed=setup.seed, event=1, telescope=1, calibration=True,
        forced_readout_time=float(PHOTON_TIME_NS - probe.time_origin + 20.0),
    )  # fmt: skip
    if result.photoelectrons_primary != n_pixels or result.samples is None:
        raise RuntimeError(
            f"{result.photoelectrons_primary} photo-electrons for {n_pixels} photons "
            f"(gap {result.weight_gap}, masked {result.weight_masked}, back {result.weight_back}, "
            f"qe {result.weight_qe}), readout {result.samples is not None}"
        )
    shift = INJECT_SHIFT_NS if args.inject else 0.0
    analytic = expected_samples(
        times.astype(float) - result.time_origin + shift,
        result.readout_start,
        result.samples.shape[-1],
        interval,
        shape["x"],
        shape["y"],
    )
    samples = result.samples[0][index].astype(float)
    difference = np.abs(samples - analytic)
    details["readout_start_ns"] = result.readout_start
    details["time_origin_ns"] = result.time_origin
    details["phases_covered"] = int(
        np.unique(
            np.floor(
                ((times.astype(float) - result.time_origin - result.readout_start) % interval)
                / (interval / PHASES)
            )
        ).size
    )  # fmt: skip
    details["max_abs_difference_counts"] = float(difference.max())
    return {
        # beyond the half count of the integer ADC value, relative to the single-p.e. amplitude
        "sample_residual_rel_max": float(max(difference.max() - 0.5, 0.0) / AMPLITUDE),
        "sample_phases_covered": details["phases_covered"],
        "samples_compared": int(samples.size),
    }


# ---------------------------------------------------------------- offsets (FC-CAM-06/07)


def analytic_offsets(parameters: dict, n: int, seed: int) -> np.ndarray:
    """Independent Monte Carlo of the offset formula from the simulation-model parameters.

    d = (T - T1) (1/sqrt(v) - 1) + N(0, error), with the voltage v = N(1, sigma_v / (1 - f)) *
    g^(1/index), f = V1/V and g = N(1, gain) / (N(1, qe) N(1, sensitivity)) (flat-fielded gain);
    residual = d - step floor((d + N(0, comp_error)) / step + 1/2).
    """

    def value(name, default=0.0):
        return parameters[name]["value"] if name in parameters else default

    rng = np.random.default_rng(seed)
    total, first, v1, v4 = (float(x) for x in value("pm_transit_time"))
    fraction = v1 / v4 if v4 else v1
    gain = rng.normal(1.0, float(value("gain_variation")), n)
    divisor = rng.normal(1.0, float(value("fadc_var_sensitivity")), n)
    if value("flatfielding", True):
        divisor = divisor * rng.normal(1.0, float(value("qe_variation")), n)
    voltage = rng.normal(1.0, float(value("pm_voltage_variation")) / (1 - fraction), n)
    voltage *= (gain / divisor) ** (1.0 / float(value("pm_gain_index")))
    delay = (total - first) * (1.0 / np.sqrt(voltage) - 1.0)
    delay += rng.normal(0.0, float(value("transit_time_error")), n)
    step = float(value("transit_time_compensate_step"))
    if step > 0:
        error = rng.normal(0.0, float(value("transit_time_compensate_error")), n)
        delay -= step * np.floor((delay + error) / step + 0.5)
    return delay


def native_offsets(model: dict, seed: int) -> np.ndarray:
    """Per-pixel time offsets of one realisation of the native camera [ns]."""
    from obdeect.camera import simulate

    enabled = np.flatnonzero(model["pixels"]["enabled"])
    index = np.repeat(enabled, PHOTONS_PER_PIXEL)
    times = np.full(len(index), PHOTON_TIME_NS, np.float32)
    camera = simulate.compile_camera(
        model, seed=seed, run=1, telescope=1, nsb_scale=0.0
    )
    result = simulate.simulate_telescope(
        camera, _photons(model["pixels"], index, times),
        seed=seed, event=1, telescope=1, readout=False,
    )  # fmt: skip
    offsets = result.pixel_first_time[enabled] - float(np.float32(PHOTON_TIME_NS))
    if not np.all(np.isfinite(offsets)):
        raise RuntimeError("a pixel without photo-electron")
    return offsets


def read_channel_offsets(path: Path) -> np.ndarray:
    """transit_delay of every pixel from a sim_telarray CHANNEL_SAVE_RESTORE file."""
    values = []
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if not fields or fields[0] in ("#", "Tel"):
            continue
        # with a low-gain channel: ich qe current amp amp_lg disc disabled delay ...; 5 values
        # per FADC after 14 leading fields; without it 13 leading fields and 3 values per FADC
        low_gain = len(fields) >= 19
        values.append(float(fields[7 if low_gain else 6]))
    return np.array(values)


def sim_offsets(setup, model: dict, work: Path, seed: int) -> np.ndarray:
    """The offsets sim_telarray draws for one instrument realisation (random_seed = seed)."""
    pst, iact, _ = cc.make_photons(setup, work, f"tiny{seed}", 1, 1)
    status = work / f"channels-{seed}.dat"
    status.unlink(missing_ok=True)
    pp.simtel(
        setup, iact, work / f"sim{seed}", 0.0, seed, True,
        [f"channel_save_restore={status}"],
    )  # fmt: skip
    pst.unlink()
    iact.unlink()
    values = read_channel_offsets(status)
    if len(values) != len(model["pixels"]["x"]):
        raise RuntimeError(f"{len(values)} channels in {status}")
    return values[np.asarray(model["pixels"]["enabled"], dtype=bool)]


def compare(native: np.ndarray, reference: np.ndarray, prefix: str) -> dict:
    """AD p-value and effect sizes (mean, RMS) of two offset samples."""
    rng = np.random.default_rng(2)
    ratios = [
        rng.choice(native, native.size).std()
        / rng.choice(reference, reference.size).std()
        for _ in range(200)
    ]
    return {
        f"{prefix}_ad_p": gates.distribution_pvalue(native, reference)["pvalue"],
        f"{prefix}_mean_diff_ns": float(native.mean() - reference.mean()),
        f"{prefix}_mean_diff_ns_se": float(
            np.hypot(
                native.std() / np.sqrt(native.size),
                reference.std() / np.sqrt(reference.size),
            )
        ),
        f"{prefix}_rms_rel": float(native.std() / reference.std() - 1.0),
        f"{prefix}_rms_rel_se": float(np.std(ratios, ddof=1)),
        f"{prefix}_rms_native_ns": float(native.std()),
        f"{prefix}_rms_reference_ns": float(reference.std()),
    }


def run_offsets(setup, args, work: Path, details: dict) -> dict:
    def edit(model):
        _flat_detection(model, 0.5)
        model["variations"]["transit_time_sigma"] = 0.0
        if args.inject:
            model["variations"]["transit_time_compensate_error"] += 0.3

    _, model = pp.model_dict(setup, work, edit)
    parameters, _missing = cc.resolve_parameters(
        setup.models_dir, setup.telescope, setup.model_version
    )
    reference_seeds = [cc.simtel_seed(setup) + i for i in range(args.realisations)]
    sim = np.concatenate([sim_offsets(setup, model, work, s) for s in reference_seeds])
    if args.null_reference:
        native = np.concatenate(
            [sim_offsets(setup, model, work, s + 1000) for s in reference_seeds]
        )
    else:
        native = np.concatenate(
            [native_offsets(model, setup.seed + i) for i in range(args.realisations)]
        )
    analytic = analytic_offsets(parameters, ANALYTIC_DRAWS, 3)
    details["pixels_times_realisations"] = int(native.size)
    details["model_parameters"] = {
        name: parameters[name]["value"]
        for name in (
            "pm_transit_time",
            "pm_voltage_variation",
            "pm_gain_index",
            "gain_variation",
            "qe_variation",
            "fadc_var_sensitivity",
            "transit_time_compensate_step",
            "transit_time_compensate_error",
            "transit_time_error",
        )
    }
    if args.against == "analytic":
        metrics = compare(native, analytic, "offset")
        metrics["offset_sim_vs_analytic_ad_p"] = gates.distribution_pvalue(
            sim, analytic
        )["pvalue"]
    else:
        metrics = compare(native, sim, "offset")
    return metrics


def main(argv=None) -> int:
    parser = cc.base_parser("FlashCam pulse sampling and per-pixel time offsets")
    parser.add_argument("--mode", choices=("sampling", "offsets"), required=True)
    parser.add_argument("--against", choices=("sim", "analytic"), default="sim")
    parser.add_argument("--realisations", type=int, default=10)
    parser.add_argument("--inject", action="store_true", help="injected native error")
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    work = root / "work"
    work.mkdir(parents=True, exist_ok=True)
    details = cc.collect_details(setup, {"case": args.mode, "injected": args.inject})
    run = run_sampling if args.mode == "sampling" else run_offsets
    metrics = run(setup, args, work, details)
    common.write_results(metrics, json.loads(json.dumps(details, default=float)), root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
