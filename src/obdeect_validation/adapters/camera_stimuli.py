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

from obdeect_validation.adapters import camera_chunks, common, site_nsb
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_event_data as ced
from obdeect_validation.adapters import camera_methods as cm
from obdeect_validation.adapters import camera_timing as timing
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
    cc.check_enabled_pixels(out.with_suffix(".log"), "candidate (obdeect camera)")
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
    cc.check_enabled_pixels(out_dir / "sim_telarray.log", "reference (sim_telarray)")
    output = out_dir / "sim.simtel"
    if not output.is_file():
        raise RuntimeError(f"no sim_telarray output: {out_dir / 'sim_telarray.log'}")
    log_text = (out_dir / "sim_telarray.log").read_text(errors="replace")
    if SIMTEL_PHOTOELECTRON_LIMIT in log_text:
        raise RuntimeError(
            "sim_telarray dropped every event above its MAX_PHOTOELECTRONS limit "
            f"(2.5e6 photoelectrons per event): reduce the level ({out_dir / 'sim_telarray.log'})"
        )
    dropped = common.simtel_dropped_input(log_text)
    if dropped:
        raise RuntimeError(f"sim_telarray dropped input ({dropped[0]})")
    return output


#: sim_telarray message of an event above its compiled photoelectron limit (the event is ignored).
SIMTEL_PHOTOELECTRON_LIMIT = "Too many photoelectrons"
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
    return cc.gain_charge_array(samples, gain, pedestal, window)


# --------------------------------------------------------------------------------------------
# Modes
# --------------------------------------------------------------------------------------------


def level_timing_pairs(chain: dict, setup):
    """(sim, native) matched trigger times of one level, or None when it has too few triggers."""
    try:
        sim, native, _ = timing.timing_pairs(chain, setup)
    except RuntimeError:
        return None
    return sim, native


def linearity_event_data(setup, chains: dict, fadc_max) -> dict:
    """Linearity event data of all levels (chains: level -> chain); see camera_event_data."""
    data: dict = {}
    for level in sorted(chains):
        aligned = cc.aligned_events(chains[level], setup.telescope_id)
        data.update(
            ced.linearity_arrays(
                f"lin{level:g}",
                aligned,
                setup.pedestal_samples,
                setup.window,
                fadc_max,
                level_timing_pairs(chains[level], setup),
            )
        )
    return data


def linearity_params(
    setup, photons_by_level, fadc_max, cells, margins, n_boot, levels
) -> dict:
    return {
        "margins": margins,
        "levels": [float(x) for x in levels],
        "photons_by_level": {f"{k:g}": int(v) for k, v in photons_by_level.items()},
        "fadc_max": fadc_max,
        "cells": float(cells),
        "pedestal": ced.slice_to_list(setup.pedestal_samples),
        "window": ced.slice_to_list(setup.window),
        "n_boot": int(n_boot),
    }


def single_pe_metrics(
    aligned: dict, setup, n_boot: int = cm.BOOTSTRAP_REPLICAS
) -> dict:
    """Single-pe metrics (see the module docstring), from the event data of camera_event_data."""
    data = ced.single_pe_arrays(aligned, setup.pedestal_samples, setup.window)
    return ced.single_pe_metrics_from_data(data, n_boot)


def pixel_flat_metrics(
    aligned: dict, setup, n_boot: int = cm.BOOTSTRAP_REPLICAS
) -> dict:
    """Pixel-to-pixel spread of the mean charge per pixel, native and sim, with paired bootstrap."""
    data = ced.pixel_flat_arrays(aligned, setup.pedestal_samples, setup.window)
    return ced.pixel_flat_metrics_from_data(data, n_boot)


def linearity_metrics(
    setup,
    chains: dict,
    photons_by_level: dict,
    fadc_max,
    cells: float,
    margins: dict[str, float],
    n_boot: int = cm.BOOTSTRAP_REPLICAS,
) -> dict:
    """Linearity, gain switching, timing, intensity resolution and transfer function (see docstring).

    margins: equivalence margins of the worst-point gates ("charge", "resolution", "switch"); the
    worst point of each is the one with the worst verdict (gates.worst_by_verdict).
    """
    data = linearity_event_data(setup, chains, fadc_max)
    params = linearity_params(
        setup, photons_by_level, fadc_max, cells, margins, n_boot, sorted(chains)
    )
    return ced.linearity_metrics_from_data(data, params)


def pedestal_nsb_metrics(setup, chains: dict) -> dict:
    """Pedestal per NSB tag (off, nsb1, nsb3, ...), AC residual, DC rise and afterpulse tail."""
    aligned_by_tag = {
        tag: cc.aligned_events(chain, setup.telescope_id)
        for tag, chain in chains.items()
    }
    data = ced.pedestal_nsb_arrays(aligned_by_tag, setup.pedestal_samples)
    return ced.pedestal_nsb_metrics_from_data(data)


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
    chunk_data: dict = {}  # per-event data of the run (camera_chunks, merged by chunked cases)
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
            data = ced.single_pe_arrays(aligned, setup.pedestal_samples, setup.window)
            metrics.update(ced.single_pe_metrics_from_data(data, args.bootstrap))
            chunk_data = ced.with_params(
                data,
                {
                    "n_boot": args.bootstrap,
                    "pedestal": ced.slice_to_list(setup.pedestal_samples),
                    "window": ced.slice_to_list(setup.window),
                },
            )
            details["photons_per_led"] = setup.photons
        elif args.mode == "pixel-flat":
            level = 50.0
            n_photons = max(1, round(level * args.photons_per_pe))
            chain = run_level(
                setup, work, "flat", n_photons, setup.events, 0.0, pixel_split=True
            )
            aligned = cc.aligned_events(chain, setup.telescope_id)
            data = ced.pixel_flat_arrays(aligned, setup.pedestal_samples, setup.window)
            metrics.update(ced.pixel_flat_metrics_from_data(data, args.bootstrap))
            chunk_data = ced.with_params(
                data,
                {
                    "n_boot": args.bootstrap,
                    "pedestal": ced.slice_to_list(setup.pedestal_samples),
                    "window": ced.slice_to_list(setup.window),
                },
            )
            details["photons_per_led"] = n_photons
        elif args.mode == "linearity":
            levels = parse_levels(args.levels)
            chains, photons = {}, {}
            for level in levels:
                n_photons = max(1, round(level * args.photons_per_pe))
                tag = f"lin{level:g}"
                # Forced read-out: low levels can fall below the trigger threshold on both sides.
                chains[level] = run_level(
                    setup,
                    work,
                    tag,
                    n_photons,
                    setup.events,
                    0.0,
                    forced_trigger=True,
                )
                photons[level] = n_photons
            params = linearity_params(
                setup,
                photons,
                args.fadc_max,
                args.cells,
                json.loads(args.margins),
                args.bootstrap,
                levels,
            )
            data = linearity_event_data(setup, chains, args.fadc_max)
            metrics.update(ced.linearity_metrics_from_data(data, params))
            chunk_data = ced.with_params(data, params)
            details["photons_by_level"] = {f"{k:g}": v for k, v in photons.items()}
        else:
            chains = {}
            nsb_levels = parse_levels(args.levels)
            chains["off"] = run_level(
                setup,
                work,
                "ped-off",
                setup.photons,
                setup.events,
                0.0,
                forced_trigger=True,
            )
            for k in nsb_levels:
                if k <= 0:
                    continue
                chains[f"nsb{k:g}"] = run_level(
                    setup,
                    work,
                    f"ped-nsb{k:g}",
                    setup.photons,
                    setup.events,
                    k,
                    forced_trigger=True,
                )
            aligned_by_tag = {
                tag: cc.aligned_events(chain, setup.telescope_id)
                for tag, chain in chains.items()
            }
            data = ced.pedestal_nsb_arrays(aligned_by_tag, setup.pedestal_samples)
            metrics.update(ced.pedestal_nsb_metrics_from_data(data))
            chunk_data = ced.with_params(
                data,
                {
                    "pedestal": ced.slice_to_list(setup.pedestal_samples),
                    "window": ced.slice_to_list(setup.window),
                },
            )
        metrics["candidate_pipeline_complete"] = 1
    except cc.NoEnabledPixels as error:  # the setup blocks the case: BLOCKED, not ERROR
        cc.write_blocked(root, metrics, details, error, verdict="BLOCKED")
        return 0
    except (
        RuntimeError,
        OSError,
        ValueError,
    ) as error:  # reported in details, never a pass
        cc.write_blocked(root, metrics, details, error)
        return 0
    if chunk_data:
        camera_chunks.save_chunk_data(root, chunk_data)
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
