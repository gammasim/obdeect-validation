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
  intensity resolution per level (B-TEL-1010); transfer-function deviation (B-TEL-1390). No trigger times:
  every event is read out by force (camera_timing compares trigger times).
- pedestal-nsb: pedestal per NSB multiplier (0 = off, then --levels such as 1,3,10), pedestal_metrics of
  camera_pedestal per level, AC residual (zero analytically), DC baseline rise linearity, NSB photoelectron tail
  fraction >= 4 pe in the NSB x1 events (LST-CAM-09; LED light is 1 photon per LED here).
- pixel-flat: flat field of --photons-per-pe x pe-level photons; pixel-to-pixel spread of the mean charge
  per pixel (LST-CAM-05, NC-REQ-08), paired-bootstrap relative difference.

The pure functions are in camera_methods.py.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_chunks, common
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_event_data as ced
from obdeect_validation.adapters import camera_methods as cm
from obdeect_validation.adapters import camera_timing as timing
from obdeect_validation.adapters import obdeect_cli as cli

MODES = ("single-pe", "linearity", "pedestal-nsb", "pixel-flat")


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
    # obdeect takes --nsb-scale or --zenith-deg, not both. As sim_telarray (sim_config.c), the zenith
    # auto-scale applies at level 1 only; any other level replaces it.
    scaled = nsb_scale > 0 and nsb_scale != 1.0
    return cli.camera_run(
        model,
        pst,
        seed=setup.seed,
        telescope=setup.telescope_id,
        output=out,
        nsb=nsb_scale > 0,
        nsb_scale=f"{nsb_scale:g}" if scaled else None,
        zenith_deg=None if scaled else f"{setup.zenith_deg:g}",
        readout_all=forced_trigger,
        forced_readout_time=(
            f"{forced_time_ns:g}"
            if forced_trigger and forced_time_ns is not None
            else None
        ),
    )


#: Trigger threshold no signal reaches (in the units of every trigger kind).
UNREACHABLE_THRESHOLD = 1_000_000_000


def untriggerable_model(model: Path, out: Path) -> Path:
    """Copy of the native model with a trigger threshold that is never reached."""
    data = json.loads(Path(model).read_text(encoding="utf-8"))
    data["trigger"]["threshold"] = UNREACHABLE_THRESHOLD
    out.write_text(json.dumps(data), encoding="utf-8")
    return out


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

    obdeect reads an event it triggers itself at its own trigger time and applies the forced time
    only to the others, so a forced run uses a model that cannot trigger (untriggerable_model):
    every event is then read out at forced_time_ns, as sim_telarray reads every event at the fake
    trigger time. The native trigger flags of a forced run are therefore all False.
    """
    out.unlink(missing_ok=True)
    if forced_trigger:
        model = untriggerable_model(model, out.with_suffix(".model.json"))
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
    extra: list | None = None,
) -> Path:
    """sim_telarray camera-only run with nsb_scaling_factor = nsb_scale and additional
    ``-C`` settings (extra); returns its EventIO output."""
    argv = cc.simtel_argv(
        setup, iact, out_dir, nsb_scale, seed=seed, forced_trigger=forced_trigger
    )
    for setting in extra or []:
        argv[-1:-1] = ["-C", setting]
    return cc.simtel_output(argv, out_dir, check=_check_simtel_log)


def _check_simtel_log(log: Path) -> None:
    cc.check_enabled_pixels(log, "reference (sim_telarray)")
    if SIMTEL_PHOTOELECTRON_LIMIT in log.read_text(errors="replace"):
        raise RuntimeError(
            "sim_telarray dropped every event above its MAX_PHOTOELECTRONS limit "
            f"(2.5e6 photoelectrons per event): reduce the level ({log})"
        )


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
    forced_time_ns: float | None = None,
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
    positions = None
    if pixel_split:
        # pixel-flat: light on every pixel; with random LED positions the pixel-to-pixel spread is
        # that of the number of LEDs per pixel (about 100 %) and hides the camera's own spread
        pixels = json.loads(model.read_text(encoding="utf-8"))["pixels"]
        positions = 100.0 * np.column_stack([pixels["x"], pixels["y"]])
    pst, iact, n_pixels = cc.make_photons(setup, work, tag, photons, events, positions)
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
            seed=cc.simtel_seed(setup),
            forced_trigger=forced_trigger,
        ),
    )
    simtel = simtel_run(
        setup,
        iact,
        work / f"{tag}-sim",
        nsb_scale,
        cc.simtel_seed(setup),
        forced_trigger,
    )
    forced_time = (
        forced_time_ns
        if forced_time_ns is not None
        else fake_trigger_time(simtel.parent / "sim_telarray.log")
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
        second = simtel_run(
            setup,
            iact,
            work / f"{tag}-sim-null",
            nsb_scale,
            cc.simtel_seed(setup) + cc.NULL_SEED_OFFSET,
            forced_trigger,
        )
        native = cc.null_candidate(setup, native, second, work, tag)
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


#: Charge above the pedestal per event and pixel for one gain: (events, pixels).
gain_charge = cc.gain_charge_array


def level_timing_pairs(chain: dict, setup):
    """(sim, native) matched trigger times of one level, or None when it has too few triggers.

    A forced run has none: sim_telarray's time there is the fake trigger (median photoelectron
    time) and the native model cannot trigger. Trigger times are compared by camera_timing.
    """
    try:
        sim, native, _ = timing.timing_pairs(chain, setup)
    except RuntimeError:
        return None
    return sim, native


def linearity_event_data(setup, chains: dict, fadc_max) -> dict:
    """Linearity event data of all levels (chains: level -> chain); see camera_event_data."""
    data: dict = {}
    for level in sorted(chains):
        data |= ced.linearity_arrays(
            f"lin{level:g}",
            cc.aligned_events(chains[level], setup.telescope_id),
            setup.pedestal_samples,
            setup.window,
            fadc_max,
            level_timing_pairs(chains[level], setup),
        )
    return data


def linearity_params(
    setup, photons_by_level, fadc_max, cells, margins, n_boot, levels
) -> dict:
    """margins: equivalence margins of the worst-point gates ("charge", "resolution", "switch")."""
    return {
        "margins": margins,
        "levels": [float(x) for x in levels],
        "photons_by_level": {f"{k:g}": int(v) for k, v in photons_by_level.items()},
        "fadc_max": fadc_max,
        "cells": float(cells),
        **ced.window_params(setup),
        "n_boot": int(n_boot),
    }


def single_pe_metrics(
    aligned: dict, setup, n_boot: int = cm.BOOTSTRAP_REPLICAS
) -> dict:
    data = ced.single_pe_arrays(aligned, setup.pedestal_samples, setup.window)
    return ced.single_pe_metrics_from_data(data, n_boot)


def pixel_flat_metrics(
    aligned: dict, setup, n_boot: int = cm.BOOTSTRAP_REPLICAS
) -> dict:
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
    params = linearity_params(
        setup, photons_by_level, fadc_max, cells, margins, n_boot, sorted(chains)
    )
    data = linearity_event_data(setup, chains, fadc_max)
    return ced.linearity_metrics_from_data(data, params)


def _pedestal_nsb_data(setup, chains: dict) -> dict:
    aligned = {
        tag: cc.aligned_events(chain, setup.telescope_id)
        for tag, chain in chains.items()
    }
    return ced.pedestal_nsb_arrays(aligned, setup.pedestal_samples)


def pedestal_nsb_metrics(setup, chains: dict) -> dict:
    """Pedestal per NSB tag (off, nsb1, nsb3, ...), AC residual, DC rise and afterpulse tail."""
    return ced.pedestal_nsb_metrics_from_data(_pedestal_nsb_data(setup, chains))


def parse_levels(text: str) -> list[float]:
    return [float(x) for x in str(text).split(",") if x.strip()]


# Every mode returns (event data, run parameters): the metrics are computed from them by
# camera_chunks.pooled_metrics, the function that also merges the chunks of a chunked case.


def mode_flat_light(setup, args, work: Path, details: dict):
    """single-pe (--photons, every event read out) and pixel-flat (50 pe level, light on every pixel)."""
    spe = args.mode == "single-pe"
    photons = setup.photons if spe else max(1, round(50.0 * args.photons_per_pe))
    chain = run_level(
        setup, work, "spe" if spe else "flat", photons, setup.events, 0.0,
        forced_trigger=spe, pixel_split=not spe,
    )  # fmt: skip
    aligned = cc.aligned_events(chain, setup.telescope_id)
    arrays = ced.single_pe_arrays if spe else ced.pixel_flat_arrays
    data = arrays(aligned, setup.pedestal_samples, setup.window)
    details["photons_per_led"] = photons
    return data, {"n_boot": args.bootstrap, **ced.window_params(setup)}


def mode_linearity(setup, args, work: Path, details: dict):
    levels = parse_levels(args.levels)
    chains, photons = {}, {}
    for level in levels:
        photons[level] = max(1, round(level * args.photons_per_pe))
        # Forced read-out: low levels can fall below the trigger threshold on both sides.
        chains[level] = run_level(
            setup,
            work,
            f"lin{level:g}",
            photons[level],
            setup.events,
            0.0,
            forced_trigger=True,
        )
    margins = json.loads(args.margins)
    params = linearity_params(
        setup, photons, args.fadc_max, args.cells, margins, args.bootstrap, levels
    )
    data = linearity_event_data(setup, chains, args.fadc_max)
    details["photons_by_level"] = {f"{k:g}": v for k, v in photons.items()}
    return data, params


def mode_pedestal_nsb(setup, args, work: Path, details: dict):
    runs = [("off", "ped-off", 0.0)] + [
        (f"nsb{k:g}", f"ped-nsb{k:g}", k) for k in parse_levels(args.levels) if k > 0
    ]
    chains = {
        key: run_level(
            setup, work, tag, setup.photons, setup.events, scale, forced_trigger=True
        )
        for key, tag, scale in runs
    }
    return _pedestal_nsb_data(setup, chains), ced.window_params(setup)


RUN_MODE = {
    "single-pe": mode_flat_light,
    "linearity": mode_linearity,
    "pedestal-nsb": mode_pedestal_nsb,
    "pixel-flat": mode_flat_light,
}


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
    common.add_injection_argument(parser)
    args = parser.parse_args(argv)
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    metrics: dict = {"candidate_pipeline_complete": 0}
    details = cc.collect_details(setup, {"case": args.mode, "levels": args.levels})
    details["stimulus_mode"] = args.mode
    details["bootstrap_replicas"] = args.bootstrap
    try:
        data, params = RUN_MODE[args.mode](setup, args, root / "work", details)
        # per-event data of the run (camera_chunks, merged by chunked cases)
        chunk_data = ced.with_params(data, params)
        metrics.update(camera_chunks.pooled_metrics(args.mode, chunk_data))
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
    camera_chunks.save_chunk_data(root, chunk_data)
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
