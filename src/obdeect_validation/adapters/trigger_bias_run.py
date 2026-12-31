"""NSB-only accidental trigger counts vs threshold: native obdeect camera and sim_telarray mode 3.

Zero signal photons: every event is an empty photon event (obdeect sources run led --photons 0), so
the triggers are accidental (night-sky background only). For each NSB level (multiplier of the model
nsb_rate, sim_telarray nsb_scaling_factor) and each threshold of the scan, the same number of events
is simulated by both sides and the triggered events are counted:

- native: obdeect camera run on a copy of the exported model with trigger.threshold = threshold and
  pixels.nsb_rate multiplied by the NSB level (the zenith auto-scale of the model is kept at level 1
  only, as sim_telarray applies it for nsb_scaling_factor 1 only);
- reference: sim_telarray, Bypass_Optics = 3, the trigger threshold set with -C <kind threshold key>
  and nsb_scaling_factor = level.

The count table is analysed by adapters/trigger_bias_curve.analyse_table (rates, bias with Poisson
errors, threshold at the nominal rate). Exposure = events x --exposure-per-event-ns (plan: 1 us).

Reference class: sim_telarray (camera-only mode). The native side is the candidate.
"""

from __future__ import annotations

import copy
import json
import math
import subprocess
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common
from obdeect_validation.adapters import trigger_bias_curve as bc

#: sim_telarray -C key of the discriminator threshold of each trigger kind (model parameter names).
THRESHOLD_KEY = {
    "analog_sum": "asum_threshold",
    "majority": "discriminator_threshold",
    "digital_sum": "dsum_threshold",
}


def injected_threshold(kind: str, threshold: float, scale: float) -> float:
    """Trigger threshold times the injected scale; whole FADC counts for the digital sum."""
    scaled = threshold * scale
    if kind != "digital_sum" or scale == 1.0:
        return scaled
    # away from the unscaled value, so that the injected error cannot round away
    return float(math.ceil(scaled) if scale > 1.0 else math.floor(scaled))


def scaled_model(model: dict, threshold: float, nsb_level: float) -> dict:
    """Copy of the model with the trigger threshold and the per-pixel NSB rate scaled.

    As sim_telarray (sim_config.c), the zenith NSB auto-scale applies at level 1 only.
    """
    out = copy.deepcopy(model)
    out["trigger"]["threshold"] = float(threshold)
    out["pixels"]["nsb_rate"] = [
        float(x) * nsb_level for x in model["pixels"]["nsb_rate"]
    ]
    if nsb_level != 1.0 and "electronics" in out:
        out["electronics"].pop("nsb_autoscale_airmass", None)
    return out


def sim_argv(
    setup: cc.Setup,
    iact: Path,
    out_dir: Path,
    nsb_level: float,
    threshold: float,
    key: str,
    seed_offset: int = 0,
) -> list[str]:
    """sim_telarray camera-only command with the NSB level and the threshold set (-C).

    seed_offset: added to the random seed (the null variant runs a second sim_telarray seed).
    """
    argv = cc.simtel_argv(
        setup,
        iact,
        out_dir,
        nsb_level,
        seed=cc.simtel_seed(setup) + seed_offset,
    )
    # sim_telarray takes options before the input file (the last element of simtel_argv).
    return argv[:-1] + ["-C", f"{key}={threshold:g}", argv[-1]]


def sim_trigger_ids(path: Path, telescope_id: int) -> set[int]:
    """Ids of the events with ADC samples of one telescope, read one event at a time.

    cc.read_eventio holds the waveforms of all events (several GB per run of this camera).
    """
    from eventio import SimTelFile

    with SimTelFile(str(path)) as stream:
        return {
            int(event["event_id"])
            for event in stream
            if "adc_samples" in event["telescope_events"].get(telescope_id, {})
        }


def count_sim_triggers(path: Path, telescope_id: int) -> int:
    """Telescope events written by sim_telarray (only triggered events carry ADC samples)."""
    return len(sim_trigger_ids(path, telescope_id))


#: Flag of ``obdeect camera run`` that this adapter needs (obdeect >= commit ff09bed).
TRIGGER_ONLY_FLAG = "--trigger-only"


def preflight_obdeect(executable: str = "obdeect") -> None:
    """Raise if the obdeect on PATH has no ``camera run --trigger-only`` (too old for this adapter)."""
    try:
        process = subprocess.run(
            [executable, "camera", "run", "--help"],
            capture_output=True,
            text=True,
            check=False,
        )
    except OSError as exc:
        raise RuntimeError(
            f"cannot run {executable!r} for the preflight: {exc}"
        ) from exc
    help_text = process.stdout + process.stderr
    if TRIGGER_ONLY_FLAG not in help_text:
        raise RuntimeError(
            "obdeect too old: camera run has no --trigger-only (needs obdeect >= ff09bed); "
            "rebuild the image"
        )


def native_run(setup, model_path: Path, pst: Path, out: Path, workers: int) -> Path:
    """obdeect camera run with NSB; --workers runs telescope simulations concurrently (same output)."""
    out.unlink(missing_ok=True)
    argv = [
        "obdeect",
        "camera",
        "run",
        model_path,
        pst,
        "--seed",
        setup.seed,
        "--telescope",
        setup.telescope_id,
        "--output",
        out,
        "--zenith-deg",
        f"{setup.zenith_deg:g}",
        "--nsb",
        TRIGGER_ONLY_FLAG,  # only the trigger decisions are counted: no waveforms in memory
        "--workers",
        workers,
    ]
    common.command(argv, out.with_suffix(".log"))
    return out


NULL_SEED_OFFSET = 100_000


def sim_count(setup, iact, root, tag, threshold, nsb_level, key, seed_offset=0) -> int:
    """Triggered events of one sim_telarray camera-only run at the threshold and NSB level."""
    out_dir = root / f"{tag}-simtel{'-null' if seed_offset else ''}"
    out_dir.mkdir(parents=True, exist_ok=True)
    for stale in (out_dir / "sim.simtel", out_dir / "sim.hdata"):
        stale.unlink(missing_ok=True)
    argv = sim_argv(setup, iact, out_dir, nsb_level, threshold, key, seed_offset)
    common.command(argv, out_dir / "sim_telarray.log", cwd=out_dir)
    output = out_dir / "sim.simtel"
    if not output.is_file():
        raise RuntimeError(f"no sim_telarray output: {out_dir / 'sim_telarray.log'}")
    dropped = common.simtel_dropped_input(
        (out_dir / "sim_telarray.log").read_text(errors="replace")
    )
    if dropped:
        raise RuntimeError(f"sim_telarray dropped input ({dropped[0]})")
    return count_sim_triggers(output, setup.telescope_id)


def run_point(
    setup, pst, iact, model, root, tag, threshold, nsb_level, key, workers=1
) -> tuple[int, int]:
    """Candidate and reference triggered counts of one threshold and NSB level.

    Variants: null_reference replaces the native camera by a second sim_telarray seed;
    inject_scale multiplies the native trigger threshold (injected error of the candidate).
    """
    if setup.null_reference:
        candidate = sim_count(
            setup, iact, root, tag, threshold, nsb_level, key, NULL_SEED_OFFSET
        )
    else:
        model_path = root / f"{tag}-model.json"
        native_threshold = injected_threshold(
            model["trigger"].get("kind"), threshold, setup.inject_scale
        )
        model_path.write_text(
            json.dumps(scaled_model(model, native_threshold, nsb_level)),
            encoding="utf-8",
        )
        native = native_run(setup, model_path, pst, root / f"{tag}-native.npz", workers)
        candidate = int(np.count_nonzero(cc.read_camera_npz(native)["triggered"]))
    return candidate, sim_count(setup, iact, root, tag, threshold, nsb_level, key)


def empty_stream(setup: cc.Setup, work: Path, events: int) -> tuple[Path, Path]:
    """Zero-photon event stream (.pst) and its sim_telarray EventIO (.iact), without --bypass-optics.

    obdeect stream to-simtel --bypass-optics 3 refuses a stream without camera-frame photons, so the
    EventIO is written without that option (the stream carries no photons, the frame does not matter).
    """
    work.mkdir(parents=True, exist_ok=True)
    parameters, _missing = cc.resolve_parameters(
        setup.models_dir, setup.telescope, setup.model_version
    )
    mirror_class = cc.camera_mirror_class(parameters)
    camera_map = work / "camera-map.txt"
    camera_map.write_text(
        "# telescope_id mirror_class camera_rotation_deg\n"
        f"{setup.telescope_id} {mirror_class} 0.0\n",
        encoding="utf-8",
    )
    leds = work / "empty-leds.dat"
    n_pixels, camera_radius_m = cc.uniform_led_file(
        setup.camera_file, leds, setup.leds_fraction
    )
    pst, iact = work / "empty.pst", work / "empty.iact"
    common.command(
        [
            "obdeect",
            "sources",
            "run",
            "led",
            "--camera-file",
            leds,
            "--mirror-class",
            str(mirror_class),
            "--use",
            " ".join(str(i) for i in range(n_pixels)),
            "--require",
            "0",
            "--observation-level",
            setup.altitude_m,
            "--seed",
            setup.seed,
            "--atmosphere-id",
            "-1",
            "--events",
            events,
            "--spectrum",
            "fixed:wavelength_nm=400",
            "--pulse",
            f"gauss:sigma_ns=0.5,mean_ns={setup.pulse_mean_ns:g}",
            "--photons",
            0,
            "--bunch-size",
            "1",
            "--camera-radius",
            f"{camera_radius_m:.4f}",
            "-o",
            pst,
        ],
        work / "empty-led.log",
    )
    common.command(
        ["obdeect", "stream", "to-simtel", "--camera-map", camera_map, "-o", iact, pst],
        work / "empty-to-simtel.log",
    )
    return pst, iact


def add_arguments(parser) -> None:
    parser.add_argument(
        "--thresholds", required=True, help="comma-separated thresholds (model units)"
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="concurrent telescope simulations of the native run",
    )
    parser.add_argument(
        "--nsb-levels", default="1", help="comma-separated NSB multipliers (default 1)"
    )
    parser.add_argument(
        "--rate-margin",
        type=float,
        required=True,
        help="equivalence margin of the relative rate bias (case gate)",
    )
    parser.add_argument(
        "--min-rate-hz",
        type=float,
        required=True,
        help="reference rate (Hz) above which a threshold enters the bias comparison",
    )
    parser.add_argument(
        "--exposure-per-event-ns",
        type=float,
        default=1000.0,
        help="exposure of one empty event (ns); plan: 1 us",
    )


def analyse(root: Path, args) -> tuple[dict, dict]:
    preflight_obdeect()
    setup = cc.setup_from_args(args)
    thresholds = [float(v) for v in args.thresholds.split(",") if v.strip()]
    levels = [float(v) for v in args.nsb_levels.split(",") if v.strip()]
    export = cc.export_model(setup, root / "model.json")
    model = json.loads(Path(export["path"]).read_text(encoding="utf-8"))
    key = THRESHOLD_KEY[model["trigger"]["kind"]]
    pst, iact = empty_stream(setup, root / "work", setup.events)
    table = {
        "thresholds": thresholds,
        "exposure_s": setup.events * args.exposure_per_event_ns * 1e-9,
        "nsb": {},
    }
    points = []
    for level in levels:
        label = f"{level:g}"
        native_counts, ref_counts = [], []
        for threshold in thresholds:
            tag = f"x{label}-t{threshold:g}"
            n_native, n_ref = run_point(
                setup, pst, iact, model, root, tag, threshold, level, key, args.workers
            )
            native_counts.append(n_native)
            ref_counts.append(n_ref)
            points.append(
                {
                    "nsb_level": level,
                    "threshold": threshold,
                    "native": n_native,
                    "reference": n_ref,
                }
            )
        table["nsb"][label] = {"native": native_counts, "reference": ref_counts}
    result = bc.analyse_table(
        table, margin=args.rate_margin, min_rate=args.min_rate_hz, proton_file=None
    )
    details = {
        "reference_class": "sim_telarray (Bypass_Optics=3, camera-only, zero signal photons)",
        "trigger_kind": model["trigger"]["kind"],
        "threshold_key": key,
        "exposure_s": table["exposure_s"],
        "events": setup.events,
        "points": points,
        "table": table,
        "model_file": export["path"],
        "model_sha256": export["sha256"],
        "details_analysis": result["details"],
        "safe_threshold_rule": result["details"]["safe_threshold_rule"],
    }
    return result["metrics"], details


def main(argv=None) -> int:
    parser = cc.base_parser(
        "NSB-only accidental trigger counts: native obdeect camera vs sim_telarray mode 3"
    )
    add_arguments(parser)
    args = parser.parse_args(argv)
    root = Path.cwd()
    metrics, details = analyse(root, args)
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
