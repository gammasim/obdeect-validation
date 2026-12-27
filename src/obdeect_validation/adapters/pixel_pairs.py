"""One photon stream through the native camera and sim_telarray camera-only mode, with model edits.

Also the LED stream, two-sample comparison and case setup shared by the pixel-level and group-level
camera tests. The native model is the simtools export,
optionally edited (JSON keys of obdeect.camera.model); sim_telarray takes matching ``-C`` settings.
The candidate model of the injection variants is edited on the obdeect side only.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_stimuli as cs
from obdeect_validation.adapters import common


def model_dict(setup, work: Path, edit=None, name: str = "model.json") -> tuple:
    """(path, dict) of the exported native model, after ``edit(dict)``."""
    work.mkdir(parents=True, exist_ok=True)
    nominal = work / "model.json"
    if not nominal.is_file():
        cc.export_model(setup, nominal)
    data = json.loads(nominal.read_text(encoding="utf-8"))
    if edit is None:
        return nominal, data
    data = copy.deepcopy(data)
    edit(data)
    path = work / (name if name != "model.json" else "model-edited.json")
    path.write_text(json.dumps(data), encoding="utf-8")
    return path, data


def pixel_positions_cm(model: dict) -> np.ndarray:
    """Pixel centres of the (rotated) camera model, cm."""
    pixels = model["pixels"]
    return 100.0 * np.column_stack([pixels["x"], pixels["y"]])


def to_simtel(setup, pst: Path, work: Path, tag: str) -> Path:
    """sim_telarray camera-only input of a camera-frame stream."""
    parameters, _missing = cc.resolve_parameters(
        setup.models_dir, setup.telescope, setup.model_version
    )
    camera_map = work / "camera-map.txt"
    camera_map.write_text(
        "# telescope_id mirror_class camera_rotation_deg\n"
        f"{setup.telescope_id} {cc.camera_mirror_class(parameters)} 0.0\n",
        encoding="utf-8",
    )
    iact = work / f"{tag}.iact"
    common.command(
        [
            "obdeect",
            "stream",
            "to-simtel",
            "--camera-map",
            camera_map,
            "--bypass-optics",
            "3",
            "-o",
            iact,
            pst,
        ],
        work / f"{tag}-to-simtel.log",
    )
    return iact


def run_pair(
    setup,
    model: Path,
    pst: Path,
    work: Path,
    tag: str,
    *,
    nsb_scale: float = 0.0,
    forced: bool = True,
    seed_offset: int = 0,
    sim_extra: list | None = None,
    native_extra: dict | None = None,
) -> dict:
    """Both simulators on one stream: {"native": npz, "simtel": eventio, "simtel_log": log}.

    With ``setup.null_reference`` the candidate is a second sim_telarray seed in the native layout.
    ``seed_offset`` changes the seeds of both sides (independent blocks / pixel realisations).
    """
    iact = to_simtel(setup, pst, work, tag)
    seed = cc.simtel_seed(setup) + 10 * seed_offset
    output = cs.simtel_run(
        setup, iact, work / f"{tag}-sim", nsb_scale, seed, forced, sim_extra
    )
    log = output.parent / "sim_telarray.log"
    native_setup = copy.copy(setup)
    native_setup.seed = setup.seed + 1000 * seed_offset
    native = cs.native_run(
        native_setup,
        model,
        pst,
        work / f"{tag}-native.npz",
        nsb_scale,
        forced,
        cs.fake_trigger_time(log) if forced else None,
    )
    if setup.null_reference:
        second = cs.simtel_run(
            setup,
            iact,
            work / f"{tag}-sim-null",
            nsb_scale,
            seed + cc.NULL_SEED_OFFSET,
            forced,
            sim_extra,
        )
        native = cc.null_candidate(setup, native, second, work, tag)
    cs.remove_inputs(iact)
    return {"native": native, "simtel": output, "simtel_log": log}


def led_stream(
    setup,
    work: Path,
    tag: str,
    positions_cm,
    photons: int,
    events: int,
    *,
    use=None,
    fraction: float | None = None,
    wavelength: float = 400.0,
    extra: list | None = None,
) -> Path:
    """LED stream with one LED on every pixel position (camera frame); ``use``: LEDs that flash
    (default all), ``fraction``: LED disk radius fraction, ``extra``: further options."""
    leds = work / f"{tag}-leds.dat"
    n, radius = cc.uniform_led_file(
        setup.camera_file,
        leds,
        setup.leds_fraction if fraction is None else fraction,
        positions_cm,
    )
    pst = work / f"{tag}.pst"
    common.command(
        [
            "obdeect", "sources", "run", "led",
            "--camera-file", leds,
            "--mirror-class", "1",
            "--use", " ".join(str(i) for i in (range(n) if use is None else use)),
            "--require", "0",
            "--observation-level", setup.altitude_m,
            "--seed", setup.seed,
            "--atmosphere-id", "-1",
            "--events", events,
            "--spectrum", f"fixed:wavelength_nm={wavelength:g}",
            "--pulse", "gauss:sigma_ns=0.5,mean_ns=30",
            "--photons", photons,
            "--camera-radius", f"{radius:.4f}",
            *(extra or []),
            "-o", pst,
        ],
        work / f"{tag}-led.log",
    )  # fmt: skip
    return pst


def remove_pair(pst: Path, chain: dict, work: Path, tag: str) -> None:
    """Delete the large files of one run_pair run (kept with KEEP_INTERMEDIATE=1)."""
    cs.remove_inputs(
        pst, chain["native"], chain["simtel"], work / f"{tag}-sim" / "sim.hdata"
    )


def compare_samples(
    native, reference, prefix: str, seed: int, unit: str = "", other: str = "reference"
) -> dict:
    """Anderson-Darling p-value and effect sizes of two per-pixel samples.

    Mean difference (native - reference) with its standard error, and RMS ratio - 1 with a
    bootstrap standard error (200 resamples of the pixels, generator seed ``seed``).
    """
    rng = np.random.default_rng(seed)
    ratios = [
        rng.choice(native, native.size).std()
        / rng.choice(reference, reference.size).std()
        for _ in range(200)
    ]
    se = np.hypot(
        native.std() / np.sqrt(native.size),
        reference.std() / np.sqrt(reference.size),
    )
    return {
        f"{prefix}_ad_p": gates.distribution_pvalue(native, reference)["pvalue"],
        f"{prefix}_mean_diff{unit}": float(native.mean() - reference.mean()),
        f"{prefix}_mean_diff{unit}_se": float(se),
        f"{prefix}_rms_rel": float(native.std() / reference.std() - 1.0),
        f"{prefix}_rms_rel_se": float(np.std(ratios, ddof=1)),
        f"{prefix}_rms_native{unit}": float(native.std()),
        f"{prefix}_rms_{other}{unit}": float(reference.std()),
    }


def case_setup(args, case: str, **extra) -> tuple:
    """(setup, case directory, work directory, details) of a camera test from its arguments."""
    setup = cc.setup_from_args(args)
    root = Path.cwd().resolve()
    work = root / "work"
    work.mkdir(parents=True, exist_ok=True)
    return setup, root, work, cc.collect_details(setup, {"case": case, **extra})


def write_case(metrics: dict, details: dict, root: Path) -> None:
    """Write the results; numpy scalars in the details become floats."""
    common.write_results(metrics, json.loads(json.dumps(details, default=float)), root)


def mode_parser(description: str, modes):
    """Camera parser with --mode and --inject (injected error on the native side)."""
    parser = cc.base_parser(description)
    parser.add_argument("--mode", choices=tuple(modes), required=True)
    parser.add_argument("--inject", action="store_true", help="injected native error")
    return parser


def run_mode(args, modes: dict) -> int:
    """Run modes[args.mode](setup, args, work, details) and write its metrics."""
    setup, root, work, details = case_setup(args, args.mode, injected=args.inject)
    write_case(modes[args.mode](setup, args, work, details), details, root)
    return 0
