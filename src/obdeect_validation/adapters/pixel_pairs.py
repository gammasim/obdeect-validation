"""One photon stream through the native camera and sim_telarray camera-only mode, with model edits.

Used by the pixel-level and group-level camera tests. The native model is the simtools export,
optionally edited (JSON keys of obdeect.camera.model); sim_telarray takes matching ``-C`` settings.
The candidate model of the injection variants is edited on the obdeect side only.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np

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


def simtel(
    setup,
    iact: Path,
    out_dir: Path,
    nsb_scale: float,
    seed: int,
    forced: bool,
    extra: list | None = None,
) -> Path:
    """sim_telarray camera-only run with additional ``-C key=value`` settings."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for stale in (out_dir / "sim.simtel", out_dir / "sim.hdata"):
        stale.unlink(missing_ok=True)
    argv = cc.simtel_argv(
        setup, iact, out_dir, nsb_scale, seed=seed, forced_trigger=forced
    )
    for setting in extra or []:
        argv[-1:-1] = ["-C", setting]
    common.command(argv, out_dir / "sim_telarray.log", cwd=out_dir)
    output = out_dir / "sim.simtel"
    log_text = (out_dir / "sim_telarray.log").read_text(errors="replace")
    if not output.is_file():
        raise RuntimeError(f"no sim_telarray output: {out_dir / 'sim_telarray.log'}")
    dropped = common.simtel_dropped_input(log_text)
    if dropped or cs.SIMTEL_PHOTOELECTRON_LIMIT in log_text:
        raise RuntimeError(
            f"sim_telarray dropped input: {out_dir / 'sim_telarray.log'}"
        )
    return output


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
    output = simtel(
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
        second = simtel(
            setup,
            iact,
            work / f"{tag}-sim-null",
            nsb_scale,
            seed + cc.NULL_SEED_OFFSET,
            forced,
            sim_extra,
        )
        native = cc.simtel_as_native(
            native,
            second,
            second.parent / "sim_telarray.log",
            setup.telescope_id,
            work / f"{tag}-null-as-native.npz",
        )
    cs.remove_inputs(iact)
    return {"native": native, "simtel": output, "simtel_log": log}
