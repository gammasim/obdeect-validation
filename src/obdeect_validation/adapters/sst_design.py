"""SST import and design checks against the model parameters and the camera design.

Checks (``--check``):
  obscurers         SST-IMP-03: compiled baffle, secondary shadow and camera body vs the model
                    parameters (values of the plan text that differ from the model are recorded)
  fov               SST-IMP-05: edge radius, diameter and fully covered field of view
  trigger-design    SST-TRG-01: trigger groups of the camera file and of the obdeect model, and
                    their shape: two neighbouring patches of 2 x 2 pixels, both needed
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common
from obdeect_validation.adapters import import_checks as ic

TELESCOPE = "SSTS-01"
#: Reference values of validation plan sst.md SST-IMP-05.
EDGE_RADIUS_CM = 16.636
FOV_DIAMETER_DEG = 8.842
FULLY_COVERED_DEG = 7.845
#: Values of the plan text (SST-IMP-03) [cm]; recorded next to the model values.
PLAN_TEXT_CM = {
    "camera_body": 56.0,
    "camera_depth": 43.0,
    "baffle_z1": 303.1,
    "baffle_z2": 281.9,
}


def _values_cm(records: dict, name: str) -> list[float]:
    value = records[name]["value"]
    return [float(v) for v in (value if isinstance(value, list) else [value])]


def secondary_rim_z_cm(coefficients_cm, diameter_cm: float) -> float:
    """Height of the secondary at the shadow diameter [cm]: z = a_0 - sum_{i>0} a_i r^(2i).

    The sign: sim_telarray secondary coefficients are given for the reversed surface (SST-IMP-01).
    """
    radius = 0.5 * diameter_cm
    return float(
        coefficients_cm[0]
        - sum(c * radius ** (2 * i) for i, c in enumerate(coefficients_cm) if i)
    )


def expected_obscurers(records: dict) -> dict[str, dict]:
    """Obscurer lengths [m] that follow from the model parameters (independent of the importer)."""
    body = _values_cm(records, "camera_body_diameter")[0] / 100.0
    depth = _values_cm(records, "camera_depth")[0] / 100.0
    front = _values_cm(records, "focal_surface_parameters")[0] / 100.0
    shadow = _values_cm(records, "secondary_mirror_shadow_diameter")[0]
    z1, z2, radius, thickness = (
        v / 100.0 for v in _values_cm(records, "secondary_mirror_baffle")[:4]
    )
    rim = (
        secondary_rim_z_cm(_values_cm(records, "secondary_mirror_parameters"), shadow)
        / 100.0
    )
    return {
        "secondary-shadow": {"diameter": shadow / 100.0, "z": rim},
        "camera-back": {"diameter": body, "z": front - depth},
        "camera-side-wall": {
            "radius": body / 2.0,
            "z_start": front - depth,
            "z_end": front,
        },
        "secondary-baffle": {
            "z_start": z1,
            "z_end": z2,
            "radius": radius,
            "thickness": thickness,
        },
    }


def compiled_values(obscurer: dict) -> dict:
    if obscurer["shape"] == "plate":
        return {"diameter": obscurer["diameter_m"], "z": obscurer["centre_m"][2]}
    values = {"z_start": obscurer["start_m"][2], "z_end": obscurer["end_m"][2]}
    values["radius"] = obscurer["start_radius_m"]
    if obscurer["name"] == "secondary-baffle":
        values["thickness"] = obscurer["thickness_m"]
    return values


def _obscurers(args, root: Path):
    records = ic.load_telescope(TELESCOPE, root)["records"]
    document = ic.compile_document(TELESCOPE, root)
    compiled = {o["name"]: o for o in document["optics"]["obscurers"]}
    expected = expected_obscurers(records)
    errors = {}
    for name, values in expected.items():
        if name not in compiled:
            continue
        got = compiled_values(compiled[name])
        for key, value in values.items():
            errors[f"{name}.{key}"] = 100.0 * (got[key] * args.inject_scale - value)
    shape_code = int(_values_cm(records, "camera_body_shape")[0])
    body_shape = compiled.get("camera-back", {}).get("aperture")
    metrics = {
        "obscurers_missing": len(set(expected) - set(compiled)),
        "obscurers_unexpected": len(set(compiled) - set(expected)),
        "camera_body_shape_mismatch": int(
            body_shape != {0: "circle", 2: "square"}.get(shape_code)
        ),
        "max_length_error_cm": max(abs(v) for v in errors.values()),
        "camera_body_cm": _values_cm(records, "camera_body_diameter")[0],
        "camera_depth_cm": _values_cm(records, "camera_depth")[0],
        "baffle_z1_cm": _values_cm(records, "secondary_mirror_baffle")[0],
        "baffle_z2_cm": _values_cm(records, "secondary_mirror_baffle")[1],
        "shadow_offset_cm": _values_cm(records, "secondary_mirror_shadow_offset")[0],
    }
    details = {
        "reference_class": "analytic (model parameters)",
        "length_errors_cm": errors,
        "compiled": document["optics"]["obscurers"],
        "plan_text_cm": PLAN_TEXT_CM,
        "note": "the gate is against the 8.0.0 model; its values differ from the plan text "
        "(camera body 57 vs 56 cm, depth 50 vs 43 cm, baffle 294.8/273.6 vs 303.1/281.9 cm, "
        "shadow offset 0 = at the secondary rim vs 23 cm above the focal plane)",
    }
    return metrics, details


def fully_covered_radius(xy, module, pixel_size: float) -> float:
    """Radius of the largest circle about the centre inside the module outlines.

    The outline of a module is the box of its pixel outlines. Modules sit on a regular grid; an
    empty grid slot is a hole that reaches to the outlines of the neighbouring modules, and so is
    everything beyond the outermost outline along the axes. Narrow gaps between two modules are
    not counted as uncovered.
    """
    xy, module = np.asarray(xy, float), np.asarray(module)
    centres = np.array([xy[module == m].mean(axis=0) for m in np.unique(module)])
    half = 0.5 * (
        max(np.ptp(xy[module == m], axis=0).max() for m in np.unique(module))
        + pixel_size
    )
    axes, pitch = [], []
    for k in (0, 1):
        values = np.sort(centres[:, k])
        groups = np.split(values, np.flatnonzero(np.diff(values) > half) + 1)
        axes.append(np.array([g.mean() for g in groups]))
        pitch.append(float(np.median(np.diff(axes[k]))))
    radius = min(np.abs(xy[:, k]).max() + 0.5 * pixel_size for k in (0, 1))
    for x in axes[0]:
        for y in axes[1]:
            occupied = np.any(
                (np.abs(centres[:, 0] - x) < 0.5 * pitch[0])
                & (np.abs(centres[:, 1] - y) < 0.5 * pitch[1])
            )
            if not occupied:
                nearest = np.maximum(np.abs([x, y]) - (np.array(pitch) - half), 0.0)
                radius = min(radius, float(np.hypot(*nearest)))
    return float(radius)


def _fov(args, root: Path):
    checked, _ = ic.check_fov(TELESCOPE, root)
    f_eff = checked["effective_focal_length_cm"]
    model = ic._export_camera(TELESCOPE, root)["model"]
    pixels = model["pixels"]
    covered = fully_covered_radius(
        100.0 * np.column_stack([pixels["x"], pixels["y"]]),
        pixels["module"],
        100.0 * model["pixel_size"],
    )

    def angle(radius_cm: float) -> float:
        return 2.0 * math.degrees(math.atan(radius_cm / f_eff))

    edge = checked["edge_radius_obdeect_cm"] * args.inject_scale
    metrics = {
        "edge_radius_cm": edge,
        "edge_radius_angle_error_deg": angle(edge) - angle(EDGE_RADIUS_CM),
        "fov_diameter_deg": checked["fov_obdeect_deg"] * args.inject_scale,
        "fov_diameter_error_deg": checked["fov_obdeect_deg"] * args.inject_scale
        - FOV_DIAMETER_DEG,
        "fully_covered_radius_cm": covered,
        "fully_covered_deg": angle(covered),
        "fully_covered_error_deg": angle(covered) - FULLY_COVERED_DEG,
    }
    details = {
        "reference_class": "analytic (sst.md SST-IMP-05 values)",
        "f_eff_cm": f_eff,
        "definition": "edge radius and diameter: simtools edge-pixel rule on the obdeect camera "
        "model; fully covered: 2 atan(r / f_eff), r the largest circle inside the module outlines "
        "in the projected x-y plane",
    }
    return metrics, details


def _neighbouring_patches(a: np.ndarray, b: np.ndarray, pitch: float) -> bool:
    """Two 2 x 2 patches that touch (share an edge or a corner), module gaps allowed."""
    gap = np.abs(a.mean(axis=0) - b.mean(axis=0))
    return bool(np.all(gap <= 2.0 * pitch + 0.5 * pitch) and np.any(gap > 0.5 * pitch))


def _is_square_patch(xy: np.ndarray, pitch: float) -> bool:
    if len(xy) != 4:
        return False
    spread = np.ptp(xy, axis=0)
    return bool(np.all(spread > 0.5 * pitch) and np.all(spread < 1.5 * pitch))


def design_mismatches(groups: list[dict], positions: dict, pitch: float) -> dict:
    """Groups that are not two neighbouring 2 x 2 patches with both needed."""
    wrong_patch = wrong_size = apart = 0
    for group in groups:
        members = group["members"]
        patches = [
            np.array([positions[p] for p in sorted({m["pixel"], *m["presum"]})])
            for m in members
        ]
        wrong_size += int(len(members) != 2 or int(group["multiplicity"]) != 2)
        wrong_patch += sum(not _is_square_patch(p, pitch) for p in patches)
        apart += int(len(patches) == 2 and not _neighbouring_patches(*patches, pitch))
    return {
        "design_group_size_mismatches": wrong_size,
        "design_patch_shape_mismatches": wrong_patch,
        "design_non_neighbour_groups": apart,
    }


def _trigger_design(args, root: Path):
    from obdeect_validation.adapters import camera_common as cc
    from obdeect_validation.adapters import trigger_topology as tt

    telescope_config = args.config.parent / f"CTAO-{TELESCOPE}.cfg"
    setup = tt.export_setup(
        TELESCOPE, "South", ic.MODEL_VERSION, telescope_config, common.models_root()
    )
    camera_file = tt.camera_file_of(telescope_config)
    text = camera_file.read_text(encoding="utf-8")
    config = tt.parse_camera_triggers(text, tt.default_multiplicity(telescope_config))
    export = cc.export_model(setup, root / "trigger-model.json")
    obdeect = tt.obdeect_groups(
        json.loads(Path(export["path"]).read_text(encoding="utf-8"))
    )
    positions = {
        int(f[1]): (float(f[3]), float(f[4]))
        for f in (line.split() for line in text.splitlines())
        if f and f[0] == "Pixel"
    }
    xy = np.array(list(positions.values()))
    distance = np.linalg.norm(xy[:, None] - xy[None], axis=2)
    np.fill_diagonal(distance, np.inf)
    pitch = float(np.median(distance.min(axis=1)))
    if args.null_reference:
        obdeect = config
    if args.inject_drop_group:
        obdeect = {**obdeect, "groups": obdeect["groups"][1:]}
    metrics = tt.compare(config, obdeect)
    metrics.update(design_mismatches(obdeect["groups"], positions, pitch))
    example = obdeect["groups"][0]
    details = {
        "reference_class": "sim_telarray camera definition and camera design (sst.md)",
        "mapping": "design L1 patch (analog sum of 4 neighbouring pixels) = super pixel: one "
        "pixel of the MajorityTrigger item plus its 3 presum pixels; design L2 (2 neighbouring "
        "patches within 8 ns) = one MajorityTrigger group of 2 items with multiplicity "
        "trigger_pixels = 2, the first item required",
        "pixel_pitch_cm": pitch,
        "example_group": example,
        "groups": len(obdeect["groups"]),
    }
    return metrics, details


CHECKS = {"obscurers": _obscurers, "fov": _fov, "trigger-design": _trigger_design}


def _arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--check", required=True, choices=sorted(CHECKS))
    parser.add_argument(
        "--config", type=Path, help="CTAO.cfg of SSTS-01 (trigger-design)"
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="injected error on obdeect lengths",
    )
    parser.add_argument(
        "--null-reference",
        action="store_true",
        help="camera-file groups with themselves",
    )
    parser.add_argument(
        "--inject-drop-group", action="store_true", help="first obdeect group removed"
    )


def _analyse(root: Path, args):
    return CHECKS[args.check](args, root.resolve())


def main(argv=None) -> None:
    common.results_main(
        _analyse, __doc__.splitlines()[0], add_arguments=_arguments, argv=argv
    )


if __name__ == "__main__":
    main()
