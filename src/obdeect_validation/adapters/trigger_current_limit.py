"""Pixel DC-current limit: analytic disabled set of a star in one pixel (plan LST-TRG-05, FC-TRG-07).

A star adds k times the night-sky rate to one pixel (k = 1, 10, 100). The analytic anode current of a
pixel (uA) is

    I = rate x 1e9 x gain_scale x pm_gain x e x 1e6 x spe_norm,

with rate = nsb_rate x collection_efficiency x qe_scale in GHz (the same rule as obdeect realize.hpp,
where the disabled flag is set when I >= limit_ua or the pixel is off). The disabled set is the star
pixel if its current reaches the limit (no other pixel is affected because only the star pixel is
brighter).

Metrics: current_star_x<k>_uA (analytic current of the star pixel), current_limit_ua,
disabled_star_x<k> (1 when the star pixel is disabled analytically), disabled_others_x<k> (other
pixels disabled analytically, expected 0).

The obdeect side is not compared: obdeect writes neither the realized pixel_trigger_disabled flags
nor a current in the camera run output, and the Python API does not expose them. Therefore the
G-EXACT comparison of the disabled sets (plan) is NOT IMPLEMENTED; the analytic values are recorded
(record-only) with that reason in details.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common
from obdeect_validation.adapters import trigger_topology as topo

STAR_LEVELS = (1, 10, 100)


def pixel_currents(model: dict, rate_scale=None) -> np.ndarray:
    """Analytic anode current (uA) of every pixel; rate_scale per pixel multiplies the NSB rate."""
    pc = model["electronics"]["pixel_current"]
    per_unit = 1e9 * pc["pm_gain"] * pc["elementary_charge_c"] * 1e6 * pc["spe_norm"]
    pix = model["pixels"]
    rate = (
        np.asarray(pix["nsb_rate"], dtype=float)
        * model["detection"]["collection_efficiency"]
    )
    rate = rate * np.asarray(pix["qe_scale"], dtype=float)
    if rate_scale is not None:
        rate = rate * rate_scale
    return rate * np.asarray(pix["gain_scale"], dtype=float) * per_unit


def star_pixel(model: dict) -> int:
    """Enabled pixel with the median nonzero NSB rate (a typical pixel, not the edge)."""
    pix = model["pixels"]
    enabled = np.asarray(pix["enabled"], dtype=int) == 1
    rate = np.asarray(pix["nsb_rate"], dtype=float)
    candidates = np.nonzero(enabled & (rate > 0))[0]
    if candidates.size == 0:
        raise RuntimeError("no enabled pixel with nonzero NSB rate")
    order = candidates[np.argsort(rate[candidates])]
    return int(order[order.size // 2])


def analytic_disabled(model: dict, pixel: int, k: float) -> dict:
    """Disabled set for a star of k x NSB added to one pixel (the pixel carries (1 + k) x NSB)."""
    pc = model["electronics"]["pixel_current"]
    scale = np.ones(len(model["pixels"]["nsb_rate"]))
    scale[pixel] = 1.0 + k
    current = pixel_currents(model, scale)
    limit = float(pc["limit_ua"])
    enabled = np.asarray(model["pixels"]["enabled"], dtype=int) == 1
    disabled = np.nonzero((current >= limit) | ~enabled)[0]
    return {
        "star_current_ua": float(current[pixel]),
        "limit_ua": limit,
        "disabled": [int(p) for p in disabled],
        "current_disabled": [int(p) for p in np.nonzero(current >= limit)[0]],
    }


def analyse(model: dict) -> tuple[dict, dict]:
    pixel = star_pixel(model)
    metrics, rows = {}, []
    for k in STAR_LEVELS:
        result = analytic_disabled(model, pixel, k)
        star_disabled = pixel in result["disabled"]
        others = [p for p in result["current_disabled"] if p != pixel]
        metrics[f"current_star_x{k}_uA"] = result["star_current_ua"]
        metrics[f"disabled_star_x{k}"] = int(star_disabled)
        metrics[f"disabled_others_x{k}"] = len(others)
        rows.append({"star_multiplier": k, **result, "star_pixel": pixel})
    metrics["current_limit_ua"] = float(
        model["electronics"]["pixel_current"]["limit_ua"]
    )
    return metrics, {"star_pixel": pixel, "levels": rows}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--telescope", required=True)
    parser.add_argument("--site", choices=sorted(cc.SITES), required=True)
    parser.add_argument("--model-version", default="8.0.0")
    parser.add_argument("--telescope-config", type=Path, required=True)
    parser.add_argument("--models-root", type=Path, default=None)
    args = parser.parse_args(argv)
    root = Path.cwd()
    setup = topo.export_setup(
        args.telescope,
        args.site,
        args.model_version,
        args.telescope_config,
        args.models_root or common.models_root(),
    )
    export = cc.export_model(setup, root / f"{args.telescope}-current-model.json")
    model = json.loads(Path(export["path"]).read_text(encoding="utf-8"))
    metrics, analysis = analyse(model)
    details = {
        "reference_class": "analytic (DC-current rule, realize.hpp)",
        "obdeect_side": "not compared: realized pixel_trigger_disabled is not in the camera run output nor exposed to Python",
        "model_sha256": export["sha256"],
        "analysis": analysis,
        "record_only_reason": "obdeect disabled set not observable; analytic values recorded",
    }
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
