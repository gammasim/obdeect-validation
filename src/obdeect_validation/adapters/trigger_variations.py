"""Run-level trigger variations of a NectarCAM-type camera: model sigmas (plan NC-TRG-06, record-only).

NC-TRG-06 compares the per-pixel threshold and output-amplitude spread of run-level realisations
(20 runs) with the model sigma. obdeect realises these per pixel (realize.hpp: Trigger
pixel_threshold_offset, pixel_output_amplitude), but neither the realised arrays nor a per-pixel value
is written to the camera-run output or exposed to Python (_core.pyi). The realised distributions are
therefore not measured. This adapter records the model sigmas that the realisation draws from, so the
record is complete; the G-DIST comparison is NOT IMPLEMENTED.

Metrics (record-only): variation_threshold_sigma_mv, variation_output_var_percent,
variation_threshold_sigma_relative (sigma / threshold), obdeect_realised_visible (0).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common
from obdeect_validation.adapters import trigger_topology as topo


def variation_metrics(model: dict) -> dict:
    v = model["variations"]
    threshold = float(model["trigger"]["threshold"])
    sigma = float(v["discriminator_threshold_sigma"])
    return {
        "variation_threshold_sigma_mv": sigma,
        "variation_output_var_percent": float(v["discriminator_output_var_percent"]),
        "variation_threshold_sigma_relative": sigma / threshold
        if threshold
        else float("nan"),
        "obdeect_realised_visible": 0,
    }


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
    export = cc.export_model(setup, root / f"{args.telescope}-variations-model.json")
    model = json.loads(Path(export["path"]).read_text(encoding="utf-8"))
    metrics = variation_metrics(model)
    details = {
        "reference_class": "analytic (model parameters)",
        "model_sha256": export["sha256"],
        "not_implemented": "G-DIST of per-pixel threshold and output amplitude over 20 run-level realisations: "
        "obdeect does not expose the realised per-pixel values",
    }
    common.write_results(metrics, details, root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
