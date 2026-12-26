"""SITE-GEO-03 (record only): geomagnetic field of model 8.0.0 against the World Magnetic Model.

The field is an input of CORSIKA, not of obdeect. For each site the adapter reads geomag_horizontal,
geomag_vertical and geomag_rotation as pinned by the 8.0.0 production and finds the WMM epoch with
the closest horizontal and vertical field (fixtures/geomag-wmm-reference.csv: WMM2020 and WMM2025
yearly values from GeographicLib, interpolated linearly; provenance in the file header). The
declination at that epoch is compared with geomag_rotation. The MAGNET line of the fixture CORSIKA
input cards is recorded too.
"""

from __future__ import annotations

import csv
import itertools
import json

import numpy as np

from obdeect_validation.adapters import common

REFERENCE = common.VALIDATION / "fixtures/geomag-wmm-reference.csv"
CARDS = common.VALIDATION / "fixtures/corsika"
MODEL_VERSION = "8.0.0"


def production_value(models, site: str, parameter: str) -> float:
    """Value of a site parameter in the version that the production pins."""
    production = json.loads(
        (models / "productions" / MODEL_VERSION / f"{site}.json").read_text()
    )
    version = production["parameters"][site][parameter]
    path = (
        models / "model_parameters" / site / parameter / f"{parameter}-{version}.json"
    )
    return float(json.loads(path.read_text())["value"])


def best_epoch(rows: list, horizontal: float, vertical: float) -> dict:
    """Epoch, field and distance [uT] of the closest point of the linear segments of rows."""
    best = None
    for low, high in itertools.pairwise(rows):
        for fraction in np.linspace(0.0, 1.0, 1001):
            value = {
                k: (1 - fraction) * low[k] + fraction * high[k]
                for k in ("epoch", "H_uT", "V_uT", "D_deg")
            }
            distance = float(
                np.hypot(value["H_uT"] - horizontal, value["V_uT"] - vertical)
            )
            if best is None or distance < best["distance_uT"]:
                best = {**value, "distance_uT": distance}
    return best


def analyse(root):
    models = common.models_root()
    lines = [x for x in REFERENCE.read_text().splitlines() if not x.startswith("#")]
    rows = [
        {k: (v if k in ("model", "site") else float(v)) for k, v in row.items()}
        for row in csv.DictReader(lines)
    ]
    metrics, details = {}, {"reference": REFERENCE.name, "model_version": MODEL_VERSION}
    for site, name in (("OBS-North", "North"), ("OBS-South", "South")):
        prefix = name.lower()
        h = production_value(models, site, "geomag_horizontal")
        v = production_value(models, site, "geomag_vertical")
        rotation = production_value(models, site, "geomag_rotation")
        details[site] = {"H_uT": h, "V_uT": v, "rotation_deg": rotation}
        for wmm in ("wmm2020", "wmm2025"):
            found = best_epoch(
                [r for r in rows if r["model"] == wmm and r["site"] == name], h, v
            )
            details[site][wmm] = found
            metrics[f"{prefix}_{wmm}_epoch"] = found["epoch"]
            metrics[f"{prefix}_{wmm}_field_difference_uT"] = found["distance_uT"]
            metrics[f"{prefix}_{wmm}_declination_difference_deg"] = (
                rotation - found["D_deg"]
            )
    details["corsika_card_magnet"] = sorted(
        {
            line.strip()
            for card in CARDS.glob("*.card")
            for line in card.read_text().splitlines()
            if line.startswith("MAGNET")
        }
    )
    return metrics, details


if __name__ == "__main__":
    common.results_main(analyse, "SITE-GEO-03: geomagnetic field vs WMM (record only)")
