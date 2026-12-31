"""SITE-GEO-01: telescope positions from the model to the ground frame of the stream.

sim_telarray array configurations written by simtools hold no telescope positions: the positions
reach obdeect, sim_telarray and the array trigger through the CORSIKA TELESCOPE list that simtools
writes from array_element_position_ground, the IACT file and the stream run header. Checks:

1. simtools' TELESCOPE list (get_corsika_telescope_list, telescopes of all 8.0.0 array layouts, both sites)
   against the model ground positions (G-EXACT, cm);
2. the TELESCOPE lines of the North array input card against that list (G-EXACT, cm);
3. the stream telescope positions of ``obdeect stream from-corsika`` for that input against the
   card (G-EXACT in float32);
4. UTM -> array frame: array_element_position_utm relative to the site reference point, rotated by
   the meridian convergence and divided by the grid scale (pyproj). The constant offset between the
   two frames is removed per site; the largest horizontal residual is recorded. Altitude: ground z
   minus UTM altitude is one constant per site and telescope type (gated to 1 cm).
"""

from __future__ import annotations

import json
import os
from types import SimpleNamespace

import numpy as np

from obdeect_validation.adapters import common, site_geometry
from obdeect_validation.adapters import obdeect_cli as cli

CARD = common.VALIDATION / "fixtures/corsika/gamma-20deg-100-3000GeV-array-north.card"
SHOWERS = (
    common.VALIDATION / "inputs/gamma-20deg-100-3000GeV-array-north-100showers.iact"
)
MODEL_VERSION = "8.0.0"


def simtools_positions(site: str, elements: list[str]) -> dict[str, np.ndarray]:
    """Positions [cm] of the TELESCOPE lines simtools writes for the CORSIKA input."""
    from simtools.corsika.corsika_config import CorsikaConfig
    from simtools.model.array_model import ArrayModel

    # simtools reads the models from the directory that holds simulation-models/
    os.environ.setdefault(
        "SIMTOOLS_SIMULATION_MODELS_PATH", str(common.models_root().parent)
    )

    array = ArrayModel(
        model_version=MODEL_VERSION,
        site=site.split("-")[1],
        array_elements=elements,
        label="site-geo-01",
    )
    text = CorsikaConfig.get_corsika_telescope_list(SimpleNamespace(array_model=array))
    out = {}
    for line in text.splitlines():
        fields = line.split()
        out[fields[-1]] = np.array([float(v) for v in fields[1:4]])
    return out


def all_elements(models, site: str) -> list[str]:
    """Every telescope of any layout of the site's array_layouts that has a ground position."""
    path = (
        models
        / "model_parameters"
        / site
        / "array_layouts"
        / site_geometry.SITE_ELEMENTS_LAYOUT[site]
    )
    names = {
        e
        for entry in json.loads(path.read_text(encoding="utf-8"))["value"]
        for e in entry["elements"]
    }
    return sorted(
        e
        for e in names
        if e[:3] in ("LST", "MST", "SST")
        and (models / "model_parameters" / e / "array_element_position_ground").is_dir()
    )


def card_positions(path=CARD) -> np.ndarray:
    """(x, y, z) [cm] of the TELESCOPE lines of a CORSIKA input card."""
    return np.array(
        [
            [float(v) for v in line.split()[1:4]]
            for line in path.read_text(encoding="utf-8").splitlines()
            if line.startswith("TELESCOPE")
        ]
    )


def stream_positions(root) -> np.ndarray:
    """Telescope positions [m] of the run header of the converted stream."""
    from obdeect.stream import Reader

    stream = root / "array.pst"
    common.command(
        cli.from_corsika(SHOWERS), root / "from-corsika.log", stdout_file=stream
    )
    for record in Reader(str(stream)):
        if record["type"] == "run":
            run = record.get("metadata", record)
            out = np.column_stack(
                [run[f"telescope_{axis}_m"] for axis in ("x", "y", "z")]
            )
            stream.unlink()
            return np.asarray(out, dtype=np.float64)
    raise ValueError("no run record in the converted stream")


def frame_residuals(models, site: str, elements: list[str]):
    """(largest horizontal residual [m], largest spread of z - altitude [m]) of UTM vs ground."""
    from pyproj import Proj

    def value(name):
        return float(site_geometry.parameter_value(models, site, name))

    factors = Proj(f"epsg:{int(value('epsg_code'))}").get_factors(
        value("reference_point_longitude"), value("reference_point_latitude")
    )
    angle = np.radians(factors.meridian_convergence)
    utm = np.array([site_geometry.element_utm(models, e) for e in elements])
    ground = np.array(
        [
            site_geometry.parameter_value(models, e, "array_element_position_ground")
            for e in elements
        ],
        dtype=float,
    )
    east = utm[:, 0] - value("reference_point_utm_east")
    north = utm[:, 1] - value("reference_point_utm_north")
    x = (north * np.cos(angle) - east * np.sin(angle)) / factors.meridional_scale
    y = -(east * np.cos(angle) + north * np.sin(angle)) / factors.meridional_scale
    residual = ground[:, :2] - np.column_stack([x, y])
    residual -= residual.mean(axis=0)
    offset = ground[:, 2] - utm[:, 2]
    spread = 0.0
    for kind in {e[:3] for e in elements}:
        values = offset[[e.startswith(kind) for e in elements]]
        spread = max(spread, float(np.ptp(values)))
    return float(np.max(np.hypot(*residual.T))), spread


def analyse(root):
    models = common.models_root()
    metrics, details = {}, {"model_version": MODEL_VERSION, "card": CARD.name}
    for site, prefix in (("OBS-North", "north"), ("OBS-South", "south")):
        elements = all_elements(models, site)
        written = simtools_positions(site, elements)
        model = {
            e: 100.0
            * np.array(
                site_geometry.parameter_value(
                    models, e, "array_element_position_ground"
                ),
                dtype=float,
            )
            for e in elements
        }
        metrics[f"{prefix}_telescopes"] = len(written)
        metrics[f"{prefix}_missing_telescopes"] = len(set(elements) - set(written))
        metrics[f"{prefix}_simtools_vs_model_max_cm"] = float(
            max(np.max(np.abs(written[e] - model[e])) for e in written)
        )
        horizontal, altitude = frame_residuals(models, site, elements)
        metrics[f"{prefix}_utm_horizontal_residual_max_m"] = horizontal
        metrics[f"{prefix}_altitude_offset_spread_m"] = altitude
        details[site] = {"elements": elements}
        if site == "OBS-North":
            card = card_positions()
            names = []
            difference = 0.0
            for row in card:
                name = min(written, key=lambda e: np.linalg.norm(written[e] - row))
                names.append(name)
                difference = max(difference, float(np.max(np.abs(written[name] - row))))
            metrics["card_vs_simtools_max_cm"] = difference
            stream = stream_positions(root)
            metrics["stream_telescope_count_delta"] = len(stream) - len(card)
            metrics["stream_vs_card_max_m"] = float(
                np.max(
                    np.abs(
                        stream.astype(np.float32) - (card / 100.0).astype(np.float32)
                    )
                )
            )
            details["card_telescopes"] = names
    return metrics, details


if __name__ == "__main__":
    common.results_main(analyse, "SITE-GEO-01: telescope positions, model to stream")
