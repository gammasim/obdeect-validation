"""CAL-LAS-02: upward laser at the Raman lidar RLDN-01 position, single scattering into LSTN-01.

The geometry of the upward-lidar case (upward_lidar.py) with real positions: the laser at the
RLDN-01 position of the CTAO layout document (UTM 28R; the model has no lidar element) and the
telescope at the model position of LSTN-01 (array_element_position_utm). Reference: the numerical
lidar equation of upward_lidar.py. Transmission: the model's North table 2.0.0; scattering:
the synthetic fixture of upward_lidar.py.

Metrics: the upward_lidar metrics for a vertical laser and one tilted by 20 deg, and
geometry_position_error_m, the largest difference between the telescope and emission positions
stored in the photon stream and the positions derived from the two UTM coordinates (G-EXACT in
the stream's float32).
"""

from __future__ import annotations

import math

import numpy as np

from obdeect_validation.adapters import common, site_atmosphere, site_geometry
from obdeect_validation.adapters import upward_common as uc
from obdeect_validation.adapters import upward_lidar as uw

# Layout document (CTA-SPE-PSC-000000-0001), validation plan CAL-LAS-02: easting, northing, altitude.
RLDN_01_UTM_M = (217381.0, 3185155.0, 2158.5)
TELESCOPE = "LSTN-01"


def geometry(models):
    """Telescope relative to the lidar: (east, north, up) [m] and horizontal distance."""
    east, north, alt = site_geometry.element_utm(models, TELESCOPE)
    delta = np.array([east, north, alt]) - np.array(RLDN_01_UTM_M)
    return delta, math.hypot(delta[0], delta[1])


def analyse(root, n_primaries=None):
    models = common.models_root()
    delta, distance = geometry(models)
    # Real North transmission table (model): its level H2 is the observation level. x is along the
    # baseline from the laser to the telescope; heights are relative to the observation level.
    table = site_atmosphere.read_ecsv_table(
        models
        / "model_parameters/OBS-North/atmospheric_transmission/atmospheric_transmission-2.0.0.ecsv"
    )
    keep = table["wavelength_nm"] < 1000.0
    table = {
        **table,
        "wavelength_nm": table["wavelength_nm"][keep],
        "tau": table["tau"][keep],
    }
    uw.TRANSMISSION = site_atmosphere.write_dat(table, root / "north-transmission.dat")
    uw.SITE_M = table["h2_m"]
    emit_z = RLDN_01_UTM_M[2] - uw.SITE_M
    uw.TELESCOPE_Z_M = float(delta[2]) + emit_z
    uw.TOP_Z_M = 60000.0 - uw.SITE_M
    edges = tuple(uw.UP_EDGES_NS)
    uw.CONFIGS = (
        uw.Config("rldn-vertical", True, 0.0, distance, emit_z, 4000, edges),
        uw.Config("rldn-20deg", True, 20.0, distance, emit_z, 4000, edges),
    )
    metrics, details = uw.analyse(root, n_override=n_primaries)
    errors = []
    for cfg in uw.CONFIGS:
        stream = uc.read_rows(root / f"{cfg.key}-scattered.pst")
        stored = np.array(cfg.telescope(), dtype=np.float32)
        expected = np.array([distance, 0.0, delta[2] + emit_z], dtype=np.float32)
        errors.append(float(np.max(np.abs(stored - expected))))
        # Emission points of the scattered photons lie on the laser axis through the RLDN-01 position.
        tan = math.tan(math.radians(cfg.tilt_deg))
        axis_x = (stream["z"].astype(np.float64) - cfg.start_z_m) * tan
        offset = np.hypot(stream["x"] - axis_x, stream["y"])
        metrics[f"{cfg.key.replace('-', '_')}_axis_offset_relative"] = float(
            np.max(offset / np.maximum(np.abs(stream["z"]), 1.0))
        )
    metrics["geometry_position_error_m"] = max(errors)
    details["lidar_utm_m"] = list(RLDN_01_UTM_M)
    details["telescope"] = TELESCOPE
    details["telescope_minus_lidar_m"] = delta.tolist()
    details["horizontal_distance_m"] = distance
    details["position_source"] = (
        "CTAO layout document value quoted in the validation plan"
    )
    return metrics, details


if __name__ == "__main__":
    common.results_main(analyse, "CAL-LAS-02: RLDN-01 upward laser into LSTN-01")
