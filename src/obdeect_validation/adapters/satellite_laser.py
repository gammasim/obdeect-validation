"""Synthetic satellite laser geometry and polarization reference (not ATLID data).

Case sources.satellite-laser. A radial, equatorial beam starts 400 km above a spherical
Earth and propagates toward the equator. One receiver is at geodetic (0 deg, 0.05 deg,
1000 m) with a 2 m sphere. The independent checks recover each molecular scattering
point from its local G sphere hit and outgoing direction, then compare its beam axis,
arrival time and polarized-to-averaged Rayleigh weight. The exponential scattering table
is a synthetic example, not an atmospheric observation.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common, physics_constants

EARTH_RADIUS_M = 6_378_137.0
SATELLITE_ALTITUDE_M = 400_000.0
RECEIVER_LATITUDE_DEG = 0.0
RECEIVER_LONGITUDE_DEG = 0.05
RECEIVER_HEIGHT_M = 1_000.0
RECEIVER_RADIUS_M = 2.0
PHOTONS = 128
POINTS_PER_PHOTON = 16
SEED = 20261130
C_M_NS = physics_constants.C_M_PER_NS


def _basis(latitude_deg: float, longitude_deg: float) -> np.ndarray:
    lat, lon = np.deg2rad([latitude_deg, longitude_deg])
    return np.asarray(
        [
            [
                -math.sin(lat) * math.cos(lon),
                math.sin(lon),
                math.cos(lat) * math.cos(lon),
            ],
            [
                -math.sin(lat) * math.sin(lon),
                -math.cos(lon),
                math.cos(lat) * math.sin(lon),
            ],
            [math.cos(lat), 0.0, math.sin(lat)],
        ],
        dtype=np.float64,
    )


def _wgs84_height(position_ecef: np.ndarray) -> np.ndarray:
    """Independent iterative inverse for WGS84 ellipsoidal height, in metres."""
    x, y, z = np.asarray(position_ecef, dtype=np.float64)
    a = 6_378_137.0
    flattening = 1.0 / 298.257223563
    eccentricity2 = flattening * (2.0 - flattening)
    p = np.hypot(x, y)
    latitude = np.arctan2(z, p * (1.0 - eccentricity2))
    for _ in range(6):
        sin_latitude = np.sin(latitude)
        prime_vertical = a / np.sqrt(1.0 - eccentricity2 * sin_latitude**2)
        height = p / np.cos(latitude) - prime_vertical
        latitude = np.arctan2(
            z, p * (1.0 - eccentricity2 * prime_vertical / (prime_vertical + height))
        )
    prime_vertical = a / np.sqrt(1.0 - eccentricity2 * np.sin(latitude) ** 2)
    return p / np.cos(latitude) - prime_vertical


def _receiver_ecef() -> np.ndarray:
    lat = math.radians(RECEIVER_LATITUDE_DEG)
    lon = math.radians(RECEIVER_LONGITUDE_DEG)
    return (EARTH_RADIUS_M + RECEIVER_HEIGHT_M) * np.asarray(
        [
            math.cos(lat) * math.cos(lon),
            math.cos(lat) * math.sin(lon),
            math.sin(lat),
        ]
    )


def _columns(position, direction, emission, receiver, table, *, polarization):
    from obdeect.sources.satellite import SatelliteLaser, iter_satellite_scatter

    source = SatelliteLaser(position, direction, emission, polarization)
    rows = list(
        iter_satellite_scatter(
            source,
            [receiver],
            table,
            earth_radius_m=EARTH_RADIUS_M,
            seed=SEED,
            points_per_photon=POINTS_PER_PHOTON,
        )
    )
    if not rows:
        return {}
    if len(rows) != 1:
        raise AssertionError(f"expected one receiver result, got {len(rows)}")
    telescope_id, columns = rows[0]
    if telescope_id != receiver.telescope_id:
        raise AssertionError(f"receiver id changed: {telescope_id}")
    return columns


def _reference(columns: dict, basis: np.ndarray, receiver_ecef: np.ndarray):
    xyz = np.stack([columns[name] for name in ("x", "y", "z")]).astype(np.float64)
    direction_local = np.stack([columns[name] for name in ("cx", "cy", "cz")]).astype(
        np.float64
    )
    hit = receiver_ecef[:, None] + basis @ xyz
    direction = basis @ direction_local
    position_error = np.abs(np.linalg.norm(xyz, axis=0) - RECEIVER_RADIUS_M)
    direction_error = np.abs(np.linalg.norm(direction, axis=0) - 1.0)

    # The satellite beam is the ECEF x axis. Reverse each outgoing ray from its hit until
    # it intersects that axis; this recovers the scattering point without using obdeect's zem.
    transverse_speed2 = direction[1] ** 2 + direction[2] ** 2
    if np.any(transverse_speed2 <= 1e-20):
        raise AssertionError("outgoing direction is parallel to the incident beam")
    path_out = (hit[1] * direction[1] + hit[2] * direction[2]) / transverse_speed2
    point = hit - path_out[None, :] * direction
    cross_track = np.hypot(point[1], point[2])
    shell_height = point[0] - EARTH_RADIUS_M
    path_in = (EARTH_RADIUS_M + SATELLITE_ALTITUDE_M) - point[0]
    expected_time = (path_in + path_out) / C_M_NS
    time_error = np.abs(columns["t"].astype(np.float64) - expected_time)

    # q points from the recovered scattering point to the G hit. Polarization is ECEF +y.
    q = (hit - point) / np.linalg.norm(hit - point, axis=0)[None, :]
    incident = np.asarray([-1.0, 0.0, 0.0])[:, None]
    mu = np.sum(incident * q, axis=0)
    e_dot_q = q[1]
    expected_ratio = 2.0 * (1.0 - e_dot_q**2) / (1.0 + mu**2)
    return {
        "position_error": position_error,
        "direction_error": direction_error,
        "cross_track": cross_track,
        "shell_height": shell_height,
        "wgs84_height": _wgs84_height(point),
        "time_error": time_error,
        "expected_phase_ratio": expected_ratio,
        "path_out": path_out,
    }


def analyse(root: Path):
    from obdeect.propagation.scattering import ScatteringTable
    from obdeect.sources.satellite import SatelliteReceiver

    table_path = common.VALIDATION / "fixtures" / "scattering_exponential.dat"
    table = ScatteringTable(str(table_path))
    emission = {
        "photons": PHOTONS,
        "angular": {"kind": "cone", "angle_deg": 0.0},
        "spectrum": {"kind": "fixed", "wavelength_nm": 355},
    }
    position = (EARTH_RADIUS_M + SATELLITE_ALTITUDE_M, 0.0, 0.0)
    direction = (-1.0, 0.0, 0.0)
    receiver = SatelliteReceiver(
        1,
        RECEIVER_LATITUDE_DEG,
        RECEIVER_LONGITUDE_DEG,
        RECEIVER_HEIGHT_M,
        RECEIVER_RADIUS_M,
    )
    basis = _basis(RECEIVER_LATITUDE_DEG, RECEIVER_LONGITUDE_DEG)
    receiver_ecef = _receiver_ecef()
    polarized = _columns(
        position, direction, emission, receiver, table, polarization=(0.0, 1.0, 0.0)
    )
    averaged = _columns(
        position, direction, emission, receiver, table, polarization=None
    )
    if not polarized or not averaged:
        raise AssertionError("synthetic satellite beam produced no G photons")
    if set(polarized) != {
        "x",
        "y",
        "z",
        "cx",
        "cy",
        "cz",
        "t",
        "zem",
        "w",
        "wavelength",
        "path",
    }:
        raise AssertionError(f"unexpected G fields: {sorted(polarized)}")
    if len(polarized["w"]) != len(averaged["w"]):
        raise AssertionError(
            "polarized and unpolarized runs produced different samples"
        )
    for key in polarized:
        if key not in ("w",):
            np.testing.assert_array_equal(polarized[key], averaged[key])

    ref = _reference(polarized, basis, receiver_ecef)
    ratio = polarized["w"].astype(np.float64) / averaged["w"].astype(np.float64)
    ratio_error = np.abs(ratio - ref["expected_phase_ratio"]) / np.maximum(
        ref["expected_phase_ratio"], 1e-12
    )
    height = ref["shell_height"]
    if len(height) == 0:
        raise AssertionError("satellite beam produced no scattering points")
    metrics = {
        "row_count": len(height),
        "sphere_radius_error_m": float(ref["position_error"].max()),
        "direction_norm_error": float(ref["direction_error"].max()),
        "beam_axis_cross_track_m": float(ref["cross_track"].max()),
        "shell_height_outside_count": int(
            np.count_nonzero((height < 100.0) | (height > 60_000.0))
        ),
        "shell_vs_wgs84_height_max_m": float(
            np.max(np.abs(height - ref["wgs84_height"]))
        ),
        "arrival_time_error_ns": float(ref["time_error"].max()),
        "outgoing_path_error_m": float(
            np.max(np.abs(polarized["path"].astype(np.float64) - ref["path_out"]))
        ),
        "polarized_phase_ratio_relative_error": float(ratio_error.max()),
    }
    if not np.all(np.isfinite(polarized["path"])) or np.any(polarized["path"] < 0):
        raise AssertionError("path column must be finite and nonnegative")
    details = {
        "provenance": "synthetic analytic geometry; not ATLID data",
        "table": "fixtures/scattering_exponential.dat (synthetic example)",
        "seed": SEED,
        "points_per_photon": POINTS_PER_PHOTON,
        "receiver": {
            "latitude_deg": RECEIVER_LATITUDE_DEG,
            "longitude_deg": RECEIVER_LONGITUDE_DEG,
            "height_m": RECEIVER_HEIGHT_M,
            "radius_m": RECEIVER_RADIUS_M,
        },
        "height_range_m": [float(height.min()), float(height.max())],
        "metrics": metrics,
    }
    return metrics, details


if __name__ == "__main__":
    common.results_main(analyse, __doc__.splitlines()[0])
