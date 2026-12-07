"""Site geometry: UTM reference points, platform heights, geopotential vs geometric height.

SITE-GEO-05 (UTM zones and reference points), SITE-ATM-15 (geopotential vs geometric height of
the atmospheric profiles), and the platform height list used by SITE-ATM-05/16 and SITE-GEO-01.
Pure numpy/pyproj functions; the sim_telarray array-config comparison of SITE-GEO-01 is a function
that takes the config positions as input (the config itself needs the container).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common

# Layout documents (CTA-SPE-PSC-000000-0001 "Layouts of the CTAO Arrays", as quoted in the plan).
DOC_REFERENCE_POINTS = {
    "OBS-North": {
        "label": "0A0",
        "utm_north_m": 3185066.3,
        "utm_east_m": 217611.3,
        "epsg": 32628,
    },
    "OBS-South": {
        "label": "A0A (MSTS-01)",
        "utm_north_m": 7269466.0,
        "utm_east_m": 366822.0,
        "epsg": 32719,
    },
}
SITE_ELEMENTS_LAYOUT = {
    "OBS-North": "array_layouts-3.0.0.json",
    "OBS-South": "array_layouts-5.0.0.json",
}
ILLUMINATORS = {"OBS-North": ["ILLN-01", "ILLN-02"], "OBS-South": ["ILLS-01"]}
EARTH_MEAN_RADIUS_M = 6371008.8  # IUGG mean radius
G_STANDARD = 9.80665  # standard gravity [m s^-2]


# ---------------------------------------------------------------------------
# Model file access
# ---------------------------------------------------------------------------


def _version_key(path: Path):
    stem = path.stem.rsplit("-", 1)[-1]
    return tuple(int(part) if part.isdigit() else 0 for part in stem.split("."))


def latest_parameter(directory: Path, name: str) -> Path:
    """Highest-version file of a parameter in a model directory (name-<version>.json)."""
    files = sorted(Path(directory).glob(f"{name}-*.json"), key=_version_key)
    if not files:
        raise FileNotFoundError(f"no {name} file in {directory}")
    return files[-1]


def parameter_value(models: Path, element: str, name: str):
    """Value of a parameter of an element or site (latest version)."""
    base = models / "model_parameters" / element
    directory = base / name
    if not directory.is_dir():
        directory = base
    path = latest_parameter(directory, name)
    return json.loads(path.read_text(encoding="utf-8"))["value"]


def read_profile(path: Path):
    """Read an atmospheric_profile ECSV (altitude km, pressure mbar, ...). Returns (alt_km, p, rho)."""
    lines = [
        line
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    columns = lines[0].split()
    data = np.asarray(
        [[float(v) for v in line.split()] for line in lines[1:]], dtype=float
    )
    alt = data[:, columns.index("altitude")]
    pressure = data[:, columns.index("pressure")]
    density = data[:, columns.index("density")]
    return alt, pressure, density


def layout_elements(models: Path, site: str) -> list[str]:
    """Unique telescope element names of the subsystem layouts of a site (8.0.0 array layout)."""
    layouts = json.loads(
        (
            models
            / "model_parameters"
            / site
            / "array_layouts"
            / SITE_ELEMENTS_LAYOUT[site]
        ).read_text(encoding="utf-8")
    )["value"]
    names = []
    for entry in layouts:
        if entry["name"].startswith("subsystem_"):
            names.extend(entry["elements"])
    return sorted(set(names))


def element_utm(models: Path, element: str) -> tuple[float, float, float]:
    """(easting, northing, altitude) of an element from array_element_position_utm."""
    east, north, alt = parameter_value(models, element, "array_element_position_utm")
    return float(east), float(north), float(alt)


def platform_altitudes(models: Path, site: str) -> dict[str, float]:
    """Altitude of every telescope of the site layout and of its illuminators [m a.s.l.]."""
    heights = {}
    for element in layout_elements(models, site) + ILLUMINATORS[site]:
        try:
            heights[element] = element_utm(models, element)[2]
        except FileNotFoundError:
            continue
    return heights


# ---------------------------------------------------------------------------
# SITE-GEO-05: reference points and UTM
# ---------------------------------------------------------------------------


def utm_from_latlon(lat_deg: float, lon_deg: float, epsg: int) -> tuple[float, float]:
    """(easting, northing) in the given UTM zone with pyproj (EPSG code)."""
    from pyproj import Transformer

    transformer = Transformer.from_crs("EPSG:4326", f"EPSG:{epsg}", always_xy=True)
    east, north = transformer.transform(lon_deg, lat_deg)
    return float(east), float(north)


def reference_point_checks(models: Path, site: str) -> dict:
    lat = float(parameter_value(models, site, "reference_point_latitude"))
    lon = float(parameter_value(models, site, "reference_point_longitude"))
    north = float(parameter_value(models, site, "reference_point_utm_north"))
    east = float(parameter_value(models, site, "reference_point_utm_east"))
    epsg = int(parameter_value(models, site, "epsg_code"))
    doc = DOC_REFERENCE_POINTS[site]
    calc_east, calc_north = utm_from_latlon(lat, lon, epsg)
    return {
        "site": site,
        "epsg": epsg,
        "epsg_doc": doc["epsg"],
        "model_utm_north_m": north,
        "model_utm_east_m": east,
        "latlon_utm_north_m": calc_north,
        "latlon_utm_east_m": calc_east,
        "doc_label": doc["label"],
        "doc_utm_north_m": doc["utm_north_m"],
        "doc_utm_east_m": doc["utm_east_m"],
        "model_vs_latlon_m": math.hypot(north - calc_north, east - calc_east),
        "model_vs_doc_m": math.hypot(
            north - doc["utm_north_m"], east - doc["utm_east_m"]
        ),
    }


def compare_positions(model_xyz, config_xyz) -> float:
    """Largest 3-D distance [m] between model and sim_telarray-config positions (SITE-GEO-01).

    Both arguments are sequences of (x, y, z) in metres in the same order (element names matched
    by the caller). Used with the simtools-generated config (needs the container).
    """
    model = np.asarray(model_xyz, dtype=float)
    config = np.asarray(config_xyz, dtype=float)
    if model.shape != config.shape or model.ndim != 2 or model.shape[1] != 3:
        raise ValueError("positions must be N x 3 arrays of the same shape")
    return float(np.max(np.linalg.norm(model - config, axis=1)))


# ---------------------------------------------------------------------------
# SITE-ATM-15: geometric vs geopotential height
# ---------------------------------------------------------------------------


def somigliana_gravity(lat_deg: float) -> float:
    """Normal gravity on the ellipsoid at latitude [m s^-2] (Somigliana formula)."""
    s2 = math.sin(math.radians(lat_deg)) ** 2
    s22 = math.sin(math.radians(2.0 * lat_deg)) ** 2
    return 9.780327 * (1.0 + 0.0053024 * s2 - 0.0000058 * s22)


def geopotential_closed_form(h_m, lat_deg: float):
    """Method A: H = (g0(phi)/g_std) R h/(R+h)."""
    h = np.asarray(h_m, dtype=float)
    return (
        somigliana_gravity(lat_deg)
        / G_STANDARD
        * EARTH_MEAN_RADIUS_M
        * h
        / (EARTH_MEAN_RADIUS_M + h)
    )


def geopotential_integrated(h_m, lat_deg: float, steps: int = 20000):
    """Method B: numerical integral H = (1/g_std) int_0^h g0(phi) (R/(R+z))^2 dz (trapezoid)."""
    h = np.atleast_1d(np.asarray(h_m, dtype=float))
    g0 = somigliana_gravity(lat_deg)
    out = np.empty_like(h)
    for i, top in enumerate(h):
        z = np.linspace(0.0, top, steps + 1)
        g = g0 * (EARTH_MEAN_RADIUS_M / (EARTH_MEAN_RADIUS_M + z)) ** 2
        out[i] = float(np.trapezoid(g, z)) / G_STANDARD if top > 0 else 0.0
    return out


def geopot_cc_fit(z_m, lat_deg: float):
    """Method C: the closed-form fit of geopot.cc (theta = latitude); fails above ~10 km."""
    z = np.asarray(z_m, dtype=float)
    theta = math.radians(lat_deg)
    c2t = math.cos(2.0 * theta)
    return (1.0 - 0.002644 * c2t) * z + (1.0 - 0.0089 * c2t) * (z * z) / 6.245e6


def geopotential_metrics(profile_alt_km, lat_deg: float, top_km: float = 100.0) -> dict:
    """Compare methods A and B on a height grid 0..top_km; method C record only."""
    grid_m = np.linspace(0.0, top_km * 1000.0, 201)
    a = geopotential_closed_form(grid_m, lat_deg)
    b = geopotential_integrated(grid_m, lat_deg)
    c = geopot_cc_fit(grid_m, lat_deg)
    correction = grid_m - a
    below = grid_m <= 10000.0
    profile_m = np.asarray(profile_alt_km, dtype=float) * 1000.0
    profile_corr = profile_m - geopotential_closed_form(profile_m, lat_deg)
    return {
        "max_abs_A_minus_B_m": float(np.max(np.abs(a - b))),
        "max_geometric_minus_geopotential_m": float(np.max(np.abs(correction))),
        "geometric_minus_geopotential_at_100km_m": float(correction[-1]),
        "max_abs_A_minus_C_m_below_10km": float(np.max(np.abs(a - c)[below])),
        "max_abs_A_minus_C_m_0_100km": float(np.max(np.abs(a - c))),
        "profile_max_correction_m": float(np.max(np.abs(profile_corr))),
        "gravity_m_s2": somigliana_gravity(lat_deg),
    }


def main() -> None:
    common.results_main(
        _analyse_geometry,
        "SITE-GEO-05 / SITE-ATM-15: UTM reference points and geopotential height",
    )


def _analyse_geometry(root: Path):
    models = common.models_root()
    metrics = {}
    details = {
        "reference_class": "analytic (UTM, geopotential formulas) and documents (layout)"
    }
    for site, prefix in (("OBS-North", "north"), ("OBS-South", "south")):
        checks = reference_point_checks(models, site)
        metrics[f"{prefix}_model_vs_latlon_m"] = checks["model_vs_latlon_m"]
        metrics[f"{prefix}_model_vs_doc_m"] = checks["model_vs_doc_m"]
        metrics[f"{prefix}_epsg_matches_doc"] = int(
            checks["epsg"] == checks["epsg_doc"]
        )
        lat = float(parameter_value(models, site, "reference_point_latitude"))
        alt, _pres, _rho = read_profile(
            next(
                (models / "model_parameters" / site / "atmospheric_profile").glob(
                    "*.ecsv"
                )
            )
        )
        geo = geopotential_metrics(alt, lat)
        metrics[f"{prefix}_geopot_A_minus_B_m"] = geo["max_abs_A_minus_B_m"]
        metrics[f"{prefix}_geopot_correction_max_m"] = geo[
            "max_geometric_minus_geopotential_m"
        ]
        metrics[f"{prefix}_geopot_A_minus_cc_fit_max_m"] = geo[
            "max_abs_A_minus_C_m_0_100km"
        ]
        details[site] = {
            "reference_point": checks,
            "geopotential": geo,
            "latitude_deg": lat,
        }
    return metrics, details


if __name__ == "__main__":
    main()
