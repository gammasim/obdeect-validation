"""Analytic (class A) checks of obdeect optical kernels used by all telescopes (optics-analytic).

Checks (plan IDs in the case names):
  transmission  telescope_transmission T(theta): sim_telarray form vs obdeect (LST-OPT-11, MST-OPT-10)
  table-2d      2-D reflectivity / filter tables: obdeect compiled lookup vs numpy bilinear (SST-OPT-05)
  envelope      record-only size of the 2-D envelope bug (SST-OPT-05, sim_telarray side)
  window        flat camera-window shifts, obdeect trace vs analytic table (LST-OPT-09)
  roughness     single spherical facet, roughness vs D80, obdeect trace vs analytic (MST-REQ-04)
  alignment     mirror alignment spread sigma(theta) and draw RMS (LST-OPT-06)

The pure functions do not need obdeect or sim_telarray and are unit-tested in
tests/test_optics_analytic.py. obdeect is imported only in the functions that call it.
"""

from __future__ import annotations

import math
import random
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common

REFERENCE_CLASS = "analytic"
MODEL_VERSION = "8.0.0"
DEG = math.pi / 180.0


# --- telescope_transmission (sim_telarray) ----------------------------------------------------


def simtel_transmission(theta_rad, params, camera_scale_rad: float = 0.0):
    """Relative efficiency T(theta) as sim_telarray applies it.

    params = (t0, method, t2, t3, t4, t5) as in the model parameter. sim_imaging.c:2792-2810
    divides the efficiency by (1 + t2 (a/t3)^t4)^t5 with a = sin(theta) in the telescope frame.
    sim_config.c:5094-5117: method != 1 or t2 == 0 is constant t0; t3 == 0 takes the camera half
    angle 0.5 D / f (already in radians, camera_scale_rad) and otherwise t3 is in degrees;
    t4 == 0 means 2; t5 == 0 means exponent 1 (sim_imaging.c:2804).
    Returns a numpy array (or float) with the same shape as theta_rad.
    """
    t = list(params) + [0.0] * (6 - len(params))
    t0, method, t2, t3, t4, t5 = (float(v) for v in t[:6])
    theta = np.asarray(theta_rad, dtype=float)
    # sim_config.c casts method with a +0.001 rounding: (int)(t1 + 0.001).
    if int(method + 0.001) != 1 or t2 == 0.0:
        return np.full_like(theta, t0) if theta.ndim else t0
    scale = t3 * DEG if t3 != 0.0 else camera_scale_rad
    power = t4 if t4 != 0.0 else 2.0
    exponent = t5 if t5 != 0.0 else 1.0
    result = t0 / (1.0 + t2 * (np.sin(theta) / scale) ** power) ** exponent
    return result


def obdeect_compiled_transmission(values) -> dict:
    """obdeect's compiled telescope_transmission record for a model parameter value.

    Uses the importer's own mapping (simulation_models._telescope_transmission): method 1
    angular term, scale in degrees to radians, zero power to 2, zero outer power to 1.
    All 8.0.0 sets used here have a non-zero scale, so the camera-half-angle branch is unused.
    """
    from obdeect.ray_tracing.importers import simulation_models as sm

    # The importer reads focal_length even for a constant transmission (zero scale branch); its
    # value does not enter the transmission. LSTN-design 8.0.0: 2923.7 cm.
    records = {
        "telescope_transmission": {"value": list(values)},
        "focal_length": {"value": 2923.7, "unit": "cm"},
    }
    p = sm._Parameters(records, lambda name: "")
    return sm._telescope_transmission(p, dual=False)


def parameter_file(model: str, parameter: str, version: str) -> Path:
    """Path of a simulation-models parameter file (ECSV) for model 8.0.0 inputs."""
    return (
        common.models_root()
        / "model_parameters"
        / model
        / parameter
        / f"{parameter}-{version}.ecsv"
    )


def documented_obdeect_transmission(compiled: dict, theta_rad):
    """obdeect's documented kernel T = on_axis / (1 + a (sin theta / s)^p)^q (optical-models.md).

    The C++ kernel (TelescopeTransmission::at) is not exposed to Python, so this evaluates the
    same documented expression on the compiled record.
    """
    theta = np.asarray(theta_rad, dtype=float)
    if compiled["amplitude"] == 0.0:
        return (
            np.full_like(theta, compiled["on_axis"])
            if theta.ndim
            else compiled["on_axis"]
        )
    s = np.sin(theta) / compiled["angular_scale_rad"]
    return (
        compiled["on_axis"]
        / (1.0 + compiled["amplitude"] * s ** compiled["power"])
        ** (compiled["outer_power"])
    )


# --- 2-D tables -------------------------------------------------------------------------------


def read_ecsv_grid(path: Path, value_column: str):
    """Rectangular grid (wavelength, incidence angle) of a 2-D ECSV table.

    Returns (wavelengths_nm, angles_deg, values) with values[i_wavelength, i_angle].
    """
    rows = []
    header = None
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        if header is None:
            header = line.split()
            continue
        rows.append([float(v) for v in line.split()])
    data = np.array(rows, dtype=float)
    columns = {name: i for i, name in enumerate(header)}
    wavelengths = np.unique(data[:, columns["wavelength"]])
    angles = np.unique(data[:, columns["incidence_angle"]])
    grid = np.full((wavelengths.size, angles.size), np.nan)
    iw = np.searchsorted(wavelengths, data[:, columns["wavelength"]])
    ia = np.searchsorted(angles, data[:, columns["incidence_angle"]])
    grid[iw, ia] = data[:, columns[value_column]]
    if not np.all(np.isfinite(grid)):
        raise ValueError(f"{path}: table is not a full rectangular grid")
    return wavelengths, angles, grid


def bilinear(x_axis, y_axis, grid, x, y):
    """Bilinear interpolation on a rectangular grid, clamped at the edges (independent numpy)."""
    x = np.clip(np.asarray(x, dtype=float), x_axis[0], x_axis[-1])
    y = np.clip(np.asarray(y, dtype=float), y_axis[0], y_axis[-1])
    i = np.clip(np.searchsorted(x_axis, x, side="right") - 1, 0, x_axis.size - 2)
    j = np.clip(np.searchsorted(y_axis, y, side="right") - 1, 0, y_axis.size - 2)
    tx = (x - x_axis[i]) / (x_axis[i + 1] - x_axis[i])
    ty = (y - y_axis[j]) / (y_axis[j + 1] - y_axis[j])
    return (
        (1 - tx) * (1 - ty) * grid[i, j]
        + tx * (1 - ty) * grid[i + 1, j]
        + (1 - tx) * ty * grid[i, j + 1]
        + tx * ty * grid[i + 1, j + 1]
    )


def obdeect_compiled_grid(path: Path, value_column: str):
    """obdeect's compiled table: the importer's response_grid (1 nm grid, incidence degrees)."""
    from obdeect.ray_tracing.importers import simulation_models as sm
    from obdeect.ray_tracing.importers.sim_telarray import read_response

    table = read_response(Path(path).read_text(), Path(path).name, value_column)
    grid = sm.response_grid(table, 1.0)
    wavelengths = grid["wavelength_min_nm"] + grid["wavelength_step_nm"] * np.arange(
        len(grid["values"])
    )
    angles = np.asarray(grid["incidence_deg"], dtype=float)
    return wavelengths, angles, np.asarray(grid["values"], dtype=float)


def envelope_old(wavelengths, angles, grid, wl):
    """Envelope as sim_telarray evaluates it now: rpolate(table, lambda, 0, -1), i.e. the 2-D
    table at incidence 0 (sim_absorb.c:529, rpolator.c rpolate_2d with scheme -1)."""
    return np.interp(wl, wavelengths, grid[:, 0])


def envelope_fixed(wavelengths, angles, grid, wl):
    """Upper envelope as the fix intends: zxmax(lambda) = max over incidence, linear in lambda
    (rpolate_1d(table, lambda, -1), rpolator.c:3083 special case, sim_absorb.c commit e038a617)."""
    zxmax = np.max(grid, axis=1)
    return np.interp(wl, wavelengths, zxmax)


# --- alignment --------------------------------------------------------------------------------


def alignment_sigma_simtel(theta_deg, rms_deg, theta0_deg, cos_coef_deg, sin_coef_deg):
    """sigma(theta) of the mirror alignment spread, as sim_config.c:4473-4495 computes it.

    sigma = sqrt(a^2 + b^2 (sin theta - sin theta0)^2 + c^2 (cos theta - cos theta0)^2), with
    a = rms, b = sin_coef (value 4), c = cos_coef (value 3). Angles in degrees; result in degrees.
    """
    theta = np.asarray(theta_deg, dtype=float) * DEG
    t0 = theta0_deg * DEG
    a = rms_deg * DEG
    b = sin_coef_deg * DEG
    c = cos_coef_deg * DEG
    sigma = np.sqrt(
        a * a
        + b * b * (np.sin(theta) - np.sin(t0)) ** 2
        + c * c * (np.cos(theta) - np.cos(t0)) ** 2
    )
    return sigma / DEG


def obdeect_alignment_widths(values, units, *, seed: int = 1, zenith_deg: float = 0.0):
    """Width per axis (rad) that obdeect's importer uses for one alignment parameter.

    Calls simulation_models._panel_alignment on facets at azimuth 0 (phi = 0). There the
    horizontal tilt is the normal's y component and the vertical tilt is the inclination; both
    are a Gaussian draw times the width. The width follows from the first draw of the facet's
    deterministic generator, which the importer uses for the horizontal axis.
    Returns (width_horizontal_rad, width_vertical_rad).
    """
    from obdeect.ray_tracing.importers import simulation_models as sm

    records = {
        "mirror_align_random_horizontal": {"value": list(values), "unit": list(units)},
        "mirror_align_random_vertical": {"value": list(values), "unit": list(units)},
    }
    facets = [
        {"id": 1, "centre_m": [1.0, 0.0, 0.0], "inclination": 0.0, "distance_m": 1.0}
    ]
    p = sm._Parameters(records, lambda name: "")
    sm._panel_alignment(facets, p, seed, zenith_deg)
    facet = facets[0]
    gamma = math.asin(max(-1.0, min(1.0, facet["normal"][1])))
    inclination = math.atan2(-facet["normal"][0], facet["normal"][2])
    z_h = sm._gauss(random.Random(f"obdeect-panel-alignment-v1:{seed}:{facet['id']}"))
    return gamma / z_h, inclination


def obdeect_alignment_draws(values, units, n: int, *, seed: int = 1):
    """n facet draws (horizontal, vertical tilts in rad) from the importer at azimuth 0."""
    from obdeect.ray_tracing.importers import simulation_models as sm

    records = {
        "mirror_align_random_horizontal": {"value": list(values), "unit": list(units)},
        "mirror_align_random_vertical": {"value": list(values), "unit": list(units)},
    }
    p = sm._Parameters(records, lambda name: "")
    facets = [
        {"id": i, "centre_m": [1.0, 0.0, 0.0], "inclination": 0.0, "distance_m": 1.0}
        for i in range(n)
    ]
    sm._panel_alignment(facets, p, seed, 0.0)
    horizontal = np.array(
        [math.asin(max(-1.0, min(1.0, f["normal"][1]))) for f in facets]
    )
    vertical = np.array([math.atan2(-f["normal"][0], f["normal"][2]) for f in facets])
    return horizontal, vertical


def d80_analytic_outgoing(sigma_rad: float, lever_m: float) -> float:
    """D80 (m) of a spot from an outgoing-direction Gaussian of per-axis width sigma.

    Per-axis spot width s = sigma L; the 80 % containment radius of a 2-D Gaussian is
    R80 = sqrt(-2 ln 0.2) s = 1.7941 s; D80 = 2 R80 = 3.5882 sigma L.
    """
    return 2.0 * math.sqrt(-2.0 * math.log(0.2)) * sigma_rad * lever_m


def single_facet_model(sigma_rad: float, focal_m: float = 16.07):
    """One spherical facet of radius 2 f (f = focal_m), roughness as an outgoing-direction
    Gaussian of width sigma (mirror_reflection_random_angle, method outgoing_angles, as in
    the importer's single-mirror path). Records follow the obdeect test builder (segmented)."""
    from obdeect.ray_tracing.compile import optical_model_from_records

    def rec(name, value, unit=None, file=False):
        return {
            "parameter": name,
            "parameter_version": "1.0.0",
            "value": value,
            "unit": unit,
            "file": file,
        }

    f_cm = focal_m * 100.0
    records = {
        "mirror_class": rec("mirror_class", 0),
        "focal_length": rec("focal_length", f_cm, "cm"),
        "mirror_offset": rec("mirror_offset", 0.0, "cm"),
        "dish_shape_length": rec("dish_shape_length", 2 * f_cm, "cm"),
        "parabolic_dish": rec("parabolic_dish", False),
        "mirror_focal_length": rec("mirror_focal_length", 0.0, "cm"),
        "mirror_list": rec("mirror_list", "mirrors.dat", file=True),
        "focus_offset": rec(
            "focus_offset", [0.0, 0.0, 0.0, 0.0], ["cm", "deg", "null", "null"]
        ),
        "camera_body_diameter": rec("camera_body_diameter", 0.0, "cm"),
        "camera_body_shape": rec("camera_body_shape", 2),
        "camera_depth": rec("camera_depth", 0.0, "cm"),
        "telescope_transmission": rec("telescope_transmission", [1.0, 0, 0, 0, 0, 0]),
        "mirror_reflection_random_angle": rec(
            "mirror_reflection_random_angle",
            [math.degrees(sigma_rad), 0.0, 0.0],
            ["deg", None, "deg"],
        ),
    }
    files = {"mirror_list": "# x y diameter focal shape\n 0.0 0.0 120.0 0.0 0 0.0\n"}
    return optical_model_from_records(
        records, files.__getitem__, configuration_seed=1, propagation_group_index=1.0
    )


def roughness_d80_obdeect(
    sigma_rad: float, focal_m: float = 16.07, n: int = 200_000, seed: int = 2
):
    """Traced D80 (m) of parallel on-axis photons on one facet, from obdeect."""
    from obdeect.ray_tracing import _core
    from obdeect.ray_tracing.psf import containment

    model = single_facet_model(sigma_rad, focal_m)
    rng = np.random.default_rng(1)
    x = rng.uniform(-0.6, 0.6, n)
    y = rng.uniform(-0.6, 0.6, n)
    photons = {
        "position_m": np.column_stack([x, y, np.full(n, 40.0)]),
        "direction": np.tile([0.0, 0.0, -1.0], (n, 1)),
        "wavelength_nm": np.full(n, 400.0),
        "time_ns": np.zeros(n),
        "weight": np.ones(n),
        "photon_id": np.arange(n),
    }
    out = model.trace(photons, seed=seed, apply_responses=False)
    detected = out["status"] == list(_core.STATUS_NAMES).index("detected")
    result = containment(
        out["position_m"][detected, 0], out["position_m"][detected, 1], None, 0.8
    )
    return 2.0 * result["radius_m"], float(model.focal_surface_z_m), int(detected.sum())


def _roughness(root: Path, args):
    sigmas_mrad = [0.1, 0.5, 1.0]
    rows = []
    worst = 0.0
    for s in sigmas_mrad:
        sigma = s * 1e-3
        d80_obd, lever, n_det = roughness_d80_obdeect(sigma)
        if args.inject_scale != 1.0:
            d80_obd = d80_obd * args.inject_scale
        d80_ana = d80_analytic_outgoing(sigma, lever)
        rel = d80_obd / d80_ana - 1.0
        worst = max(worst, abs(rel))
        rows.append(
            {
                "sigma_mrad": s,
                "d80_obdeect_mm": d80_obd * 1e3,
                "d80_analytic_mm": d80_ana * 1e3,
                "relative_difference": rel,
                "lever_m": lever,
                "detected": n_det,
            }
        )
    # Record only: the 8.0.0 plan relation d80[mm] = -0.0001316 + 207.808 sigma[rad] (MST-REQ-04).
    relation_mm_at_1mrad = -0.0001316 + 207.808 * 1e-3
    # D80 per unit sigma*L is 2 sqrt(-2 ln 0.2) = 3.5882 (see d80_analytic_outgoing).
    implied_lever_m = 207.808e-3 / (2.0 * math.sqrt(-2.0 * math.log(0.2)))
    metrics = {
        "max_relative_difference": worst,
        "relation_mm_at_1mrad": relation_mm_at_1mrad,
        "relation_slope_implied_lever_m": implied_lever_m,
        "obdeect_d80_at_1mrad_mm": rows[-1]["d80_obdeect_mm"],
    }
    details = {
        "reference_class": REFERENCE_CLASS,
        "model_version": MODEL_VERSION,
        "setup": "single spherical facet, radius 2f, f = 16.07 m, parallel on-axis beam, outgoing-direction roughness (importer single-mirror path)",
        "deviation": "plan asks for a point source at 2f; obdeect trace_emitter did not return photons reaching the facet from the image point (all emitted photons move away from it), so the parallel beam (object at infinity, lever = f) is used. The same formula applies with lever 2f for a 2f source.",
        "analytic": "D80 = 2 sqrt(-2 ln 0.2) sigma L = 3.5882 sigma L, L = focal distance; per-axis spot width sigma L",
        "record_only": "measured relation d80[mm] = -0.0001316 + 207.808 sigma[rad] (MST-OPT plan / mst-structure.md) implies a lever of about 5.8 cm, not 16 m; the relation is not reproduced geometrically and is reported only",
        "rows": rows,
        "injection": args.inject_scale,
    }
    return metrics, details


# --- adapter entry point ----------------------------------------------------------------------


def main() -> None:
    common.results_main(_analyse, __doc__.splitlines()[0], add_arguments=_arguments)


def _arguments(parser) -> None:
    parser.add_argument(
        "--check",
        required=True,
        choices=[
            "transmission",
            "table-2d",
            "envelope",
            "window",
            "roughness",
            "alignment",
        ],
    )
    parser.add_argument(
        "--model",
        default="LSTN-design",
        help="model name (for transmission and alignment)",
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="injection: multiply the obdeect value by this factor (gate must FAIL)",
    )


def _analyse(root: Path, args):
    handlers = {
        "transmission": _transmission,
        "table-2d": _table_2d,
        "envelope": _envelope,
        "alignment": _alignment,
        "roughness": _roughness,
    }
    if args.check not in handlers:
        raise NotImplementedError(f"check {args.check} is not implemented")
    return handlers[args.check](root, args)


# Telescope parameter sets of model 8.0.0 (simulation-models productions and model_parameters).
TRANSMISSION_SETS = {
    "LSTN-design": {
        "version": "1.0.0",
        "values": [0.969, 0.0, 0.0, 0.0, 0.0, 0.0],
        "camera_scale_rad": None,
    },
    "MSTx-FlashCam": {
        "version": "2.0.0",
        "values": [0.898, 1.0, 0.016, 4.136, 1.705, 0.0],
        "camera_scale_rad": None,
    },
    "SSTS-design": {
        "version": "3.0.0",
        "values": [0.96, 1.0, 0.0368, 6.795, 0.45, 0.0],
        "camera_scale_rad": None,
    },
}

ALIGNMENT_SETS = {
    "LSTN-design": {"version": "2.0.0", "values": [0.0019, 28.0, 0.0, 0.0]},
    "MSTx-FlashCam": {"version": "1.0.0", "values": [0.005, 31.0, 0.0135, 0.012]},
}


def _transmission(root: Path, args):
    spec = TRANSMISSION_SETS[args.model]
    theta_deg = np.round(np.arange(0.0, 5.0 + 1e-9, 0.1), 10)
    theta = theta_deg * DEG
    compiled = obdeect_compiled_transmission(spec["values"])
    reference = simtel_transmission(theta, spec["values"], 0.0)
    candidate = documented_obdeect_transmission(compiled, theta)
    if args.inject_scale != 1.0:
        candidate = candidate * args.inject_scale
    diff = np.abs(candidate - reference)
    metrics = {
        "max_abs_difference": float(np.max(diff)),
        "n_angles": int(theta.size),
        "reference_at_0deg": float(reference[0]),
        "reference_at_5deg": float(reference[-1]),
    }
    details = {
        "reference_class": REFERENCE_CLASS,
        "model_version": MODEL_VERSION,
        "parameter": "telescope_transmission",
        "parameter_version": spec["version"],
        "parameter_values": spec["values"],
        "reference": {
            "function": "sim_telarray telescope transmission",
            "source": "sim_telarray/common/sim_imaging.c:2792-2810 (divides by (1 + t2 (a/t3)^t4)^t5, a = sin theta)",
            "defaults": "sim_telarray/common/sim_config.c:5094-5117 (t3 zero -> 0.5 D/f in rad; t3 in deg; t4 zero -> 2; t5 zero -> 1; method != 1 or t2 zero -> constant)",
            "documentation": "validation-plan/sources.md (MST-optics.pdf, T(theta) = p0/(1+p2 (sin theta/r3)^p4)^(p5), r3 = p3 pi/180)",
        },
        "candidate": {
            "function": "obdeect importer simulation_models._telescope_transmission, evaluated with the documented kernel",
            "limitation": "the C++ kernel TelescopeTransmission::at is not exposed to Python; the documented expression is evaluated on the compiled record",
        },
        "theta_deg": theta_deg.tolist(),
        "compiled_record": compiled,
        "reference_values": reference.tolist(),
        "candidate_values": candidate.tolist(),
        "order_note": "value order is (t0, method, t2, t3, t4, t5); method is the second entry, not the second number of the Prod5 document string",
        "injection": args.inject_scale,
    }
    return metrics, details


def _table_2d(root: Path, args):
    mirror = parameter_file("SSTS-design", "mirror_reflectivity", "2.0.0")
    filt = parameter_file("SSTS-design", "camera_filter", "3.0.0")
    rng_wl = np.array(
        [213.5, 250.5, 300.25, 355.7, 412.7, 450.1, 532.4, 633.9, 700.0, 812.3, 950.6]
    )
    rng_th = np.array([0.0, 2.5, 7.3, 15.0, 22.5, 27.4, 33.3, 45.0, 52.1, 62.2, 69.9])
    metrics, details = (
        {},
        {
            "reference_class": REFERENCE_CLASS,
            "model_version": MODEL_VERSION,
            "tables": {},
        },
    )
    worst = 0.0
    for name, path, column, max_angle in (
        ("mirror_reflectivity", mirror, "reflectivity", 80.0),
        ("camera_filter", filt, "transmission", 70.0),
    ):
        wl_ax, th_ax, raw = read_ecsv_grid(path, column)
        obd_wl, obd_th, obd = obdeect_compiled_grid(path, column)
        wl_pts = rng_wl[(rng_wl >= wl_ax[0]) & (rng_wl <= wl_ax[-1])]
        th_pts = rng_th[rng_th <= max_angle]
        W, T = np.meshgrid(wl_pts, th_pts, indexing="ij")
        ref = bilinear(wl_ax, th_ax, raw, W, T)
        cand = bilinear(obd_wl, obd_th, obd, W, T)
        if args.inject_scale != 1.0:
            cand = cand * args.inject_scale
        err = float(np.max(np.abs(cand - ref)))
        worst = max(worst, err)
        metrics[f"{name}_max_abs_difference"] = err
        details["tables"][name] = {
            "file": str(path),
            "value_column": column,
            "raw_grid": {
                "wavelength_nm": [float(wl_ax[0]), float(wl_ax[-1])],
                "n_wavelength": int(wl_ax.size),
                "incidence_deg": [float(th_ax[0]), float(th_ax[-1])],
                "n_incidence": int(th_ax.size),
            },
            "obdeect_grid": {
                "wavelength_step_nm": float(obd_wl[1] - obd_wl[0]),
                "n_wavelength": int(obd_wl.size),
            },
            "points": {
                "wavelength_nm": wl_pts.tolist(),
                "incidence_deg": th_pts.tolist(),
            },
        }
    metrics["max_abs_difference"] = worst
    details["reference"] = (
        "numpy bilinear interpolation of the raw ECSV grid, clamped at the edges"
    )
    details["candidate"] = (
        "obdeect importer response_grid (1 nm grid), bilinear lookup in numpy; the C++ per-photon lookup is not exposed to Python"
    )
    details["injection"] = args.inject_scale
    return metrics, details


def _envelope(root: Path, args):
    mirror = parameter_file("SSTS-design", "mirror_reflectivity", "2.0.0")
    wl_ax, th_ax, raw = read_ecsv_grid(mirror, "reflectivity")
    band = np.arange(300.0, 550.0 + 1e-9, 1.0)
    old = envelope_old(wl_ax, th_ax, raw, band)
    fixed = envelope_fixed(wl_ax, th_ax, raw, band)
    rows = []
    for theta in (0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0):
        actual = bilinear(wl_ax, th_ax, raw, band, np.full_like(band, theta))
        rows.append(
            {
                "incidence_deg": theta,
                "old_rel_error_mean": float(np.mean(old / actual - 1.0)),
                "fixed_rel_error_mean": float(np.mean(fixed / actual - 1.0)),
            }
        )
    metrics = {
        "old_minus_fixed_envelope_mean": float(np.mean(old - fixed)),
        "old_rel_error_at_20deg": next(
            r["old_rel_error_mean"] for r in rows if r["incidence_deg"] == 20.0
        ),
        "fixed_rel_error_at_20deg": next(
            r["fixed_rel_error_mean"] for r in rows if r["incidence_deg"] == 20.0
        ),
    }
    details = {
        "reference_class": REFERENCE_CLASS,
        "model_version": MODEL_VERSION,
        "band_nm": [300.0, 550.0],
        "rows": rows,
        "note": "record only: the envelope path of rpt_qe_ref is used when the 2-D table has no per-photon angle; per-photon transport uses R(lambda, theta)",
    }
    return metrics, details


def _alignment(root: Path, args):
    spec_l = ALIGNMENT_SETS[args.model]
    values = spec_l["values"]
    units = ["deg", "deg", None, None]
    thetas = [0.0, 28.0, 60.0]
    rows = []
    worst = 0.0
    for theta in thetas:
        ref = float(
            alignment_sigma_simtel(theta, values[0], values[1], values[2], values[3])
        )
        wh, wv = obdeect_alignment_widths(values, units, zenith_deg=theta)
        cand_h = wh / DEG
        cand_h = cand_h * (args.inject_scale if args.inject_scale != 1.0 else 1.0)
        worst = max(worst, abs(cand_h - ref))
        rows.append(
            {
                "theta_deg": theta,
                "reference_deg": ref,
                "obdeect_deg": cand_h,
                "vertical_obdeect_rad": wv,
            }
        )
    horiz, _ = obdeect_alignment_draws(values, units, 100_000)
    draws_rms = float(np.sqrt(np.mean(horiz**2))) / DEG
    expected_rms = alignment_sigma_simtel(
        0.0, values[0], values[1], values[2], values[3]
    )
    metrics = {
        "max_formula_abs_difference_deg": worst,
        "draw_rms_relative_error": float(draws_rms / float(expected_rms) - 1.0),
    }
    details = {
        "reference_class": REFERENCE_CLASS,
        "model_version": MODEL_VERSION,
        "model": args.model,
        "parameter_values": values,
        "rows": rows,
        "reference": "sim_telarray/common/sim_config.c:4473-4495 (rms, cos coefficient = value 3, sin coefficient = value 4)",
        "candidate": "obdeect importer simulation_models._panel_alignment (width recovered from the facet normal and the facet's Gaussian draw)",
        "draws": 100_000,
        "injection": args.inject_scale,
    }
    return metrics, details


if __name__ == "__main__":
    main()
