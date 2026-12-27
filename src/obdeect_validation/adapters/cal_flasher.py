"""Flasher calibration devices (model 8.0.0): emission vs analytic, light front, photon numbers.

Usage (in an empty case directory):
    python -m obdeect_validation.adapters.cal_flasher MODE ELEMENT [options]

MODE:
  emission     CAL-FL-01: angular distribution (KS vs filled cone, Lambertian or Gauss), wavelength, pulse
               shape (KS vs Gauss-Exponential or TopHat) and moments; per element.
  lightfront   CAL-FL-12 / NC-REQ-07: 2-D Gaussian fit to the angle map of the flat-field
               light (sigma with error), record-only comparison with the measured sigma; and
               CAL-FL-05 / LST-CAL-01 uniformity (RMS/mean of the map), record-only.
  photons      CAL-FL-07 / CAL-FL-10: event-to-event RMS of the photon totals per event.

Every element comes from the model files (model_parameters/<element>/): position, wavelength,
angular distribution and width, pulse shape, photons at pixel, var_photons. Camera distance:
focal length of the telescope (LST 28 m, MST 16 m) plus the flasher's depth below the dish centre.

Reference class: analytic for emission, photon numbers and fit geometry; measurement for the
light-front sigma and the uniformity (record-only). The LightEmission and sim_telarray parity is
in other cases (blocked without the container tools).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import cal_methods as cm
from obdeect_validation.adapters import common, readers
from obdeect_validation.adapters import obdeect_cli as cli

# Focal length of the telescope that carries the flasher (m): LST 28 m, MST 16 m.
FOCAL_LENGTH_M = {
    "LSFN-design": 28.0,
    "LSFS-design": 28.0,
    "MSFx-NectarCam": 16.0,
    "MSFx-FlashCam": 16.0,
}
# SSFS-design (SST M2 flasher) is emitted by the secondary preset, not by the dish preset: its
# flasher sits on the telescope axis at z = 3.1084 m and points down (-z); cone 25 deg (model).
SECONDARY_ELEMENTS = ("SSFS-design",)
ELEMENTS = (*FOCAL_LENGTH_M, *SECONDARY_ELEMENTS)
SEED = 20261207
# Moment gates (margin 1e-3) need se <= margin/4 = 2.5e-4. The mean needs 1.6e7 photons
# (gates.required_events(1, 1e-3)); the std needs ~2.9e7 (measured se 3.4e-4 at 1.6e7 for LSFN).
EVENT_PHOTONS = 40_000_000
CAMERA_RADIUS_EMISSION_M = 20.0  # target sphere large enough for the full emission cone
MEASURED_SIGMA_RAD = 0.1928  # NectarCAM light front (ICRC2025 759), +- 0.0003
MEASURED_SIGMA_ERR_RAD = 0.0003


LAMBERTIAN_NODES = 64

# ---------------------------------------------------------------- model parameters


def model_value(element, parameter):
    """Value of a flasher parameter of model 8.0.0 (latest version file in the checkout)."""
    files = sorted(
        (common.models_root() / "model_parameters" / element / parameter).glob("*.json")
    )
    if not files:
        raise FileNotFoundError(f"no model file for {element} {parameter}")
    return json.loads(files[-1].read_text(encoding="utf-8"))["value"]


def element_parameters(element):
    """Flasher parameters of an element as the model stores them."""
    position = model_value(element, "flasher_position")
    pulse = model_value(element, "flasher_pulse_shape")
    if isinstance(pulse, list):
        shape, first, second = (
            pulse[0],
            float(pulse[1]),
            float(pulse[2]) if len(pulse) > 2 else 0.0,
        )
    else:
        shape, first, second = (
            str(pulse),
            float(model_value(element, "flasher_pulse_width")),
            0.0,
        )
    return {
        "position_primary_cm": [
            float(position[0]),
            float(position[1]),
            float(position[2]),
        ],
        "wavelength_nm": float(model_value(element, "flasher_wavelength")),
        "angular": str(model_value(element, "flasher_angular_distribution")),
        "angular_width_deg": float(
            model_value(element, "flasher_angular_distribution_width")
        ),
        "pulse_shape": shape,
        "pulse_values": [first, second],
        "photons_at_pixel": float(model_value(element, "flasher_photons_at_pixel")),
        "var_photons": float(model_value(element, "flasher_var_photons")),
        "var_photons_at_pixel": float(
            model_value(element, "flasher_var_photons_at_pixel")
        ),
        "pulse_offset_ns": float(model_value(element, "flasher_pulse_offset")),
    }


def emission_source(element, params):
    """Emission point of the flasher (m): the camera frame for the dish, the telescope frame for SSFS."""
    if element in SECONDARY_ELEMENTS:
        return np.array([0.0, 0.0, float(params["position_primary_cm"][2]) / 100.0])
    return camera_frame_position(element, params)


def camera_frame_position(element, params):
    """Dish position in the camera frame (m): lateral offset from the model, and the camera plane
    at distance focal length + (-z_primary), on the optical side (z < 0)."""
    x, y, z = (v / 100.0 for v in params["position_primary_cm"])
    return np.array([x, y, -(FOCAL_LENGTH_M[element] - z)])


def angular_spec(params, scale=1.0, directory=Path(".")):
    """obdeect angular option and (kind, width in deg). A Lambertian cut off at the model width is
    a tabulated profile (cos theta), written to directory."""
    width = params["angular_width_deg"] * scale
    if params["angular"].lower() == "filledcone":
        return f"filled_cone:angle_deg={width:.10g}", ("filled_cone", width)
    if params["angular"].lower() == "gauss":
        return f"gauss:sigma_deg={width:.10g}", ("gauss", width)
    if params["angular"].lower() == "lambertian":
        angles = np.linspace(0.0, width, LAMBERTIAN_NODES)
        table = Path(directory).resolve() / f"lambertian-{width:.10g}deg.dat"
        np.savetxt(
            table, np.column_stack([angles, np.cos(np.radians(angles))]), fmt="%.12g"
        )
        return f"table:{table}", ("lambertian", width)
    raise ValueError(f"angular distribution {params['angular']} not supported")


def pulse_spec(params, decay_scale=1.0):
    """obdeect pulse option and the analytic parameters of the same rate."""
    shape = params["pulse_shape"].lower()
    values = params["pulse_values"]
    if shape == "gauss-exponential":
        sigma, tau = cm.gauss_exp_from_rise_fall(values[0], values[1])
        tau *= decay_scale
        return f"complex:flat_ns=0,gauss_rms_ns={sigma:.12g},decay_ns={tau:.12g}", (
            "gauss-exponential",
            sigma,
            tau,
        )
    if shape == "tophat":
        return f"tophat:width_ns={values[0]:.10g}", ("tophat", values[0], 0.0)
    if shape == "gauss":
        return f"gauss:sigma_ns={values[0]:.10g}", ("gauss", values[0], 0.0)
    raise ValueError(f"pulse shape {params['pulse_shape']} not supported")


# ----------------------------------------------------------------- obdeect runs


def flasher_argv(
    element,
    params,
    out,
    photons,
    events,
    camera_radius,
    angular,
    pulse,
    seed=SEED,
    extra=(),
):
    x, y, z = camera_frame_position(element, params)
    return cli.obdeect(
        "sources",
        "run",
        "flasher",
        type="dish",
        observation_level="2150",
        position=f"{x:.6f},{y:.6f},{z:.6f}",
        camera_radius=f"{camera_radius:g}",
        spectrum=f"fixed:wavelength_nm={params['wavelength_nm']:g}",
        angular=angular,
        pulse=pulse,
        photons=photons if isinstance(photons, list) else str(photons),
        events=None if events is None else str(events),
        seed=str(seed),
        o=str(out),
        extra=list(extra),
    )


def secondary_argv(element, params, out, photons, angular, pulse, seed=SEED):
    """obdeect secondary preset for SSFS-design: one flasher on the axis, fiducial radius 2 m so that the
    whole 25 deg cone reaches the target (sin alpha = 2 / 3.1084 gives 40 deg)."""
    z = float(params["position_primary_cm"][2]) / 100.0
    return cli.obdeect(
        "sources",
        "run",
        "flasher",
        type="secondary",
        observation_level="2150",
        flasher_offset="0",
        flasher_depth="0",
        flasher_inclination="0",
        mirror_camera_distance=f"{z:.6g}",
        fiducial_radius="2.0",
        fire="1",
        spectrum=f"fixed:wavelength_nm={params['wavelength_nm']:g}",
        angular=angular,
        pulse=pulse,
        photons=str(photons),
        events="1",
        seed=str(seed),
        o=str(out),
    )


def run_flasher(argv, log):
    common.command(argv, log)


def read_flasher(path, keys=("cx", "cy", "cz", "t", "w", "wavelength", "x", "y", "z")):
    counts, data = readers.read_native(path, keys=keys, require_events=False)
    return counts, data


def axis_of(element, params):
    """SSFS: -z (the secondary flasher points down, checked on its stream: max angle 25.0 deg).
    Dish: +z of the camera frame. Checked on the native streams: the emitted cone is
    centred on +z (maximum angle to z 11.0 deg for the 11 deg FlashCam cone at (20, 20, -50) cm),
    so the dish does not aim at the telescope axis from its lateral offset."""
    if element in SECONDARY_ELEMENTS:
        return np.array([0.0, 0.0, -1.0])
    del params
    return np.array([0.0, 0.0, 1.0])


def offset_from_axis(data, axis):
    """Cosine of the angle between the photon directions and the axis, per photon."""
    d = np.stack([data["cx"], data["cy"], data["cz"]], axis=1)
    return d @ axis


def read_emission(path, source):
    """Streaming read of a flasher stream: float32 columns cx, cy, cz, t (emission time), wavelength.

    The stream time is an arrival time at the camera plane; the emission time is the arrival time
    minus the path from the emission source to the photon's position divided by c (see emission_metrics).
    Records are processed one by one, so 1e7 photons do not need the full stream in memory.
    """
    from obdeect.stream import Reader

    cols = {"cx": [], "cy": [], "cz": [], "t": [], "wavelength": []}
    source = np.asarray(source, dtype=float)
    for record in Reader(str(path)):
        if record["type"] != "photons":
            continue
        c = dict(record["columns"])
        if "cz" not in c:
            c["cz"] = readers.downward_cz(
                np.asarray(c["cx"], float), np.asarray(c["cy"], float)
            )
        hit = np.stack(
            [
                np.asarray(c["x"], float),
                np.asarray(c["y"], float),
                np.asarray(c["z"], float),
            ],
            axis=1,
        )
        t_emit = np.asarray(c["t"], float) - cm.path_length_arrival_time(source, hit)
        cols["cx"].append(np.asarray(c["cx"], np.float32))
        cols["cy"].append(np.asarray(c["cy"], np.float32))
        cols["cz"].append(np.asarray(c["cz"], np.float32))
        cols["t"].append(t_emit.astype(np.float64))
        cols["wavelength"].append(np.asarray(c["wavelength"], np.float32))
    return {k: np.concatenate(v) if v else np.empty(0) for k, v in cols.items()}


# ----------------------------------------------------------------- analysis


def emission_metrics(element, params, data, angular, pulse_info, n_photons):
    """CAL-FL-01 metrics: KS tests, Holm, moments, wavelength."""
    from scipy import stats

    axis = axis_of(element, params)
    cosines = offset_from_axis(data, axis)
    u = cm.cos_to_u(cosines)
    kind, width = angular
    if kind == "filled_cone":
        u0 = 1.0 - math.cos(math.radians(width))
        ks_angle = stats.kstest(u / u0, lambda x: np.clip(x, 0, 1))
    elif kind == "lambertian":
        u0 = 1.0 - math.cos(math.radians(width))
        # Intensity cos theta = 1 - u per solid angle, up to u0.
        norm = u0 - u0**2 / 2.0
        ks_angle = stats.kstest(
            u, lambda x: (np.clip(x, 0, u0) * (1 - np.clip(x, 0, u0) / 2)) / norm
        )
    else:
        sigma = math.radians(width)
        ks_angle = stats.kstest(u, lambda x: cm.gauss_u_cdf(x, sigma))
    t = data["t"]  # emission times (read_emission)
    kind_p, sigma_p, tau_p = pulse_info
    # obdeect complex pulse: Gaussian(rms) plus exponential with the mean removed (leading edge at
    # mean - decay), so the emission-time mean is 0 and the EMG location is -tau.
    if kind_p == "tophat":
        ks_pulse = stats.kstest(t, lambda x: cm.tophat_cdf(x, sigma_p))
        mu_an, sd_an = 0.0, sigma_p / math.sqrt(12.0)
    else:
        loc = -tau_p
        ks_pulse = stats.kstest(
            t,
            lambda x: (
                cm.emg_cdf(x, loc, sigma_p, tau_p)
                if tau_p > 0
                else stats.norm.cdf(x, 0.0, sigma_p)
            ),
        )
        mu_an, sd_an = (
            cm.pulse_moments_emg(loc, sigma_p, tau_p) if tau_p > 0 else (0.0, sigma_p)
        )
    p_angle, p_pulse = float(ks_angle.pvalue), float(ks_pulse.pvalue)
    holm_min_p = cm.holm_min_adjusted_p([p_angle, p_pulse])
    mean_t, std_t = float(t.mean()), float(t.std(ddof=1))
    mean_dev = (mean_t - mu_an) / sd_an
    std_dev = (std_t - sd_an) / sd_an
    # Delta-method standard errors of the normalised moments (plan: moment margin 1e-3):
    # se(mean) = sigma/sqrt(N); se(std) = sqrt((m4 - s^4) / (4 s^2 N)) (m4 the fourth central moment).
    n_ev = t.size
    m4 = float(np.mean((t - mean_t) ** 4))
    se_mean = std_t / math.sqrt(n_ev) / sd_an
    se_std = math.sqrt(max(m4 - std_t**4, 0.0) / (4.0 * std_t**2 * n_ev)) / sd_an
    wl = data["wavelength"]
    wl_mean_dev = float(wl.mean()) - params["wavelength_nm"]
    wl_std = float(wl.std(ddof=1)) if wl.size > 1 else 0.0
    if kind in ("filled_cone", "lambertian"):
        mean_u_an = u0 / 2.0
        if kind == "lambertian":
            mean_u_an = (u0**2 / 2.0 - u0**3 / 3.0) / (u0 - u0**2 / 2.0)
        mean_u_dev = (float(u.mean()) - mean_u_an) / u0
        mean_u_se = float(u.std(ddof=1) / math.sqrt(u.size) / u0)
    else:
        # Gauss: mean u of the truncated Gaussian from the analytic cdf (median of u in units of u0).
        sigma_rad = math.radians(width)
        grid = np.linspace(0.0, 1.0 - math.cos(cm.gauss_theta_max(sigma_rad)), 400001)
        cdf = cm.gauss_u_cdf(grid, sigma_rad)
        mean_u_an = float(np.trapezoid(1.0 - cdf, grid))
        mean_u_dev = (float(u.mean()) - mean_u_an) / mean_u_an
        mean_u_se = float(u.std(ddof=1) / math.sqrt(u.size) / mean_u_an)
    return {
        "photons_written": int(data["t"].size),
        "photons_requested": int(n_photons),
        "photons_lost": int(n_photons - data["t"].size),
        "angular_ks_p": p_angle,
        "angular_ks_statistic": float(ks_angle.statistic),
        "pulse_ks_p": p_pulse,
        "pulse_ks_statistic": float(ks_pulse.statistic),
        "distribution_holm_min_p": holm_min_p,
        "pulse_mean_normalised_deviation": mean_dev,
        "pulse_mean_normalised_deviation_se": se_mean,
        "pulse_std_normalised_deviation": std_dev,
        "pulse_std_normalised_deviation_se": se_std,
        "angular_mean_u_normalised_deviation": mean_u_dev,
        "angular_mean_u_normalised_deviation_se": mean_u_se,
        "wavelength_mean_deviation_nm": wl_mean_dev,
        "wavelength_std_nm": wl_std,
        "analytic_pulse_mean_ns": mu_an,
        "analytic_pulse_std_ns": sd_an,
    }


def lightfront_metrics(element, params, data, half_range_rad=0.6, pixel_rad=0.02):
    """NC-REQ-07 / CAL-FL-12: 2-D Gaussian fit of the angle map and uniformity (CAL-FL-05)."""
    axis = axis_of(element, params)
    # Angle offsets in the plane perpendicular to the axis (axis is z for on-axis flashers).
    e1 = np.array([1.0, 0.0, 0.0])
    e2 = np.cross(axis, e1)
    d = np.stack([data["cx"], data["cy"], data["cz"]], axis=1)
    cosines = d @ axis
    keep = cosines > 0
    # Polar-angle offsets (theta cos phi, theta sin phi): the emission Gaussian is defined in theta.
    # The gnomonic cx/cz coordinates would bias sigma by sigma^2/3 (about 1.1 % at 11 deg).
    perp = d[keep] - cosines[keep, None] * axis[None, :]
    unit = perp / np.linalg.norm(perp, axis=1)[:, None]
    theta = np.arccos(np.clip(cosines[keep], -1.0, 1.0))
    tx = theta * (unit @ e1)
    ty = theta * (unit @ e2)
    edges = np.arange(-half_range_rad, half_range_rad + pixel_rad / 2, pixel_rad)
    counts, xe, ye = np.histogram2d(tx, ty, bins=[edges, edges])
    xc = 0.5 * (xe[1:] + xe[:-1])
    yc = 0.5 * (ye[1:] + ye[:-1])
    xg, yg = np.meshgrid(xc, yc)
    fit = cm.gauss2d_fit(xg.ravel(), yg.ravel(), counts.T.ravel())
    # Uniformity of the flat-field inside 3.4 deg (LST requirement, plan LST-CAL-01).
    radial = np.hypot(xg.ravel(), yg.ravel())
    inside = radial <= math.radians(3.4)
    rms_over_mean, mean_counts, n_pix = cm.uniformity(counts.T.ravel()[inside])
    model_sigma = math.radians(params["angular_width_deg"])
    return {
        "fit_sigma_model_relative_difference": fit["sigma"] / model_sigma - 1.0,
        "fit_sigma_model_relative_se": fit["sigma_error"] / model_sigma,
        "photons_in_map": int(counts.sum()),
        "fit_sigma_rad": fit["sigma"],
        "fit_sigma_error_rad": fit["sigma_error"],
        "fit_sigma_deg": math.degrees(fit["sigma"]),
        "fit_chi2_ndf": fit["chi2_ndf"],
        "fit_converged": int(fit["converged"]),
        "fit_centre_x_rad": fit["x0"],
        "fit_centre_y_rad": fit["y0"],
        "uniformity_rms_over_mean_3p4deg": rms_over_mean,
        "uniformity_mean_counts_3p4deg": mean_counts,
        "uniformity_pixels_3p4deg": n_pix,
        "uniformity_poisson_floor_3p4deg": cm.poisson_uniformity_floor(mean_counts)
        if mean_counts > 0
        else float("nan"),
    }


def photon_number_metrics(counts):
    rel, mean, n = cm.event_rms_over_mean(counts)
    return {
        "events": n,
        "event_photons_mean": mean,
        "event_rms_over_mean": rel,
    }


# --------------------------------------------------------------------- analysis modes


def _mode_emission(root, args):
    element = args.element
    params = element_parameters(element)
    # The injection changes what obdeect samples only; the analytic reference stays at the model values.
    _, ang_info = angular_spec(params, directory=root)
    _, pulse_info = pulse_spec(params)
    angular, _ = angular_spec(params, args.inject_cone_scale, root)
    pulse, _ = pulse_spec(params, args.inject_decay_scale)
    out = root / "emission.pst"
    log = root / "obdeect-emission.log"
    if element in SECONDARY_ELEMENTS:
        argv = secondary_argv(element, params, out, args.photons, angular, pulse)
    else:
        argv = flasher_argv(
            element,
            params,
            out,
            args.photons,
            1,
            CAMERA_RADIUS_EMISSION_M,
            angular,
            pulse,
        )
    run_flasher(argv, log)
    data = read_emission(out, emission_source(element, params))
    out.unlink(
        missing_ok=True
    )  # the stream is large; the statistics are in metrics.json
    metrics = emission_metrics(
        element, params, data, ang_info, pulse_info, args.photons
    )
    details = {
        "element": element,
        "reference_class": "analytic",
        "model_parameters": params,
        "angular_option": angular,
        "pulse_option": pulse,
        "analytic_pulse": pulse_info,
        "axis": axis_of(element, params).tolist(),
        "camera_radius_m": CAMERA_RADIUS_EMISSION_M,
        "seed": SEED,
        "gate": "Holm-adjusted KS p >= 0.001 (range); moments G-ANA 1e-3 (equivalence, delta-method se)",
        "injection": {
            "cone_scale": args.inject_cone_scale,
            "decay_scale": args.inject_decay_scale,
        },
    }
    return metrics, details


def _mode_lightfront(root, args):
    element = args.element
    params = element_parameters(element)
    angular, _ = angular_spec(params, directory=root)
    pulse, _ = pulse_spec(params)
    out = root / "lightfront.pst"
    log = root / "obdeect-lightfront.log"
    # Large target sphere so that the whole 0.6 rad map is written.
    run_flasher(
        flasher_argv(
            element,
            params,
            out,
            args.photons,
            1,
            CAMERA_RADIUS_EMISSION_M,
            angular,
            pulse,
        ),
        log,
    )
    _, data = read_flasher(out)
    metrics = lightfront_metrics(element, params, data)
    if not metrics["fit_converged"]:
        raise RuntimeError("2-D Gaussian fit of the light front did not converge")
    details = {
        "element": element,
        "reference_class": "measurement",
        "measured_sigma_rad": MEASURED_SIGMA_RAD,
        "measured_sigma_error_rad": MEASURED_SIGMA_ERR_RAD,
        "model_sigma_rad": math.radians(params["angular_width_deg"]),
        "record_reason": "light-front sigma and uniformity are measurement comparisons (class C); "
        "LightEmission/sim_telarray parity (G-EQ 0.5 %) needs the container",
        "map": {"half_range_rad": 0.6, "pixel_rad": 0.02},
        "seed": SEED,
    }
    return metrics, details


def _mode_photons(root, args):
    element = args.element
    params = element_parameters(element)
    angular, _ = angular_spec(params, directory=root)
    pulse, _ = pulse_spec(params)
    out = root / "photons.pst"
    log = root / "obdeect-photons.log"
    events = args.events
    run_flasher(
        flasher_argv(
            element,
            params,
            out,
            [args.photons_per_event] * events,
            None,
            CAMERA_RADIUS_EMISSION_M,
            angular,
            pulse,
        ),
        log,
    )
    counts, _ = read_flasher(out, keys=("t",))
    counts = np.asarray(counts, dtype=float)
    if args.inject_var_rel > 0:
        rng = np.random.default_rng(SEED)
        counts = counts * (1.0 + args.inject_var_rel * rng.standard_normal(counts.size))
    metrics = photon_number_metrics(counts)
    metrics["model_var_photons"] = params["var_photons"]
    details = {
        "element": element,
        "reference_class": "analytic",
        "model_var_photons": params["var_photons"],
        "photons_per_event_requested": args.photons_per_event,
        "events": events,
        "note": "model var_photons 0: no event-to-event photon-number fluctuation; the spread is the "
        "geometric acceptance (binomial) of the target sphere",
        "injection_var_rel": args.inject_var_rel,
    }
    return metrics, details


def _mode_uniformity(root, args):
    """LST-CAL-01 / CAL-FL-05 for the LST CaliBox: pixel map of the flat-field photons with 0.1 deg
    pixels (LST pixel size) inside 3.4 deg. The map is flat-field-free (no QE or gain), so the RMS/mean
    is compared with the Poisson floor 1/sqrt(mean counts); the measured < 1 % and the requirement
    <= 2 % are recorded (plan LST-CAL-01)."""
    element = args.element
    params = element_parameters(element)
    angular, _ = angular_spec(params, directory=root)
    pulse, _ = pulse_spec(params)
    out = root / "uniformity.pst"
    run_flasher(
        flasher_argv(
            element,
            params,
            out,
            args.photons,
            1,
            CAMERA_RADIUS_EMISSION_M,
            angular,
            pulse,
        ),
        root / "obdeect-uniformity.log",
    )
    data = read_emission(out, emission_source(element, params))
    out.unlink(missing_ok=True)
    axis = axis_of(element, params)
    cz = data["cz"].astype(float)
    tx = data["cx"].astype(float) / cz
    ty = data["cy"].astype(float) / cz
    pixel = math.radians(0.1)
    half = math.radians(3.4)
    edges = np.arange(-half, half + pixel / 2, pixel)
    counts, _, _ = np.histogram2d(tx, ty, bins=[edges, edges])
    centres = 0.5 * (edges[1:] + edges[:-1])
    xg, yg = np.meshgrid(centres, centres, indexing="ij")
    radius = np.hypot(xg, yg)
    cone = math.radians(2.5)
    inside_cone = counts[radius <= cone - pixel]
    inside_34 = counts[radius <= half]
    rms_cone, mean_cone, n_cone = cm.uniformity(inside_cone)
    rms_34, mean_34, n_34 = cm.uniformity(inside_34)
    metrics = {
        "photons": int(data["cz"].size),
        "pixels_inside_2p5deg": int(n_cone),
        "uniformity_rms_over_mean_2p5deg": rms_cone,
        "poisson_floor_2p5deg": cm.poisson_uniformity_floor(mean_cone),
        "uniformity_rms_over_mean_3p4deg": rms_34,
        "poisson_floor_3p4deg": cm.poisson_uniformity_floor(mean_34)
        if mean_34 > 0
        else float("nan"),
        "pixels_inside_3p4deg": int(n_34),
        "fraction_pixels_empty_3p4deg": float(np.mean(inside_34 == 0)),
    }
    details = {
        "reference_class": "measurement",
        "element": element,
        "axis": axis.tolist(),
        "pixel_deg": 0.1,
        "record_reason": "LST-CAL-01 (CaliBox pe uniformity, requirement <= 2 %, measured < 1 % within 3.4 deg): "
        "the photon map has no QE/gain flat-field, and the emitted cone (2.5 deg) lies inside 3.4 deg, so the "
        "3.4 deg value includes empty pixels at the cone edge; both values and the Poisson floor are recorded. "
        "Pe uniformity with sim_telarray (G-EQ 0.5 %) needs the camera stage.",
        "seed": SEED,
    }
    return metrics, details


#: Telescope and site that carry each dish flasher (CAL-FL-14).
BLOCKED_TELESCOPES = {
    "LSFN-design": ("LSTN-01", "North"),
    "MSFx-NectarCam": ("MSTN-02", "North"),
    "MSFx-FlashCam": ("MSTS-02", "South"),
}


def _mode_blocked(root, args):
    """CAL-FL-14: fraction of the flasher light removed by the telescope obscurers.

    Runs the simtools flasher stage (flasher_stream: light traced through the telescope obscurers, mirrors
    bypassed) for the dish flasher args.element at its model position, 8.0.0 model, and compares the photons
    written at the camera plane with the photons emitted. The projected-area reference (G-ANA) needs the
    obscurer geometry of the model, which the stage does not export: the value is recorded, not gated."""
    import subprocess
    import sys

    telescope, site = BLOCKED_TELESCOPES[args.element]
    params = element_parameters(args.element)
    photons = args.photons
    request = {
        "position_m": [v / 100.0 for v in params["position_primary_cm"]],
        "camera_radius_m": 1.2,
        "events": [1],
        "photons": [photons],
        "wavelength_nm": params["wavelength_nm"],
        "angular": {
            "shape": params["angular"],
            "width_deg": params["angular_width_deg"],
        },
        "pulse": {"shape": "Gauss-Exponential", "width_ns": 0.4, "decay_ns": 1.59},
        "observation_level_m": 2150.0,
        "telescope": telescope,
        "site": site,
        "model_version": "8.0.0",
        "run_number": 1,
        "seed": SEED,
        "instrument_seed": 1,
        "emission_altitude_m": None,
    }
    request_file = root / "request.json"
    request_file.write_text(json.dumps(request), encoding="utf-8")
    out = root / "blocked.pst"
    log = root / "simtools-flasher.log"
    models_parent = common.models_root().parent
    with log.open("wb") as handle:
        proc = subprocess.run(
            [
                sys.executable,
                "-m",
                "simtools.simulation_software.flasher_stream",
                "--request",
                str(request_file),
                "--output",
                str(out),
                "--output-path",
                str(root / "work"),
                "--simulation-models-path",
                str(models_parent),
            ],
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if proc.returncode:
        raise RuntimeError(
            f"simtools flasher_stream exited {proc.returncode}; see {log}"
        )
    counts, _ = readers.read_native(out, keys=("w",), require_events=False)
    written = float(sum(counts))
    fraction_written = written / photons
    metrics = {
        "photons_emitted": photons,
        "photons_written": written,
        "written_fraction": fraction_written,
        "blocked_fraction": 1.0 - fraction_written,
    }
    details = {
        "reference_class": "analytic",
        "record_reason": "CAL-FL-14: blocked fraction by the camera body and obscurers from the dish centre. "
        "The projected-area reference (G-ANA) needs the obscurer geometry of the 8.0.0 LST model, which the "
        "flasher stage does not export; the value is recorded and the comparison is open. The camera-window "
        "acceptance is not the same as the stage's acceptance (stage writes almost all photons).",
        "request": request,
        "telescope": telescope,
        "model_version": "8.0.0",
        "seed": SEED,
    }
    return metrics, details


def _jsonable(values):
    """List of floats with NaN (empty bins) as None, for the strict JSON writer."""
    return [
        None if not np.isfinite(v) else float(v)
        for v in np.asarray(values, dtype=float)
    ]


def _verdict_rows(values, se):
    """Rows for gates.worst_by_verdict. An empty bin (NaN) enters as None, which is UNDERPOWERED."""
    rows = []
    for index, (value, error) in enumerate(zip(values, se)):
        rows.append(
            {
                "bin": index,
                "value": float(value) if np.isfinite(value) else None,
                "se": float(error) if np.isfinite(error) else None,
            }
        )
    return rows


def _ring_sums(chunks, edges):
    """Photon count, weight and squared-weight sums per radial ring, and radius and time of the
    selected photons. chunks: dicts of x, y (m), w, t (ns) and ok (photons of the time comparison);
    one chunk is held at a time."""
    total, counts, squares, radius, times = 0.0, 0.0, 0.0, [np.empty(0)], [np.empty(0)]
    for chunk in chunks:
        r = np.hypot(chunk["x"], chunk["y"])
        w = np.asarray(chunk["w"], dtype=float)
        total += float(np.sum(w))
        counts += np.histogram(r, bins=edges, weights=w)[0]
        squares += np.histogram(r, bins=edges, weights=w**2)[0]
        keep = chunk["ok"] & (r >= edges[0]) & (r < edges[-1])
        radius.append(r[keep])
        times.append(np.asarray(chunk["t"], dtype=float)[keep])
    area = math.pi * np.diff(edges**2)
    mean, error = cm.time_vs_radius(
        np.concatenate(radius), np.concatenate(times), edges
    )
    return total, counts / area, np.sqrt(squares) / area, mean, error


def map_comparison(native, ref, edges, margin=0.005, time_margin=0.05):
    """Density and arrival-time maps per radial ring of native and reference photons (CAL-FL-02/03).

    native, ref: photon chunks (see _ring_sums). Density per ring: Poisson errors; time per ring:
    standard error of the mean. The gated values are the rings with the worst verdict
    (gates.worst_by_verdict) against the margins of the case. Underpowered rings are not dropped.
    """
    edges = np.asarray(edges, dtype=float)
    n_total, rad_n, err_n, t_n, t_err_n = _ring_sums(native, edges)
    r_total, rad_r, err_r, t_r, t_err_r = _ring_sums(ref, edges)
    diff, se = cm.ratio_equivalence_inputs(rad_n, rad_r, err_n, err_r)
    t_diff = t_n - t_r
    t_se = np.sqrt(t_err_n**2 + t_err_r**2)
    radial_worst = gates.worst_by_verdict(_verdict_rows(diff, se), margin)
    time_worst = gates.worst_by_verdict(_verdict_rows(t_diff, t_se), time_margin)
    metrics = {
        "radial_bins": int(diff.size),
        "radial_worst_bin": int(radial_worst["bin"]),
        "radial_worst_difference": radial_worst["value"],
        "radial_worst_difference_se": radial_worst["se"],
        "time_worst_bin": int(time_worst["bin"]),
        "time_worst_difference_ns": time_worst["value"],
        "time_worst_difference_se_ns": time_worst["se"],
        "native_photons": n_total,
        "reference_photons": r_total,
    }
    details = {
        "reference_class": "lightemission (ff-1m or ff-gct)",
        "configuration": "source_camera flasher-dish or flasher-secondary (LightEmission defaults)",
        "margin": margin,
        "time_margin_ns": time_margin,
        "edges_m": edges.tolist(),
        "native_density": _jsonable(rad_n),
        "reference_density": _jsonable(rad_r),
        "relative_difference": _jsonable(diff),
        "relative_difference_se": _jsonable(se),
        "time_difference_ns": _jsonable(t_diff),
        "time_difference_se_ns": _jsonable(t_se),
    }
    return metrics, details


def _native_chunks(path):
    """Photon records of an obdeect stream as float64 columns (as readers.read_native)."""
    from obdeect.stream import Reader

    events = 0
    for record in Reader(str(path)):
        events += record["type"] == "event"
        if record["type"] != "photons":
            continue
        if not events:
            raise ValueError("photon stream has photons before its first event")
        columns = record["columns"]
        chunk = {
            key: np.asarray(columns[key], dtype=np.float64)
            for key in ("x", "y", "z", "cx", "cy", "cz", "t", "w")
            if key in columns
        }
        if "cz" not in chunk:
            chunk["cz"] = readers.downward_cz(chunk["cx"], chunk["cy"])
        chunk.setdefault("z", np.zeros(len(chunk["w"])))
        yield chunk


def _reference_chunks(path):
    """Photon bunches of an EventIO IACT file, one array at a time (as readers.read_iact)."""
    from eventio.iact import IACTFile

    with IACTFile(str(path)) as stream:
        for event in stream:
            for bunches in event.photon_bunches.values():
                x, y, cx, cy, t, w = (
                    np.asarray(bunches[name], dtype=np.float64)
                    for name in ("x", "y", "cx", "cy", "time", "photons")
                )
                x, y = x * 0.01, y * 0.01  # cm -> m
                yield {
                    "x": x,
                    "y": y,
                    "cz": readers.downward_cz(cx, cy),
                    "t": t + float(event.time_offset),
                    "w": w,
                    # distance from the telescope axis [cm], for the camera acceptance cut
                    "r": 100.0 * np.hypot(x, y),
                }


def _with_photons(argv, photons):
    """argv with the value after --photons replaced (appended when the command has no --photons)."""
    argv = list(argv)
    if "--photons" in argv:
        argv[argv.index("--photons") + 1] = str(photons)
    else:
        argv += ["--photons", str(photons)]
    return argv


def element_map_spec(element, photons, directory, events=20):
    """Native and ff-1m commands of the flasher-dish comparison with the element's own geometry:
    position, wavelength and angular distribution of model 8.0.0 (CAL-FL-02 / CAL-FL-03)."""
    params = element_parameters(element)
    x, y, z = camera_frame_position(element, params)
    distance = -z
    angular, (kind, width) = angular_spec(params, directory=directory)
    if kind == "lambertian":
        # both programs read the same cos(theta) table
        distribution = angular.split(":", 1)[1]
    else:
        token = {"filled_cone": "filledcone", "gauss": "gauss"}[kind]
        distribution = f"{token}:{width:g}"
    return {
        "native": cli.obdeect(
            "sources",
            "run",
            "flasher",
            type="dish",
            observation_level="2150",
            emission_altitude=f"{2150 + distance:.4f}",
            seed="1",
            atmosphere_id="1",
            position=f"{x:.6f},{y:.6f},{z:.6f}",
            camera_radius="1.2",
            spectrum=f"fixed:wavelength_nm={params['wavelength_nm']:g}",
            angular=angular,
            photons=str(photons),
            events=str(events),
        ),
        "reference": [
            "ff-1m",
            "--events",
            str(events),
            "--photons",
            str(photons),
            "--distance",
            f"{100 * distance:.4f}",
            "--xy",
            f"{100 * x:.4f},{100 * y:.4f}",
            "--spectrum",
            f"{params['wavelength_nm']:g}",
            "--angular-distribution",
            distribution,
        ],
        "time_correction": "none",
    }


def _mode_map(root, args):
    """CAL-FL-02 / CAL-FL-03: photon density and arrival-time maps at the camera plane vs LightEmission ff-1m.

    The native and the reference use the configuration of the existing dish-flasher case (source_camera,
    'flasher-dish': flasher 16 m in front of the plane, ff-1m with its defaults, -I configuration), so
    the reference program is run exactly as there. Density per radial ring and per azimuthal sector
    (Poisson errors) and the arrival time per radial ring are compared. G-EQ 0.5 % per radial bin and
    0.05 ns per ring; a bin fails when its 90 % interval is not inside the margin (plan G-EQ rule).
    Requires LightEmission (ff-1m) and is run in the container."""
    from obdeect_validation.adapters import source_camera as sc

    # Dish (ff-1m) for the LST/MST CaliBox flashers; secondary (ff-gct) for SSFS-design (CAL-FL-09).
    spec = sc.CASES[
        "flasher-secondary" if args.element in SECONDARY_ELEMENTS else "flasher-dish"
    ]
    if args.element_geometry:
        spec = element_map_spec(args.element, args.photons, root)
    elif args.photons is not None:
        # --photons overrides the case photon count of both the native and the reference run.
        spec = {
            **spec,
            "native": _with_photons(spec["native"], args.photons),
            "reference": _with_photons(spec["reference"], args.photons),
        }
    native_out = root / "native.gst"
    reference_out = root / "reference.dat.gz"
    common.command([*spec["native"], "-o", native_out], root / "native.log")
    common.command(
        [*sc._reference_argv(spec["reference"], root), "-o", reference_out],
        root / "reference.log",
    )
    empty = {k: np.empty(0) for k in ("x", "y", "z", "cx", "cy", "cz", "t", "w", "r")}

    def times(native, ref):
        """Times and photon selections as the stage-1 metrics of the case compare them."""
        if "time_model" in spec:
            return sc.ff_gct_times(native, ref)[:3]
        return sc.emission_times(native, ref, spec["time_correction"])[:3]

    def native_chunks():
        for chunk in _native_chunks(native_out):
            if args.element in SECONDARY_ELEMENTS:
                # The secondary stream stores emission points; ff-gct writes impacts on the plane
                # z = 0: project the native photons there along their direction.
                with np.errstate(divide="ignore", invalid="ignore"):
                    step = -chunk["z"] / chunk["cz"]
                chunk["x"] = chunk["x"] + step * chunk["cx"]
                chunk["y"] = chunk["y"] + step * chunk["cy"]
            t, ok, _ = times(chunk, empty)
            yield {**chunk, "t": np.asarray(t, dtype=float), "ok": ok}

    def reference_chunks():
        for chunk in _reference_chunks(reference_out):
            yield {**chunk, "ok": times(empty, chunk)[2]}

    return map_comparison(
        native_chunks(),
        reference_chunks(),
        np.linspace(0.0, args.map_radius_m, args.bins + 1),
        margin=args.radial_margin,
        time_margin=args.time_margin,
    )


def _mode_beamfit(root, args):
    """CAL-FL-13: SST M2 flasher (SSFS-design via the secondary preset) beam pattern, fitted with a smooth
    2-D Gaussian in the polar-angle plane (lightfront_metrics on the secondary emission, axis -z).
    The emission is a filled cone of 25 deg, which a Gaussian does not describe exactly: the fit residual
    (chi2/ndf) and the fitted width are recorded. The G-EQ 0.5 % on the fit parameters between tools needs
    the sim_telarray/RIX beam (container), not gated here."""
    element = "SSFS-design"
    params = element_parameters(element)
    angular, _ = angular_spec(params, directory=root)
    pulse, _ = pulse_spec(params)
    out = root / "beam.pst"
    run_flasher(
        secondary_argv(element, params, out, args.photons, angular, pulse),
        root / "obdeect-beam.log",
    )
    data = read_emission(out, emission_source(element, params))
    out.unlink(missing_ok=True)
    metrics = lightfront_metrics(element, params, data)
    metrics["fit_sigma_over_cone_half_angle"] = (
        metrics["fit_sigma_deg"] / params["angular_width_deg"]
    )
    details = {
        "element": element,
        "reference_class": "measurement (RIX 53733 beam fit)",
        "record_reason": "CAL-FL-13: smooth 2-D fit of the M2 flasher beam; the 25 deg filled cone is not "
        "Gaussian, so chi2/ndf and the width are recorded. G-EQ 0.5 % on the fit parameters between "
        "obdeect and sim_telarray needs the camera-stage beam (container).",
        "seed": SEED,
    }
    return metrics, details


MODES = {
    "emission": _mode_emission,
    "lightfront": _mode_lightfront,
    "photons": _mode_photons,
    "uniformity": _mode_uniformity,
    "blocked": _mode_blocked,
    "map": _mode_map,
    "beamfit": _mode_beamfit,
}


def analyse(root: Path, args):
    # --photons has no default in the parser: map mode uses the case count when it is absent, the other
    # modes use EVENT_PHOTONS.
    if args.photons is None and args.mode != "map":
        args.photons = EVENT_PHOTONS
    return MODES[args.mode](root, args)


def _add_arguments(parser):
    parser.add_argument("mode", choices=sorted(MODES))
    parser.add_argument("element", nargs="?", default="LSFN-design", choices=ELEMENTS)
    parser.add_argument(
        "--photons",
        type=lambda text: int(text) if text else None,
        default=None,
        help=f"photons per run (default {EVENT_PHOTONS}; map: the case count)",
    )
    parser.add_argument("--photons-per-event", type=int, default=2000)
    parser.add_argument("--events", type=int, default=1000)
    parser.add_argument("--inject-cone-scale", type=float, default=1.0)
    parser.add_argument("--inject-decay-scale", type=float, default=1.0)
    parser.add_argument("--inject-var-rel", type=float, default=0.0)
    parser.add_argument(
        "--element-geometry",
        action="store_true",
        help="map: flasher position, wavelength and angular distribution of the element",
    )
    parser.add_argument("--map-radius-m", type=float, default=1.0)
    parser.add_argument("--bins", type=int, default=10)
    parser.add_argument("--radial-margin", type=float, default=0.005)
    parser.add_argument("--time-margin", type=float, default=0.05)


def main():
    common.results_main(analyse, __doc__.splitlines()[0], add_arguments=_add_arguments)


if __name__ == "__main__":
    main()
