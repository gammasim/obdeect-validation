"""Optics gap checks (package optics-gaps): obdeect-side observables of the optics plan items without a case.

Checks (``--check``; plan IDs in the case names):
  psf-cumulative   cumulative PSF on axis, LSTN-01 (LST-OPT-04; LST-1 curve not digitised, record only)
  single-facet-2f  single facet, point source and focal plane at 2f, D80 for 10 facets (LST-OPT-05, MST-OPT-06)
  chain            wavelength transmission chain per 20 nm bin at 0/1/2 deg (LST-OPT-07, MST-OPT-08)
  arrival-time     photon arrival-time RMS and mean delay vs off-axis (LST-OPT-08, MST-OPT-05, MST-REQ-03, SST-OPT-08)
  incidence        incidence-angle statistics over the FoV on focal plane, M1, M2 (LST-OPT-10, MST-OPT-09, SST-OPT-04)
  reflectivity     mirror reflectivity mean 300-550 nm per MST site (MST-OPT-12)
  structure        explicit telescope structure present in the compiled model (MST-OPT-04)
  loss-reasons     photon status counts of the SST optics (SST-OPT-06)
  d68              D68 and D80 about the centroid and about the optimised centre (SST-REQ-08)
  detected         Cherenkov-weighted fraction of photons reaching the focal surface, 300-550 nm (SST-REQ-02)
  efficiency       Cherenkov-weighted total optical-camera efficiency 300-550 nm (LST-REQ-01, FC-REQ-01)

Reference classes: analytic (chain, incidence and reflectivity table checks against the model
tables) and record-only observations. Every sim_telarray comparison (G-EQ, G-DIST) is not run by
these checks; see docs/plan-optics-gaps.md. The pure functions do not need obdeect and are unit-tested
in tests/test_optics_details.py.
"""

from __future__ import annotations

import copy
import math
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common
from obdeect_validation.adapters import import_checks as ic

MODEL_VERSION = "8.0.0"
#: Full field of view diameters [deg] of the 8.0.0 cameras (lst.md, mst-nectarcam/flashcam, sst.md).
FOV_DIAMETER_DEG = {
    "LSTN-01": 4.327,
    "MSTN-02": 7.703,
    "MSTS-02": 7.501,
    "SSTS-01": 8.8,
}
#: Effective focal length of SSTS-01 [cm] (sst.md, SST-OPT-02 model value).
SST_FLEN_CM = 215.191
#: Chain tables are read from the telescope's own files (camera filter, quantum efficiency, light guide).
CHAIN_TABLES = (
    "camera_filter",
    "quantum_efficiency",
    "lightguide_efficiency_vs_incidence_angle",
)
#: Measured MST reflectivity means 300-550 nm [fraction] (sources.md, MST-OPT-12); site mapping unconfirmed.
MEASURED_REFLECTIVITY = {"MLT": 0.886, "KPS1": 0.914}
#: LST focal-plane incidence reference [deg] (obdeect docs/ray-tracing/limitations.md) and SST filter mean (sst.md).
LST_INCIDENCE_REF_DEG = 16.0
SST_FILTER_INCIDENCE_REF_DEG = 44.0
#: Recorded requirement and reference values (record only).
TOTAL_EFFICIENCY_REF = {"LSTN-01": 0.513, "MSTS-02": 0.510}
DETECTED_FRACTION_REF = 0.40
N_PHOTONS = 100_000
N_PHOTONS_FAST = 20_000
GOLDEN_ANGLE = math.pi * (3.0 - math.sqrt(5.0))

NOT_IMPLEMENTED = {
    "MST-OPT-07": "84/86/88/90 facet lists are not in 8.0.0 (one MST mirror list per design); no trend can be traced",
    "SST-OPT-09": "the 8.0.0 SST primary is one asphere without segment poses; no native misalignment to perturb",
    "MST-OPT-04 explicit mode": "no telescope_structure in 8.0.0 (structure flag False); lost-photon map has no structure to map",
    "sim_telarray side": "all sim_telarray comparisons (G-EQ, G-DIST) are not run in this package",
}


class AdapterError(ValueError):
    """Invalid check configuration."""


# ---------------------------------------------------------------- pure analysis functions


def direction(off_x_deg: float, off_y_deg: float) -> tuple[float, float, float]:
    """Unit vector towards a source at the given off-axis offsets (sines of the offsets, +z optical axis)."""
    sx = math.sin(math.radians(off_x_deg))
    sy = math.sin(math.radians(off_y_deg))
    return (sx, sy, math.sqrt(max(1e-12, 1.0 - sx * sx - sy * sy)))


def vogel_offsets(radius_deg: float, count: int) -> list[tuple[float, float]]:
    """Points spread uniformly over a disc (Vogel spiral); an equal-area FoV sample."""
    if count < 1 or radius_deg <= 0:
        raise AdapterError("count and radius must be positive")
    points = []
    for i in range(count):
        r = radius_deg * math.sqrt((i + 0.5) / count)
        theta = i * GOLDEN_ANGLE
        points.append((r * math.cos(theta), r * math.sin(theta)))
    return points


def cumulative_fraction(x, y, radii) -> np.ndarray:
    """Fraction of photons within each radius of their (unweighted) centroid."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size == 0:
        raise AdapterError("no photons for the containment curve")
    r = np.hypot(x - x.mean(), y - y.mean())
    return np.array([np.mean(r <= float(radius)) for radius in radii])


def radius_about(
    x, y, fraction: float, centre: tuple[float, float], weights=None
) -> float:
    """Radius (same units as x) about a fixed centre containing ``fraction`` of the photons."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if not 0.0 < fraction <= 1.0 or x.size == 0:
        raise AdapterError("fraction must be in (0, 1] and photons must exist")
    r = np.hypot(x - centre[0], y - centre[1])
    w = np.ones_like(r) if weights is None else np.asarray(weights, dtype=float)
    order = np.argsort(r)
    cumulative = np.cumsum(w[order])
    index = min(int(np.searchsorted(cumulative, fraction * cumulative[-1])), len(r) - 1)
    return float(r[order][index])


def optimised_centre_radius(x, y, fraction: float, iterations: int = 4, grid: int = 21):
    """Smallest radius containing ``fraction`` of the photons over the centre position.

    Grid search around the centroid, refined ``iterations`` times. Returns (radius, (cx, cy)).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = x.size
    if n == 0:
        raise AdapterError("no photons")
    k = max(1, math.ceil(fraction * n))
    centre = (float(x.mean()), float(y.mean()))
    span = radius_about(x, y, fraction, centre)
    best_radius, best_centre = math.inf, centre
    for _ in range(iterations):
        axis_x = np.linspace(centre[0] - span, centre[0] + span, grid)
        axis_y = np.linspace(centre[1] - span, centre[1] + span, grid)
        for cx in axis_x:
            for cy in axis_y:
                d = np.hypot(x - cx, y - cy)
                radius = float(np.partition(d, k - 1)[k - 1])
                if radius < best_radius:
                    best_radius, best_centre = radius, (float(cx), float(cy))
        centre = best_centre
        span = 2.0 * span / (grid - 1)
    return best_radius, best_centre


def time_summary(times_ns) -> dict[str, float]:
    """RMS (ns) and mean (ns) of the arrival times of the detected photons."""
    t = np.asarray(times_ns, dtype=float)
    if t.size < 2:
        raise AdapterError("at least two arrival times are needed")
    return {"rms_ns": float(np.std(t)), "mean_ns": float(np.mean(t)), "n": int(t.size)}


def angle_summary(angles_deg) -> dict[str, float]:
    """Mean and RMS of incidence angles [deg]."""
    a = np.asarray(angles_deg, dtype=float)
    a = a[np.isfinite(a)]
    if a.size == 0:
        raise AdapterError("no incidence angles")
    return {
        "mean_deg": float(np.mean(a)),
        "rms_deg": float(np.std(a)),
        "n": int(a.size),
    }


def status_fractions(status, names) -> dict[str, float]:
    """Fraction of photons with each status name (names indexed as the status codes)."""
    s = np.asarray(status)
    total = max(1, s.size)
    return {
        name: float(np.count_nonzero(s == i)) / total for i, name in enumerate(names)
    }


def reflectivity_mean(
    wavelength_min_nm: float, step_nm: float, values, lo_nm: float, hi_nm: float
) -> float:
    """Mean of a reflectivity table (first incidence column) over lo..hi nm on its own grid."""
    v = np.asarray([row[0] for row in values], dtype=float)
    wl = wavelength_min_nm + step_nm * np.arange(v.size)
    selected = v[(wl >= lo_nm) & (wl <= hi_nm)]
    if selected.size == 0:
        raise AdapterError("no table points in the wavelength range")
    return float(np.mean(selected))


def cherenkov_weight(wavelength_nm):
    """Cherenkov photon density per wavelength interval, dN/dlambda proportional to 1/lambda^2."""
    wl = np.asarray(wavelength_nm, dtype=float)
    return 1.0 / (wl * wl)


def chain_efficiency(optics, filter_t, qe, lightguide) -> np.ndarray:
    """Product of the optics efficiency and the camera chain factors (all arrays of one shape)."""
    return (
        np.asarray(optics, dtype=float)
        * np.asarray(filter_t)
        * np.asarray(qe)
        * np.asarray(lightguide)
    )


def total_efficiency(wavelength_nm, efficiency) -> float:
    """Cherenkov-weighted mean efficiency over the wavelengths."""
    w = cherenkov_weight(wavelength_nm)
    return float(np.sum(w * np.asarray(efficiency, dtype=float)) / np.sum(w))


def single_facet_document(document: dict, facet: dict, plane_z_m: float) -> dict:
    """Document of one facet at the vertex with its own curvature, focal plane at plane_z_m.

    The facet normal is +z; the point source and the focal plane are both at 2f = R (centre of
    curvature), so the image is aberration-free and the spot is set by the mirror scatter.
    """
    from obdeect.ray_tracing.hashing import model_hash

    d = copy.deepcopy(document)
    f = copy.deepcopy(facet)
    f.update(
        centre_m=[0.0, 0.0, 0.0],
        normal=[0.0, 0.0, 1.0],
        tangent=[1.0, 0.0, 0.0],
        map_tangent=[0.0, 1.0, 0.0],
    )
    radius = float(facet["radius_of_curvature_m"])
    d["optics"]["primary"]["facets"] = [f]
    d["optics"]["primary"]["vertex_z_m"] = 0.0
    d["optics"]["obscurers"] = []
    d["optics"]["secondary"] = None
    d["optics"]["secondary_blocks_incoming"] = False
    d["optics"]["focal_surface"] = {"id": 999, "plane_z_m": float(plane_z_m)}
    if "axes_offset_m" in d["optics"]:
        d["optics"]["axes_offset_m"] = [0.0, 0.0, 0.0]
    diameter = float(facet.get("diameter_m", 1.0))
    d["sampling"] = {
        "disk_radius_m": max(0.9, diameter),
        "disk_z_m": 0.0,
        "start_z_m": 2.0 * radius + 1.0,
    }
    d["sha256"] = model_hash(d)
    return d


def read_imaging_list(lines) -> dict[str, np.ndarray]:
    """Photons of a sim_telarray imaging (ray-tracing photon) list.

    Column 2 is the pixel hit (-1 if none), column 8 the arrival time at the pixel entrance plane
    [ns] (both as in the list header, 1-based). Comment lines are skipped. Returns the times of the
    photons that reach a pixel and their positions (cm) in the entrance plane (columns 3 and 4).
    """
    pixel, time, x, y = [], [], [], []
    for line in lines:
        text = line.strip()
        if not text or text.startswith("#"):
            continue
        words = text.split()
        if len(words) < 8:
            continue
        if int(words[1]) < 0:
            continue
        pixel.append(int(words[1]))
        x.append(float(words[2]))
        y.append(float(words[3]))
        time.append(float(words[7]))
    return {
        "pixel": np.asarray(pixel, dtype=int),
        "x_cm": np.asarray(x, dtype=float),
        "y_cm": np.asarray(y, dtype=float),
        "time_ns": np.asarray(time, dtype=float),
    }


def arrival_comparison(obd: dict[str, dict], sim: dict[str, dict]) -> dict[str, float]:
    """Relative RMS difference and mean-delay difference (ns) per offset, obdeect minus sim_telarray.

    obd and sim map an offset label to time_summary() results. Delays are measured from each
    tool's on-axis mean, so the unknown time origins cancel.
    """
    out: dict[str, float] = {}
    base_obd = obd["0deg"]["mean_ns"]
    base_sim = sim["0deg"]["mean_ns"]
    for label in obd:
        if label not in sim:
            raise AdapterError(f"offset {label} missing in the sim_telarray summary")
        out[f"rms_rel_{label}"] = obd[label]["rms_ns"] / sim[label]["rms_ns"] - 1.0
        out[f"delay_diff_{label}_ns"] = (obd[label]["mean_ns"] - base_obd) - (
            sim[label]["mean_ns"] - base_sim
        )
    return out


# ---------------------------------------------------------------- obdeect execution


def compile_model(name: str, root: Path):
    """OpticalModel of a telescope (8.0.0), compiled from the simulation-models parameter files."""
    from obdeect.ray_tracing import OpticalModel

    return OpticalModel(ic.compile_model(name, root))


def trace(
    model,
    n: int,
    seed: int,
    off_x: float = 0.0,
    off_y: float = 0.0,
    wavelength_nm: float = 400.0,
    distance_m: float = math.inf,
    apply_responses: bool = True,
):
    """Star photons traced through the model; returns the result arrays."""
    photons = model.star_photons(
        n,
        seed=seed,
        towards_source=direction(off_x, off_y),
        distance_m=distance_m,
        wavelength_nm=wavelength_nm,
    )
    return model.trace(photons, seed=seed + 1, apply_responses=apply_responses)


def detected_mask(out) -> np.ndarray:
    from obdeect.ray_tracing import DETECTED

    return out["status"] == DETECTED


def chain_tables(name: str, root: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """(x, y) of the 1-D camera chain tables: wavelength -> transmission/efficiency, angle -> light guide.

    Two-dimensional tables (wavelength x incidence angle, as the SST camera filter) are refused:
    the chain checks are not defined for them in this package.
    """
    files = ic.load_telescope(name, root)["files"]
    tables = {}
    for key in CHAIN_TABLES:
        if key not in files:
            raise AdapterError(f"{name}: table {key} not in the model parameters")
        columns = ic.read_ecsv(files[key])
        names = list(columns)
        if (
            key != "lightguide_efficiency_vs_incidence_angle"
            and "incidence_angle" in names
        ):
            raise AdapterError(
                f"{name}: {key} is two-dimensional (wavelength x angle); not supported"
            )
        value = "transmission" if "transmission" in names else "efficiency"
        tables[key] = (
            np.asarray(columns[names[0]], float),
            np.asarray(columns[value], float),
        )
    return tables


def aperture_area_m2(document: dict) -> float:
    """Projected aperture [m2]: hexagon areas of the facets (flat-to-flat diameter), or the asphere disc."""
    from obdeect_validation.adapters.import_checks import hexagon_area

    primary = document["optics"]["primary"]
    if primary.get("facets"):
        return float(sum(hexagon_area(f["diameter_m"]) for f in primary["facets"]))
    asphere = document["optics"]["primary"].get("asphere") or document["optics"].get(
        "primary_asphere"
    )
    if asphere is None:
        raise AdapterError("no facets or asphere in the primary mirror")
    return math.pi * float(asphere["outer_radius_m"]) ** 2


def aperture_weight(
    out, n_sampled: int, sampling_area_m2: float, aperture_m2: float, mask=None
) -> float:
    """Sum of detected optical weights per incident photon, scaled from the sampled disc to the aperture."""
    weight = np.asarray(out["weight"], dtype=float)
    if mask is not None:
        weight = weight * mask
    return float(weight.sum()) / n_sampled * sampling_area_m2 / aperture_m2


def facet_list(model_document: dict) -> list[dict]:
    facets = model_document["optics"]["primary"].get("facets")
    if not facets:
        raise AdapterError(
            "the model has no facets (single-facet checks need a facet dish)"
        )
    return facets


# ---------------------------------------------------------------- checks


def _psf_cumulative(root: Path, args):
    model = compile_model(args.telescope, root)
    out = trace(model, N_PHOTONS, seed=3, apply_responses=False)
    d = detected_mask(out)
    x, y = out["position_m"][d, 0] * 100.0, out["position_m"][d, 1] * 100.0
    radii = np.round(np.arange(0.0, 5.0 + 1e-9, 0.1), 6)
    frac = cumulative_fraction(x, y, radii)
    metrics = {
        "cum_r50_cm": float(np.interp(0.5, frac, radii)),
        "cum_r80_cm": float(np.interp(0.8, frac, radii)),
        "cum_r95_cm": float(np.interp(0.95, frac, radii)),
        "cum_fraction_1cm": float(np.interp(1.0, radii, frac)),
        "n_detected": int(d.sum()),
    }
    details = {
        "reference_class": "record (LST-1 measurement placeholder, not digitised)",
        "model_version": MODEL_VERSION,
        "setup": "on-axis parallel light, apply_responses False (geometry), centroid as origin",
        "radii_cm": radii.tolist(),
        "cumulative_fraction": frac.tolist(),
        "measurement_placeholder": (
            "LST-1 cumulative PSF (appendix Fig. 5, 2020 parameter set, roughness 0.0075/0.125/0.037) "
            "is not digitised; the 8.0.0 roughness differs, so only the matching version is comparable"
        ),
    }
    return metrics, details


def _single_facet(root: Path, args):
    from obdeect.ray_tracing.psf import containment

    model_document = ic.compile_model(args.telescope, root)
    facets = facet_list(model_document)
    picks = sorted({round(i) for i in np.linspace(0, len(facets) - 1, 10)})
    metrics: dict[str, float] = {}
    rows = []
    for k, index in enumerate(picks):
        facet = facets[index]
        radius = float(facet["radius_of_curvature_m"])
        from obdeect.ray_tracing import OpticalModel

        model = OpticalModel(single_facet_document(model_document, facet, radius))
        out = trace(
            model, N_PHOTONS_FAST, seed=5, distance_m=radius, apply_responses=False
        )
        d = detected_mask(out)
        if d.sum() < 10:
            raise AdapterError(
                f"facet {index}: too few photons reached the focal plane"
            )
        c = containment(out["position_m"][d, 0], out["position_m"][d, 1], None, 0.8)
        d80_mm = 2.0 * c["radius_m"] * 1e3
        metrics[f"d80_facet_{k}_mm"] = d80_mm
        rows.append(
            {"facet_index": index, "radius_of_curvature_m": radius, "d80_mm": d80_mm}
        )
    values = [row["d80_mm"] for row in rows]
    metrics["d80_min_mm"] = min(values)
    metrics["d80_max_mm"] = max(values)
    metrics["d80_median_mm"] = float(np.median(values))
    metrics["n_facets"] = len(rows)
    details = {
        "reference_class": "record (sim_telarray 2f side not run; measurement ranges record only)",
        "model_version": MODEL_VERSION,
        "setup": "one facet at the vertex, normal +z, source and focal plane at 2f = R",
        "facets": rows,
        "measurement_ranges_mm": {"MLT": [9.9, 18.7], "DESY": [8.9, 11.0]},
        "note": "spot set by the mirror scatter of the 8.0.0 model; measured ranges are for other facets and roughness",
    }
    return metrics, details


def _chain(root: Path, args):
    model = compile_model(args.telescope, root)
    tables = chain_tables(args.telescope, root)
    wl = np.arange(290.0, 700.0, 20.0)
    doc = model.document
    refl = doc["optics"]["primary"]["reflectivity"]
    refl_wl = refl["wavelength_min_nm"] + refl["wavelength_step_nm"] * np.arange(
        len(refl["values"])
    )
    refl_values = np.asarray([row[0] for row in refl["values"]], dtype=float)
    t_on_axis = float(doc["optics"]["telescope_transmission"]["on_axis"])
    f_wl, f_t = tables["camera_filter"]
    q_wl, q_e = tables["quantum_efficiency"]
    l_angle, l_e = tables["lightguide_efficiency_vs_incidence_angle"]
    metrics: dict[str, float] = {}
    details: dict = {
        "reference_class": "analytic (optics vs table product) and record (chain)",
        "model_version": MODEL_VERSION,
        "wavelength_bins_nm": wl.tolist(),
        "offsets_deg": [0, 1, 2],
    }
    tables_out = {}
    scale = model.sampling_area_m2
    aperture = aperture_area_m2(doc)
    for off in (0.0, 1.0, 2.0):
        optics, angle, response = [], [], []
        for lam in wl:
            out = trace(
                model, N_PHOTONS_FAST, seed=7, off_x=off, wavelength_nm=float(lam)
            )
            d = detected_mask(out)
            optics.append(
                aperture_weight(out, N_PHOTONS_FAST, scale, aperture)
                * args.inject_scale
            )
            response.append(
                (float(np.mean(out["weight"][d])) if d.any() else 0.0)
                * args.inject_scale
            )
            angle.append(float(np.mean(out["focal_incidence_deg"][d])))
        optics = np.asarray(optics)
        filt = np.interp(wl, f_wl, f_t)
        qe = np.interp(wl, q_wl, q_e)
        lightguide = np.interp(np.asarray(angle), l_angle, l_e)
        chain = chain_efficiency(optics, filt, qe, lightguide)
        key = f"{int(off)}deg"
        metrics[f"chain_{key}_mean"] = float(np.mean(chain))
        metrics[f"chain_{key}_min"] = float(np.min(chain))
        metrics[f"chain_{key}_max"] = float(np.max(chain))
        tables_out[key] = {
            "optics": optics.tolist(),
            "filter": filt.tolist(),
            "qe": qe.tolist(),
            "lightguide": lightguide.tolist(),
            "chain": chain.tolist(),
        }
        if off == 0.0:
            # Per detected photon the responses are the table product (geometry removed).
            table_product = np.interp(wl, refl_wl, refl_values) * t_on_axis
            rel = np.asarray(response) / table_product - 1.0
            metrics["response_vs_table_max_abs_rel"] = float(np.max(np.abs(rel)))
    details["bins"] = tables_out
    details["analytic"] = (
        "optics efficiency at 0 deg = mirror reflectivity table (interpolated) x "
        "telescope_transmission on-axis; obdeect weights carry both"
    )
    details["injection"] = args.inject_scale
    details["sim_telarray"] = (
        "per-bin sim_telarray efficiencies not run (G-EQ 0.5 % per bin pending)"
    )
    return metrics, details


def _arrival(root: Path, args):
    model = compile_model(args.telescope, root)
    metrics: dict[str, float] = {}
    summaries = {}
    for off in (0.0, 1.0, 2.0):
        out = trace(model, N_PHOTONS, seed=11, off_x=off)
        d = detected_mask(out)
        summary = time_summary(out["time_ns"][d])
        summaries[f"{int(off)}deg"] = summary
        metrics[f"rms_{int(off)}deg_ns"] = summary["rms_ns"]
        metrics[f"n_detected_{int(off)}deg"] = summary["n"]
    for key, summary in summaries.items():
        metrics[f"delay_{key}_ns"] = summary["mean_ns"] - summaries["0deg"]["mean_ns"]
    metrics["rms_max_ns"] = max(s["rms_ns"] for s in summaries.values())
    details = {
        "reference_class": "record (sim_telarray arrival times not run)",
        "model_version": MODEL_VERSION,
        "summaries": summaries,
        "sim_telarray_source": (
            "IMAGING_LIST photon list (simtools save_photons): column 8 is the arrival "
            "time at the pixel entrance plane; store_photoelectrons only writes "
            "shower-mode pe lists and is not used"
        ),
    }
    return metrics, details


def _incidence(root: Path, args):
    from obdeect.ray_tracing import OpticalModel

    document = ic.compile_model(args.telescope, root)
    model = OpticalModel(document)
    fov = FOV_DIAMETER_DEG[args.telescope] / 2.0
    focal, primary, secondary = [], [], []
    for x, y in vogel_offsets(fov, 31):
        out = trace(model, N_PHOTONS_FAST, seed=13, off_x=x, off_y=y)
        d = detected_mask(out)
        focal.extend(out["focal_incidence_deg"][d].tolist())
        primary.extend(out["primary_incidence_deg"][d].tolist())
        if document["optics"].get("secondary"):
            secondary.extend(out["secondary_incidence_deg"][d].tolist())
    f = angle_summary(focal)
    p = angle_summary(primary)
    metrics = {
        "focal_inc_mean_deg": f["mean_deg"],
        "focal_inc_rms_deg": f["rms_deg"],
        "primary_inc_mean_deg": p["mean_deg"],
        "primary_inc_rms_deg": p["rms_deg"],
        "n_focal": f["n"],
    }
    if secondary:
        s = angle_summary(secondary)
        metrics["secondary_inc_mean_deg"] = s["mean_deg"]
        metrics["secondary_inc_rms_deg"] = s["rms_deg"]
    details = {
        "reference_class": "analytic reference values from the documents (LST 16 deg, SST filter 44 deg); "
        "sim_telarray G-DIST not run",
        "model_version": MODEL_VERSION,
        "fov_radius_deg": fov,
        "n_offsets": 31,
        "sst_filter_reference_deg": SST_FILTER_INCIDENCE_REF_DEG,
    }
    return metrics, details


def _reflectivity(root: Path, args):
    document = ic.compile_model(args.telescope, root)
    refl = document["optics"]["primary"]["reflectivity"]
    mean = reflectivity_mean(
        refl["wavelength_min_nm"],
        refl["wavelength_step_nm"],
        refl["values"],
        300.0,
        550.0,
    )
    metrics = {
        "refl_mean_300_550": mean,
        "refl_minus_mlt_pp": 100.0 * (mean - MEASURED_REFLECTIVITY["MLT"]),
        "refl_minus_kps1_pp": 100.0 * (mean - MEASURED_REFLECTIVITY["KPS1"]),
    }
    details = {
        "reference_class": "record (measured values, site mapping unconfirmed)",
        "model_version": MODEL_VERSION,
        "measured": MEASURED_REFLECTIVITY,
        "requirement": "> 0.85",
    }
    return metrics, details


def _structure(root: Path, args):
    from obdeect.ray_tracing import OpticalModel

    document = ic.compile_model(args.telescope, root)
    model = OpticalModel(document)
    metrics = {
        "has_structure": int(bool(model.has_structure)),
        "n_facets": len(document["optics"]["primary"].get("facets", [])),
    }
    details = {
        "reference_class": "record",
        "model_version": MODEL_VERSION,
        "not_implemented": NOT_IMPLEMENTED["MST-OPT-04 explicit mode"],
    }
    return metrics, details


def _loss_reasons(root: Path, args):
    from obdeect.ray_tracing import STATUS_NAMES

    model = compile_model(args.telescope, root)
    out = trace(model, N_PHOTONS, seed=17)
    fractions = status_fractions(out["status"], STATUS_NAMES)
    metrics = {f"frac_{name}": value for name, value in fractions.items()}
    metrics["reflections_mean"] = float(np.mean(out["reflections"]))
    details = {
        "reference_class": "record (sim_telarray loss counts not run)",
        "model_version": MODEL_VERSION,
        "fractions": fractions,
        "sampled": N_PHOTONS,
        "offset_deg": 0.0,
    }
    return metrics, details


def _d68(root: Path, args):
    from obdeect.ray_tracing.psf import containment

    model = compile_model(args.telescope, root)
    metrics: dict[str, float] = {}
    for off in (0.0, 2.0):
        out = trace(model, N_PHOTONS, seed=19, off_x=off)
        d = detected_mask(out)
        x, y = out["position_m"][d, 0], out["position_m"][d, 1]
        key = f"{int(off)}deg"
        c68 = containment(x, y, None, 0.68)
        c80 = containment(x, y, None, 0.8)
        centre_r, _ = optimised_centre_radius(x, y, 0.68)

        def to_deg(r_m):
            return math.degrees(2.0 * r_m / (SST_FLEN_CM / 100.0))

        metrics[f"d68_centroid_{key}_mm"] = 2.0 * c68["radius_m"] * 1e3
        metrics[f"d80_centroid_{key}_mm"] = 2.0 * c80["radius_m"] * 1e3
        metrics[f"d68_optimised_{key}_mm"] = 2.0 * centre_r * 1e3
        metrics[f"d68_centroid_{key}_deg"] = to_deg(c68["radius_m"])
        metrics[f"d68_optimised_{key}_deg"] = to_deg(centre_r)
    details = {
        "reference_class": "record (ROBAST and sim_telarray D68 consistency not run)",
        "model_version": MODEL_VERSION,
        "definition": "D = 2 R; deg = 2 R / f_eff with f_eff = 215.191 cm (SST-OPT-02)",
        "note": "sim_telarray integrates around the centroid; the optimised centre is the grid minimum",
    }
    return metrics, details


def _detected(root: Path, args):
    model = compile_model(args.telescope, root)
    wl = np.arange(300.0, 551.0, 10.0)
    fraction = []
    scale, aperture = model.sampling_area_m2, aperture_area_m2(model.document)
    for lam in wl:
        out = trace(model, N_PHOTONS_FAST, seed=23, wavelength_nm=float(lam))
        fraction.append(aperture_weight(out, N_PHOTONS_FAST, scale, aperture))
    fraction = np.asarray(fraction)
    weighted = float(
        np.sum(cherenkov_weight(wl) * fraction) / np.sum(cherenkov_weight(wl))
    )
    metrics = {
        "detected_fraction_300_550": weighted,
        "detected_fraction_400nm": float(np.interp(400.0, wl, fraction)),
    }
    details = {
        "reference_class": "record (design ~40 % includes PDE, not in the optical model)",
        "model_version": MODEL_VERSION,
        "wavelength_nm": wl.tolist(),
        "fraction": fraction.tolist(),
        "design_reference": DETECTED_FRACTION_REF,
        "note": "optical weights (mirror reflectivity, telescope transmission) on detected photons; no camera PDE",
    }
    return metrics, details


def _efficiency(root: Path, args):
    model = compile_model(args.telescope, root)
    tables = chain_tables(args.telescope, root)
    wl = np.arange(300.0, 551.0, 5.0)
    f_wl, f_t = tables["camera_filter"]
    q_wl, q_e = tables["quantum_efficiency"]
    l_angle, l_e = tables["lightguide_efficiency_vs_incidence_angle"]
    eff, eff_optics = [], []
    scale, aperture = model.sampling_area_m2, aperture_area_m2(model.document)
    for lam in wl:
        out = trace(model, N_PHOTONS_FAST, seed=29, wavelength_nm=float(lam))
        d = detected_mask(out)
        lightguide = np.interp(out["focal_incidence_deg"][d], l_angle, l_e)
        per_photon = np.zeros(out["weight"].shape, dtype=float)
        per_photon[d] = out["weight"][d] * lightguide
        geometric_optics = float(per_photon.sum()) / N_PHOTONS_FAST * scale / aperture
        eff_optics.append(geometric_optics * float(np.interp(lam, f_wl, f_t)))
        eff.append(eff_optics[-1] * float(np.interp(lam, q_wl, q_e)))
    eff, eff_optics = np.asarray(eff), np.asarray(eff_optics)
    total = total_efficiency(wl, eff)
    total_optics = total_efficiency(wl, eff_optics)
    metrics = {
        "total_efficiency_300_550": total,
        "total_efficiency_optics_no_qe_300_550": total_optics,
        "efficiency_400nm": float(np.interp(400.0, wl, eff)),
    }
    reference = TOTAL_EFFICIENCY_REF.get(args.telescope)
    if reference is not None:
        metrics["total_efficiency_minus_reference_pp"] = 100.0 * (total - reference)
        metrics["total_efficiency_optics_minus_reference_pp"] = 100.0 * (
            total_optics - reference
        )
    details = {
        "reference_class": "record (A-PERF-2025; sim_telarray testeff not run)",
        "model_version": MODEL_VERSION,
        "wavelength_nm": wl.tolist(),
        "efficiency": eff.tolist(),
        "reference": reference,
        "note": "on-axis; Cherenkov weight 1/lambda^2; atmosphere excluded; camera from the telescope's files",
    }
    return metrics, details


CHECKS = {
    "psf-cumulative": _psf_cumulative,
    "single-facet-2f": _single_facet,
    "chain": _chain,
    "arrival-time": _arrival,
    "incidence": _incidence,
    "reflectivity": _reflectivity,
    "structure": _structure,
    "loss-reasons": _loss_reasons,
    "d68": _d68,
    "detected": _detected,
    "efficiency": _efficiency,
}


def _arguments(parser) -> None:
    parser.add_argument("--check", required=True, choices=sorted(CHECKS))
    parser.add_argument(
        "--telescope", required=True, help="model name, for example LSTN-01"
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="injection: multiply the obdeect optics efficiency by this factor (chain check)",
    )


def _analyse(root: Path, args):
    if args.telescope not in FOV_DIAMETER_DEG and args.check in (
        "incidence",
        "efficiency",
        "d68",
    ):
        raise AdapterError(f"no field of view for {args.telescope}")
    return CHECKS[args.check](root, args)


def main() -> None:
    common.results_main(_analyse, __doc__.splitlines()[0], add_arguments=_arguments)


if __name__ == "__main__":
    main()
