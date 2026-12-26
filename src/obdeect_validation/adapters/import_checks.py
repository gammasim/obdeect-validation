"""S1 import checks: compiled obdeect optical model and model-file geometry against the simulation-model files.

Each subcommand compiles the telescope's optical model with obdeect from the simulation-model
parameter files (read offline through simtools' filesystem model reader), then compares it with
the files or with an analytic formula. Reference class: analytic (model files and closed-form
expressions); measurement values are recorded or gated only where the plan says so.
"""

import argparse
import math
import os
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import common

MODEL_VERSION = "8.0.0"
ZENITH_DEG = 20.0
#: Distance of the 12 km focus-offset formula (LST.pdf, Prod5 derivation) [cm].
FOCUS_DISTANCE_CM = 1.2e6
_SQRT3_OVER_2 = math.sqrt(3.0) / 2.0
_CACHE: dict = {}


def _site(name: str) -> str:
    """Site of a model name: the fourth character is N or S (LSTN-01, MSTS-02, SSTS-01)."""
    return "North" if name[3] == "N" else "South"


def _ensure_models_env() -> None:
    """simtools' filesystem reader needs the parent of the simulation-models checkout."""
    if os.environ.get("SIMTOOLS_SIMULATION_MODELS_PATH"):
        return
    root = common.models_root()
    os.environ["SIMTOOLS_SIMULATION_MODELS_PATH"] = str(root.parent)


def _value(recs: dict, name: str):
    """Value of a model parameter record, as stored."""
    return recs[name]["value"]


def _scalar(recs: dict, name: str) -> float:
    value = _value(recs, name)
    return float(value[0] if isinstance(value, list) else value)


def load_telescope(name: str, out_root: Path) -> dict:
    """Telescope model (exported parameter files) and its parameter records, read offline."""
    if name in _CACHE:
        return _CACHE[name]
    _ensure_models_env()
    from simtools.model.model_utils import export_model_files
    from simtools.model.telescope_model import TelescopeModel

    tm = TelescopeModel(
        site=_site(name),
        telescope_name=name,
        model_version=MODEL_VERSION,
        model_directory=str(out_root / "model-export" / name),
    )
    records = {
        key: record
        for key, record in tm.parameters.items()
        if isinstance(record, dict) and "value" in record
    }
    export_model_files(tm, update_if_necessary=True)
    directory = tm.config_file_directory
    files = {
        key: Path(directory) / record["value"]
        for key, record in records.items()
        if record.get("file") and isinstance(record["value"], str)
    }
    _CACHE[name] = {"telescope": tm, "records": records, "files": files}
    return _CACHE[name]


def compile_document(
    name: str, out_root: Path, seed: int = 1, without: tuple[str, ...] = ()
) -> dict:
    """Compiled optical-model document of a telescope for one instrument seed.

    without: model parameters left out, to compile nominal values without their random errors.
    """
    from obdeect.ray_tracing.compile import optical_model_from_records

    loaded = load_telescope(name, out_root)
    records, files = loaded["records"], loaded["files"]
    records = {key: value for key, value in records.items() if key not in without}
    model = optical_model_from_records(
        records,
        lambda key: files[key].read_text(encoding="utf-8"),
        configuration_seed=seed,
        propagation_group_index=1.0,
        zenith_deg=ZENITH_DEG,
        provenance={"telescope": name, "model_version": MODEL_VERSION},
        # As in sim_telarray, the reference: camera_filter applies, a window is not traced.
        camera_window="flat",
    )
    return model.document


def read_ecsv(path: Path):
    """Columns of an ECSV table as a dict of numpy arrays (see common.read_ecsv)."""
    return common.read_ecsv(path)[0]


# ---------------------------------------------------------------- pure analysis functions


def match_nearest(reference_xy, candidate_xy):
    """Index of the nearest candidate for each reference point, and the distances."""
    reference = np.asarray(reference_xy, dtype=float)
    candidate = np.asarray(candidate_xy, dtype=float)
    distance = np.linalg.norm(reference[:, None, :] - candidate[None, :, :], axis=2)
    index = np.argmin(distance, axis=1)
    return index, distance[np.arange(len(reference)), index]


def hexagon_area(flat_to_flat):
    """Area of a regular hexagon with flat-to-flat width d: sqrt(3)/2 d^2."""
    d = np.asarray(flat_to_flat, dtype=float)
    return _SQRT3_OVER_2 * d * d


def analytic_focus_offset(focal_length, distance=FOCUS_DISTANCE_CM):
    """Image distance of a point source at ``distance`` minus the focal length (same units)."""
    return 1.0 / (1.0 / focal_length - 1.0 / distance) - focal_length


def asphere_sag_m(asphere: dict, radius_m):
    """Sag [m] of a compiled asphere (obdeect convention: vertex + sum c_i (r/scale)^(2i))."""
    r = np.asarray(radius_m, dtype=float)
    scale = float(asphere["radial_scale_m"])
    z = np.full(r.shape, float(asphere["vertex_z_m"]))
    for i, coefficient in enumerate(asphere["coefficients_m"]):
        z = z + float(coefficient) * (r / scale) ** (2 * i)
    return z


def polynomial_sag_cm(values, radius_cm):
    """Sag [cm] of a model polynomial: values[0] is the vertex, values[i] multiplies r^(2i)."""
    r = np.asarray(radius_cm, dtype=float)
    z = np.full(r.shape, float(values[0]))
    for i, coefficient in enumerate(values[1:], start=1):
        z = z + float(coefficient) * r ** (2 * i)
    return z


# ---------------------------------------------------------------- checks


def check_mirrors(name: str, out_root: Path) -> tuple[dict, dict]:
    """LST-IMP-01, MST-IMP-01: compiled facets against the mirror_list file."""
    loaded = load_telescope(name, out_root)
    table = read_ecsv(loaded["files"]["mirror_list"])
    # nominal focal lengths: the drawn spread (random_focal_length) is gated by check_random_focal
    facets = compile_document(name, out_root, without=("random_focal_length",))[
        "optics"
    ]["primary"]["facets"]
    file_xy = np.column_stack([table["mirror_x"], table["mirror_y"]]) / 100.0
    model_xy = np.array([f["centre_m"][:2] for f in facets])
    index, distance = match_nearest(file_xy, model_xy)
    matched = [facets[i] for i in index]
    file_focal_cm = np.asarray(table["focal_length"], dtype=float)
    nominal_focal = (
        file_focal_cm
        if np.all(file_focal_cm > 0)
        else np.full(
            len(file_focal_cm), _scalar(loaded["records"], "mirror_focal_length")
        )
    )
    model_focal_cm = np.array([f["radius_of_curvature_m"] * 50.0 for f in matched])
    focal_err_cm = model_focal_cm - nominal_focal
    diameter_err_cm = np.array([f["diameter_m"] * 100.0 for f in matched]) - np.asarray(
        table["mirror_diameter"], dtype=float
    )
    z_err_cm = np.array([f["centre_m"][2] * 100.0 for f in matched]) - np.asarray(
        table["mirror_z"], dtype=float
    )
    metrics = {
        "mirrors_file": len(file_xy),
        "mirrors_model": len(facets),
        "unique_matches": len(set(index.tolist())),
        "max_position_error_um": float(distance.max() * 1e6),
        "max_diameter_error_um": float(np.abs(diameter_err_cm).max() * 1e4),
        "max_focal_length_error_um": float(np.abs(focal_err_cm).max() * 1e4),
        "max_focal_length_rel_error": float(np.abs(focal_err_cm / nominal_focal).max()),
        "focal_length_error_std_cm": float(np.std(focal_err_cm, ddof=1)),
        "max_mirror_z_error_cm": float(np.abs(z_err_cm).max()),
        "shape_types_match": bool(
            all(f["shape"].startswith("hexagon") for f in matched)
        ),
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "reference": "mirror_list file (exported), position matched by nearest facet centre",
        "mirror_list": loaded["records"]["mirror_list"]["value"],
        "focal_reference": "file focal_length"
        if np.all(file_focal_cm > 0)
        else "mirror_focal_length parameter (file focal length not given)",
        "random_focal_length_cm": _value(loaded["records"], "random_focal_length"),
        "note": "mirror_z is the dish sag of obdeect, recorded only",
    }
    return metrics, details


def check_area(name: str, out_root: Path) -> tuple[dict, dict]:
    """LST-IMP-02: hexagon areas and projected mirror area."""
    loaded = load_telescope(name, out_root)
    table = read_ecsv(loaded["files"]["mirror_list"])
    doc = compile_document(name, out_root)
    facets = doc["optics"]["primary"]["facets"]
    flat_file_m = np.asarray(table["mirror_diameter"], dtype=float) / 100.0
    area_file = hexagon_area(flat_file_m)
    area_model = hexagon_area([f["diameter_m"] for f in facets])
    normal_z = np.array([f["normal"][2] for f in facets])
    projected = float(
        np.sum(hexagon_area([f["diameter_m"] for f in facets]) * np.abs(normal_z))
    )
    metrics = {
        "area_file_sum_m2": float(area_file.sum()),
        "area_model_sum_m2": float(area_model.sum()),
        "hexagon_area_rel_error": float(
            abs(area_model.sum() - area_file.sum()) / area_file.sum()
        ),
        "projected_area_m2": projected,
        "projected_over_flat_ratio": projected / float(area_model.sum()),
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "measurement_reference_m2": 387.7,
        "measurement_source": "LST/Appendix-LST.pdf projected mirror area, sigma 1 %",
        "projection": "sum of hexagon areas times |n_z| of each compiled facet normal (aperture along the optical axis)",
    }
    return metrics, details


def check_focus(name: str, out_root: Path) -> tuple[dict, dict]:
    """LST-IMP-03: focus offset from the formula, the model value and the compiled focal plane."""
    loaded = load_telescope(name, out_root)
    recs = loaded["records"]
    focal = _scalar(recs, "focal_length")
    analytic = analytic_focus_offset(focal)
    model_offset = _scalar(recs, "focus_offset")
    doc = compile_document(name, out_root)
    plane_z_m = float(doc["optics"]["focal_surface"]["plane_z_m"])
    vertex_z_m = float(doc["optics"]["primary"]["vertex_z_m"])
    compiled_offset_cm = (plane_z_m - vertex_z_m) * 100.0 - focal
    metrics = {
        "focal_length_cm": focal,
        "analytic_focus_offset_cm": analytic,
        "model_focus_offset_cm": model_offset,
        "analytic_minus_model_mm": (analytic - model_offset) * 10.0,
        "compiled_focus_offset_cm": compiled_offset_cm,
        "compiled_minus_model_mm": (compiled_offset_cm - model_offset) * 10.0,
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "formula": "1/(1/f - 1/12 km) - f",
        "compiled_definition": "(focal-surface z - primary vertex z) - focal_length",
        "distance_cm": FOCUS_DISTANCE_CM,
    }
    return metrics, details


def check_obscurer(name: str, out_root: Path) -> tuple[dict, dict]:
    """LST-IMP-04, MST-IMP-04 (camera body part), SST-IMP-03 (camera body)."""
    loaded = load_telescope(name, out_root)
    recs = loaded["records"]
    doc = compile_document(name, out_root)
    obscurers = {o["name"]: o for o in doc["optics"]["obscurers"]}
    body = obscurers.get("camera-front") or obscurers.get("camera-back")
    body_file_cm = _scalar(recs, "camera_body_diameter")
    plane_z_m = float(doc["optics"]["focal_surface"].get("plane_z_m", 0.0))
    metrics = {
        "obscurers_model": len(obscurers),
        "camera_body_model_cm": float(body["diameter_m"]) * 100.0,
        "camera_body_file_cm": body_file_cm,
        "camera_body_diameter_error_cm": float(body["diameter_m"]) * 100.0
        - body_file_cm,
        "camera_body_plane_offset_cm": (plane_z_m - float(body["centre_m"][2])) * 100.0,
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "obscurers": [
            {"name": o["name"], "shape": o["shape"], "diameter_m": o.get("diameter_m")}
            for o in doc["optics"]["obscurers"]
        ],
        "depth": "plate (zero depth): the compiled obscurer has no thickness",
    }
    return metrics, details


#: Documented FoV (plan values, measurement class C): FoV [deg], focal length used there [cm].
DOCUMENTED_FOV = {
    "LST": (4.327, 2930.565, "LST.pdf Prod5 (f_eff 2930.57 cm)"),
    "NC": (7.703, 1644.505, "MST-NectarCam.pdf Prod5 (f_eff 1644.505 cm)"),
    "FC": (7.501, 1644.505, "MST-FlashCam.pdf Prod5 (f_eff 1644.505 cm)"),
    "SST": (
        8.842,
        215.191,
        "sst.md FoV 8.842 deg; f_eff 215.191 cm from the model (SST-OPT-02)",
    ),
}


#: NC-REQ-01: documented edge-pixel radius of NectarCam [cm].
DOCUMENTED_NC_EDGE_CM = 110.719


def _number(value) -> float:
    """Plain float of a simtools value (astropy quantities keep their value in their unit)."""
    return float(getattr(value, "value", value))


def _documented_key(name: str) -> str:
    if name.startswith("LST"):
        return "LST"
    if name.startswith("SST"):
        return "SST"
    return "NC" if name[3] == "N" else "FC"


def _pixel_types(recs: dict) -> list:
    return list(_value(recs, "camera_pixel_types"))


def simtools_camera(name: str, out_root: Path, rows, pixel_types, rotate_deg, focal_cm):
    """simtools Camera (edge-pixel FoV rule) built from resolved pixel rows (cm)."""
    from simtools.model.camera import Camera

    configuration = {
        "pixels": [
            {
                "pixel_id": int(row["pixel_id"]),
                "x_cm": float(row["x_cm"]),
                "y_cm": float(row["y_cm"]),
                "enabled": bool(row["enabled"]),
            }
            for row in rows
        ],
        "pixel_types": pixel_types,
        "rotate": float(rotate_deg),
    }
    return Camera.from_configuration(name, configuration, focal_cm)


def _export_camera(name: str, out_root: Path) -> dict:
    """Obdeect camera model of the telescope (camera_common.export_model), read back as a dict."""
    import json

    from obdeect_validation.adapters import camera_common

    out = out_root / f"camera-model-{name}.json"
    setup = camera_common.Setup(
        telescope=name,
        model_version=MODEL_VERSION,
        site=_site(name),
        config=out_root / "unused.cfg",
        telescope_id=1,
        focal_length_m=1.0,
        events=1,
        photons=1,
        pulse_mean_ns=1.0,
        leds_fraction=0.5,
        seed=1,
        zenith_deg=ZENITH_DEG,
        pedestal_samples=slice(0, 1),
        window=slice(0, 1),
        models_root=common.models_root(),
        candidate_binary="unused",
    )
    info = camera_common.export_model(setup, out)
    model = json.loads(out.read_text(encoding="utf-8"))
    return {"model": model, "path": info["path"], "sha256": info["sha256"]}


def check_fov(name: str, out_root: Path) -> tuple[dict, dict]:
    """LST-REQ-02, FC-REQ-02, NC-REQ-01, SST-IMP-05: FoV by the simtools edge-pixel rule.

    The gate compares the obdeect camera model (pixel table of the export, same rule) with the
    simtools value. The documented values are recorded (measurement class C, Prod5 f_eff).
    """
    loaded = load_telescope(name, out_root)
    recs = loaded["records"]
    layout = read_ecsv(loaded["files"]["camera_pixel_layout"])
    f_eff = _scalar(recs, "effective_focal_length")
    types = _pixel_types(recs)
    rotate = _scalar(recs, "camera_rotate")
    rows = [
        {
            "pixel_id": layout["pixel_id"][i],
            "x_cm": layout["x_cm"][i],
            "y_cm": layout["y_cm"][i],
            "enabled": layout["enabled"][i],
        }
        for i in range(len(layout["x_cm"]))
    ]
    simtools_fov, simtools_edge = (
        _number(value)
        for value in simtools_camera(
            name, out_root, rows, types, rotate, f_eff
        ).calc_fov()
    )
    exported = _export_camera(name, out_root)["model"]["pixels"]
    obdeect_rows = [
        {
            "pixel_id": pid,
            "x_cm": 100.0 * x,
            "y_cm": 100.0 * y,
            "enabled": en,
        }
        for pid, x, y, en in zip(
            exported["id"],
            exported["x"],
            exported["y"],
            exported["enabled"],
            strict=True,
        )
    ]
    obdeect_fov, obdeect_edge = (
        _number(value)
        for value in simtools_camera(
            name, out_root, obdeect_rows, types, 0.0, f_eff
        ).calc_fov()
    )
    doc_fov, doc_f, doc_source = DOCUMENTED_FOV[_documented_key(name)]
    doc_edge = doc_f * math.tan(math.radians(doc_fov / 2.0))
    simtools_at_doc_f = 2.0 * math.degrees(math.atan(simtools_edge / doc_f))
    metrics = {
        "pixels": len(rows),
        "effective_focal_length_cm": f_eff,
        "fov_simtools_deg": float(simtools_fov),
        "fov_obdeect_deg": float(obdeect_fov),
        "fov_obdeect_minus_simtools_deg": float(obdeect_fov - simtools_fov),
        "edge_radius_simtools_cm": float(simtools_edge),
        "edge_radius_obdeect_cm": float(obdeect_edge),
        "fov_documented_deg": doc_fov,
        "fov_simtools_at_documented_f_deg": float(simtools_at_doc_f),
        "fov_simtools_minus_documented_deg": float(simtools_at_doc_f - doc_fov),
        "edge_radius_documented_implied_cm": float(doc_edge),
        # requirement cases: the obdeect pixel table at the documented focal length
        "fov_obdeect_minus_documented_deg": float(
            2.0 * math.degrees(math.atan(obdeect_edge / doc_f)) - doc_fov
        ),
    }
    if _documented_key(name) == "NC":
        metrics["edge_radius_obdeect_minus_documented_cm"] = float(
            obdeect_edge - DOCUMENTED_NC_EDGE_CM
        )
    details = {
        "telescope": name,
        "reference_class": "measurement",
        "definition": "simtools Camera.calc_fov: edge pixels (enabled, fewer neighbours than a full "
        "shape), mean edge-pixel radius r, fov = 2 atan(r / f_eff)",
        "documented_source": doc_source,
        "gate": "obdeect camera-model pixel table vs simtools, tolerance 0.01 deg; documented values "
        "are record-only (Prod5 focal length, 8.0.0 f_eff differs)",
    }
    return metrics, details


def _per_seed_spread_test(
    per_seed: list[np.ndarray], sigma: float, rng_seed: int
) -> dict:
    """Anderson-Darling test of the per-seed spread against N(0, sigma) samples of the same sizes.

    The facets of one seed belong to one compiled configuration, so they are not independent
    samples. Each seed gives ONE value (the standard deviation of its facet draws), and the
    sample size of the test is the number of seeds. The reference is the same statistic of
    Gaussian samples of the same facet counts. ``distribution_pvalue`` is the value the case gates
    (range, min 0.001); a p-value floored by SciPy is written as 0 (p <= 0.001).
    """
    rng = np.random.default_rng(rng_seed)
    observed = [float(np.std(draws, ddof=1)) for draws in per_seed]
    reference = [
        float(np.std(rng.normal(0.0, sigma, size=len(draws)), ddof=1))
        for draws in per_seed
    ]
    result = gates.distribution_pvalue(observed, reference)
    return {
        "distribution_test": "ad",
        "distribution_samples": len(observed),
        "distribution_pvalue": result["pvalue"],
        "distribution_pvalue_scipy": result["pvalue_scipy"],
        "distribution_floored": 1.0 if result["floored"] else 0.0,
    }


def check_random_focal(name: str, out_root: Path, seeds: int) -> tuple[dict, dict]:
    """MST-IMP-03 (focal-length part): spread of drawn facet focal lengths around the nominal value."""
    loaded = load_telescope(name, out_root)
    recs = loaded["records"]
    nominal = _scalar(recs, "mirror_focal_length")
    target = _scalar(recs, "random_focal_length")
    per_seed = []
    for seed in range(1, seeds + 1):
        facets = compile_document(name, out_root, seed=seed)["optics"]["primary"][
            "facets"
        ]
        per_seed.append(
            np.asarray([f["radius_of_curvature_m"] * 50.0 - nominal for f in facets])
        )
    draws = np.concatenate(per_seed)
    sigma = float(np.std(draws, ddof=1))
    metrics = {
        "draws": len(draws),
        "sigma_cm": sigma,
        "sigma_target_cm": target,
        "sigma_rel_error": sigma / target - 1.0,
        "mean_cm": float(np.mean(draws)),
        **_per_seed_spread_test(per_seed, target, 12345),
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "seeds": seeds,
        "reference": "Gaussian(0, random_focal_length) samples of the facet count of each seed",
        "gate_note": "Anderson-Darling p > 0.001 on the per-seed standard deviation (one value per seed, "
        "sample size = seeds; Holm not needed: one test) plus pooled sigma within 5 %",
    }
    return metrics, details


def check_sst_surfaces(name: str, out_root: Path) -> tuple[dict, dict]:
    """SST-IMP-01: compiled asphere sags against the model polynomials (independent evaluation)."""
    loaded = load_telescope(name, out_root)
    recs = loaded["records"]
    doc = compile_document(name, out_root)
    pairs = {
        "primary": (
            doc["optics"]["primary"]["asphere"],
            _value(recs, "primary_mirror_parameters"),
        ),
        "secondary": (
            doc["optics"]["secondary"]["asphere"],
            _value(recs, "secondary_mirror_parameters"),
        ),
        "focal_surface": (
            doc["optics"]["focal_surface"]["asphere"],
            _value(recs, "focal_surface_parameters"),
        ),
    }
    metrics = {}
    for surface, (asphere, values) in pairs.items():
        outer_m = float(asphere["outer_radius_m"])
        radius_m = np.linspace(0.0, outer_m, 2001)
        model_cm = asphere_sag_m(asphere, radius_m) * 100.0
        reference_cm = polynomial_sag_cm(values, radius_m * 100.0)
        metrics[f"max_sag_difference_{surface}_cm"] = float(
            np.abs(model_cm - reference_cm).max()
        )
        metrics[f"outer_radius_{surface}_cm"] = outer_m * 100.0
    # The secondary is imported in its own frame (obdeect importer: rotated by pi about y, vertex
    # kept, polynomial terms negated), so its reference is 2 * vertex - file sag.
    secondary_asphere, secondary_values = pairs["secondary"]
    radius_cm = np.linspace(
        0.0, float(secondary_asphere["outer_radius_m"]) * 100.0, 2001
    )
    rotated_reference = 2.0 * float(secondary_values[0]) - polynomial_sag_cm(
        secondary_values, radius_cm
    )
    model_cm = asphere_sag_m(secondary_asphere, radius_cm / 100.0) * 100.0
    metrics["max_sag_difference_secondary_frame_cm"] = float(
        np.abs(model_cm - rotated_reference).max()
    )
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "convention": "z = value[0] + sum_i value[i] r^(2i) (cm); obdeect: vertex + sum_i c_i (r/scale)^(2i)",
        "secondary_frame": "gate uses the importer frame (simulation_models.py _dual_mirror_telescope: "
        "rotation by pi about y, vertex kept); the raw secondary difference "
        "(max_sag_difference_secondary_cm) is the sign-flipped comparison and is recorded only",
        "segmentation": "see sst_segments (record-only typo checks)",
    }
    return metrics, details


def check_sst_segments(name: str, out_root: Path) -> tuple[dict, dict]:
    """SST-IMP-02: primary segment positions against the file; typo entries recorded only."""
    loaded = load_telescope(name, out_root)
    segments_file = _value(loaded["records"], "primary_mirror_segmentation")
    doc = compile_document(name, out_root)
    segments = doc["optics"]["primary"]["segments"]
    file_xy = np.array(
        [[s["x"]["value"], s["y"]["value"]] for s in segments_file], dtype=float
    )
    model_xy = np.array([s["centre_xy_m"] for s in segments], dtype=float) * 100.0
    index, distance = match_nearest(file_xy, model_xy)
    metrics = {
        "segments_file": len(segments_file),
        "segments_model": len(segments),
        "unique_matches": len(set(index.tolist())),
        "max_position_error_cm": float(distance.max()),
        "segment_id8_x_cm": float(segments_file[7]["x"]["value"]),
        "segment_id15_x_cm": float(segments_file[14]["x"]["value"]),
        "segment_id15_y_cm": float(segments_file[14]["y"]["value"]),
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "record_only_reason": "documented typos (ID 8 x = -147.8 cm, ID 15 sign) are recorded; "
        "the model value is the reference",
    }
    return metrics, details


def _rotate_deg(x, y, angle_deg):
    """Counter-clockwise rotation of the pixel centres (simtools geometry.rotate convention)."""
    t = math.radians(angle_deg)
    return x * math.cos(t) - y * math.sin(t), x * math.sin(t) + y * math.cos(t)


def _module_tilt_reference(coefficients, x_cm, y_cm, modules):
    """Module normal slopes (cm/cm) and pixel heights (cm, centre removed), sim_telarray rule.

    sim_imaging.c camera_setup_inclined_pixels (module_parallel, pixels not parallel): the pixels of
    a module share the normal at the module centre and lie in the common plane with that normal
    through (module centre, mean surface height of the module).
    """
    coefficients = np.asarray(coefficients, dtype=float)
    powers = 2 * np.arange(coefficients.size) - 1
    reference_radius = 1.0
    scaled = coefficients / reference_radius**powers

    def sag(r):
        return sum(
            c * np.asarray(r, dtype=float) ** (2 * i) for i, c in enumerate(scaled)
        )

    def slope(r):
        return sum(
            2 * i * c * np.asarray(r, dtype=float) ** (2 * i - 1)
            for i, c in enumerate(scaled)
            if i > 0
        )

    nx = np.zeros(len(x_cm))
    ny = np.zeros(len(x_cm))
    z = np.zeros(len(x_cm))
    x_cm = np.asarray(x_cm, dtype=float)
    y_cm = np.asarray(y_cm, dtype=float)
    modules = np.asarray(modules)
    for module in np.unique(modules):
        members = modules == module
        xm, ym = x_cm[members].mean(), y_cm[members].mean()
        r = math.hypot(xm, ym)
        if r > 0:
            s = float(slope(r))
            nx[members] = -s * xm / r
            ny[members] = -s * ym / r
        z[members] = (
            np.mean(sag(np.hypot(x_cm[members], y_cm[members])))
            - float(sag(0.0))
            - nx[members] * (x_cm[members] - xm)
            - ny[members] * (y_cm[members] - ym)
        )
    return nx, ny, z


def check_camera_pixels(name: str, out_root: Path) -> tuple[dict, dict]:
    """LST-IMP-05 (pixel layout, size, rotation, modules, QE/gain groups), SST-IMP-04 (curved pixels).

    The expected pixel table is computed from the layout file and parameters with the rules of the
    export (camera_rotate, module tilt on a curved focal surface, and for mirror class 2 the
    telescope-aligned pixel frame "T": positions as in the camera file, normals towards -z).
    """
    loaded = load_telescope(name, out_root)
    recs = loaded["records"]
    layout = read_ecsv(loaded["files"]["camera_pixel_layout"])
    theta = _scalar(recs, "camera_rotate")
    mirrored = int(_scalar(recs, "mirror_class")) == 2
    types = _pixel_types(recs)
    x = np.asarray(layout["x_cm"], dtype=float)
    y = np.asarray(layout["y_cm"], dtype=float)
    z_offset = np.asarray(layout["z_offset_cm"], dtype=float)
    file_nx = np.asarray(layout["normal_x"], dtype=float)
    file_ny = np.asarray(layout["normal_y"], dtype=float)
    modules = np.asarray(layout["module"])
    tilt_nx = np.zeros(len(x))
    tilt_ny = np.zeros(len(x))
    tilt_z = np.zeros(len(x))
    curved = (
        "focal_surface_parameters" in recs
        and int(_scalar(recs, "pixels_parallel")) == 2
    )
    if curved:
        tilt_nx, tilt_ny, tilt_z = _module_tilt_reference(
            _value(recs, "focal_surface_parameters"), x, y, modules
        )
    xr, yr = _rotate_deg(x, y, theta)
    nxr, nyr = _rotate_deg(file_nx + tilt_nx, file_ny + tilt_ny, theta)
    zr = z_offset + tilt_z
    nzr = np.sqrt(1.0 - nxr**2 - nyr**2)
    if mirrored:
        nxr, nyr, nzr = -nxr, -nyr, -nzr

    camera = _export_camera(name, out_root)
    exported = camera["model"]
    pixels = exported["pixels"]
    index = {int(pid): k for k, pid in enumerate(pixels["id"])}
    missing = [int(pid) for pid in layout["pixel_id"] if int(pid) not in index]
    order = np.array([index.get(int(pid), -1) for pid in layout["pixel_id"]])
    ok = order >= 0
    obd = {key: np.asarray(pixels[key])[order[ok]] for key in pixels}
    rows = np.flatnonzero(ok)
    pixel_size_cm = float(types[0]["funnel_diameter_cm"])
    metrics = {
        "pixels_file": len(x),
        "pixels_model": len(pixels["id"]),
        "pixels_camera_parameter": int(_scalar(recs, "camera_pixels")),
        "id_missing_in_model": len(missing),
        "max_position_error_um": float(
            max(
                np.abs(100.0 * obd["x"] - xr[rows]).max(),
                np.abs(100.0 * obd["y"] - yr[rows]).max(),
            )
            * 1e4
        ),
        "max_z_error_um": float(np.abs(100.0 * obd["z"] - zr[rows]).max() * 1e4),
        "max_normal_error": float(
            max(
                np.abs(np.asarray(obd["nx"]) - nxr[rows]).max(),
                np.abs(np.asarray(obd["ny"]) - nyr[rows]).max(),
                np.abs(np.asarray(obd["nz"]) - nzr[rows]).max(),
            )
        ),
        "module_mismatches": int(np.sum(np.asarray(obd["module"]) != modules[rows])),
        "enabled_mismatches": int(
            np.sum(
                np.asarray(obd["enabled"]) != (np.asarray(layout["enabled"])[rows] != 0)
            )
        ),
        "qe_scale_max_error": float(
            np.abs(
                np.asarray(obd["qe_scale"]) - np.asarray(layout["relative_qe"])[rows]
            ).max()
        ),
        "gain_scale_max_error": float(
            np.abs(
                np.asarray(obd["gain_scale"])
                - np.asarray(layout["relative_gain"])[rows]
            ).max()
        ),
        "pixel_size_error_um": float(
            abs(exported["pixel_size"] * 100.0 - pixel_size_cm) * 1e4
        ),
        "pixel_rotation_error_rad": float(
            abs(exported["pixel_rotation"] - math.radians(theta))
        ),
        "curved_focal_surface": 1.0 if curved else 0.0,
        "pixel_count_error": float(len(pixels["id"]) - _scalar(recs, "camera_pixels")),
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "reference": "camera_pixel_layout file and parameters (camera_rotate, mirror_class, "
        "focal_surface_parameters with pixels_parallel 2), independent of the export code",
        "pixel_frame": exported.get("pixel_frame", "sim_telarray"),
        "mirror_class_2_frame": "pixel_frame T: camera-file positions, normals negated (towards -z)",
        "pixel_shape": exported["pixel_shape"],
        "camera_model": camera["path"],
        "camera_model_sha256": camera["sha256"],
    }
    return metrics, details


def check_camera_provenance(name: str, out_root: Path) -> tuple[dict, dict]:
    """LST-IMP-06: the camera model lists no ignored sim_telarray settings."""
    model = _export_camera(name, out_root)["model"]
    provenance = model["provenance"]
    metrics = {
        "ignored_count": len(provenance.get("ignored", [])),
        "mapped_parameters": len(provenance.get("parameters", {})),
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "ignored": provenance.get("ignored", []),
        "schema": model["schema"],
    }
    return metrics, details


def check_mst_alignment(name: str, out_root: Path, seeds: int) -> tuple[dict, dict]:
    """MST-IMP-02/03 alignment: spread of the drawn facet distances to the focus (sigma 2 cm).

    obdeect draws distance += N(0, mirror_align_random_distance) per facet (importer
    _nominal_placement / _panel_alignment). The drawn distance is recovered from the compiled
    centre z: d = hypot(f - z, r); the residual to the nominal distance is compared with N(0, sigma).
    """
    loaded = load_telescope(name, out_root)
    recs = loaded["records"]
    focal = _scalar(recs, "focal_length") / 100.0
    dish = (
        _scalar(recs, "dish_shape_length") / 100.0
        if "dish_shape_length" in recs
        else None
    )
    if dish is None:
        raise ValueError("dish_shape_length is needed for the nominal facet distance")
    sigma_cm = _scalar(recs, "mirror_align_random_distance")
    opt = (
        [float(v) for v in _value(recs, "mirror_opt")]
        if "mirror_opt" in recs
        else [0.0] * 3
    )
    # The importer places the centres at z - overall, overall = mirror_offset (cm, signed).
    overall = _scalar(recs, "mirror_offset") / 100.0 if "mirror_offset" in recs else 0.0
    per_seed = []
    for seed in range(1, seeds + 1):
        facets = compile_document(name, out_root, seed=seed)["optics"]["primary"][
            "facets"
        ]
        seed_residuals = []
        for facet in facets:
            x, y, z_centre = facet["centre_m"]
            r = math.hypot(x, y)
            drawn = math.hypot(focal - (z_centre + overall), r)
            height = dish - math.sqrt(dish * dish - r * r)
            nominal = math.hypot(focal - height, r) * (
                1 + opt[2] + opt[1] * r * r / focal**2
            )
            seed_residuals.append((drawn - nominal) * 100.0)
        per_seed.append(np.asarray(seed_residuals))
    residuals = np.concatenate(per_seed)
    sigma = float(np.std(residuals, ddof=1))
    metrics = {
        "draws": len(residuals),
        "sigma_cm": sigma,
        "sigma_target_cm": sigma_cm,
        "sigma_rel_error": sigma / sigma_cm - 1.0,
        "mean_cm": float(np.mean(residuals)),
        **_per_seed_spread_test(per_seed, sigma_cm, 54321),
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "seeds": seeds,
        "formula": "d = hypot(f - z_centre, r); nominal = hypot(f - h, r) * (1 + opt2 + opt1 r^2/f^2), "
        "h = dish - sqrt(dish^2 - r^2)",
        "gate_note": "Anderson-Darling p > 0.001 on the per-seed standard deviation (one value per seed, "
        "sample size = seeds), plus pooled sigma within tolerance",
        "caveat": "facets with mirror_list z > 0 are not randomised; the MST list has z = 0",
    }
    return metrics, details


def check_structure(name: str, out_root: Path) -> tuple[dict, dict]:
    """MST-IMP-04 (structure): presence of telescope_structure parameters in the 8.0.0 model files."""
    import glob

    loaded = load_telescope(name, out_root)
    doc = compile_document(name, out_root)
    repo = common.models_root() / "model_parameters"
    files = sorted(glob.glob(str(repo / "*" / "telescope_structure*" / "*")))
    metrics = {
        "structure_parameter_in_telescope_model": 1.0
        if "telescope_structure" in loaded["records"]
        else 0.0,
        "structure_files_in_repository": len(files),
        "compiled_structure_flag": 1.0 if doc["provenance"].get("structure") else 0.0,
        "compiled_obscurers": len(doc["optics"]["obscurers"]),
    }
    details = {
        "telescope": name,
        "reference_class": "analytic",
        "structure_files": files,
        "note": "telescope_structure 1.0.0 is in production 8.0.0 for MSTx-FlashCam and "
        "MSTx-NectarCam (simulation-models-dev); record only",
    }
    return metrics, details


# ---------------------------------------------------------------- command line


def _add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "check",
        choices=[
            "mirrors",
            "area",
            "focus",
            "obscurer",
            "fov",
            "random-focal",
            "sst-surfaces",
            "sst-segments",
            "camera-pixels",
            "camera-provenance",
            "mst-alignment",
            "structure",
        ],
    )
    parser.add_argument("--telescope", required=True)
    parser.add_argument("--seeds", type=int, default=20)


CHECKS = {
    "mirrors": lambda name, root, args: check_mirrors(name, root),
    "area": lambda name, root, args: check_area(name, root),
    "focus": lambda name, root, args: check_focus(name, root),
    "obscurer": lambda name, root, args: check_obscurer(name, root),
    "fov": lambda name, root, args: check_fov(name, root),
    "random-focal": lambda name, root, args: check_random_focal(name, root, args.seeds),
    "sst-surfaces": lambda name, root, args: check_sst_surfaces(name, root),
    "sst-segments": lambda name, root, args: check_sst_segments(name, root),
    "camera-pixels": lambda name, root, args: check_camera_pixels(name, root),
    "camera-provenance": lambda name, root, args: check_camera_provenance(name, root),
    "mst-alignment": lambda name, root, args: check_mst_alignment(
        name, root, args.seeds
    ),
    "structure": lambda name, root, args: check_structure(name, root),
}


def _analyse(root: Path, args) -> tuple[dict, dict]:
    metrics, details = CHECKS[args.check](args.telescope, root, args)
    details = {
        **details,
        "check": args.check,
        "model_version": MODEL_VERSION,
        "obdeect_version": common.package_version("obdeect"),
        "simulation_models": str(common.models_root()),
    }
    return metrics, details


def main() -> None:
    common.results_main(
        _analyse,
        __doc__.splitlines()[0],
        add_arguments=_add_arguments,
    )


if __name__ == "__main__":
    main()
