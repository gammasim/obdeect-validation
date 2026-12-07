"""Optics scan with seed uncertainties: obdeect vs sim_telarray through simtools-validate-optics.

For K seed pairs (instrument and simulation seed, the same pair for both backends) the scan runs
simtools-validate-optics with sim_telarray and with obdeect over the offset grid (x and y axes,
plus the diagonals when requested). Per offset and per seed the relative differences
obdeect/sim_telarray - 1 of PSF D80, R80, effective area and effective focal length are formed, and
the centroid shift in degrees. The mean over the seeds is the value; its standard error is the
spread over the seeds, se = std / sqrt(K) (sample std, ddof 1). The worst offset of each quantity
is the one with the largest |mean| / margin; its value and se are the gate quantities.

Requirement-level observables are computed from the same per-seed scan output for both backends:
theta80 (D80 in degrees over the central 80 % of the FoV diameter, B-MST-0130), the minimum effective
mirror area over the FoV (B-MST-0110, SST > 5 m2) and the mean effective focal length. Measurement
values from the instrument documents are written as record-only comparisons.

Not in this adapter: the photon arrival-time spread (B-MST-0140), the total efficiency (A-PERF-2025)
and the D95 containment (simtools does not write it; the photon lists would be needed).

Variants: null_reference replaces obdeect by a second sim_telarray run with the simulation seed
shifted by NULL_SIMULATION_SHIFT; inject_scale multiplies the candidate effective area and
inject_psf_scale the candidate D80 (analysis level, after simtools).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any

from obdeect_validation.adapters import common
from obdeect_validation.adapters import simtools_validate_optics as sv

APPLICATION = "simtools-validate-optics"
DEFAULT_SEEDS = 5
DEFAULT_STEP_DEG = 0.25
#: Extra offset beyond the FoV edge (the scan runs from 0 to FoV edge + this, in STEP_DEG steps).
EXTRA_OFFSET_DEG = 0.5
INSTRUMENT_SEED_BASE = 1000
SIMULATION_SEED_BASE = 2000
#: Null test: the candidate sim_telarray run uses simulation seed base + k + this shift.
NULL_SIMULATION_SHIFT = 500
#: Equivalence margins of the plan (validation-plan/README.md section 2 and mst/lst/sst plans).
MARGINS = {
    "psf_d80": 0.02,
    "psf_r80": 0.02,
    "eff_area": 0.005,
    "eff_flen": 0.0005,
    "centroid_shift_deg": 0.002,
}
THETA80_REQUIREMENT_DEG = 0.18
#: Requirement on the minimum effective area over the FoV (m2) per telescope family.
AREA_REQUIREMENT_M2 = {"MST": 88.0, "SST": 5.0}
#: Model effective focal length (cm), 8.0.0 (lst.md, mst-structure.md, sst.md).
MODEL_FOCAL_LENGTH_CM = {"LST": 2923.7, "MST": 1644.51, "SST": 215.191}
#: Measurement values from the instrument documents (sources.md). Each entry:
#: (name, offset deg, quantity, reference value, 1-sigma or None). Record only.
MEASUREMENTS = {
    "MST": (
        ("eff_area_0deg_m2", 0.0, "eff_area", 90.68, 1.0),
        ("eff_area_2p8deg_m2", 2.8, "eff_area", 89.98, 1.0),
        ("psf_d80_0deg_deg", 0.0, "psf_deg", 0.0599, None),
        ("psf_d80_2p8deg_deg", 2.8, "psf_deg", 0.1743, None),
    ),
    "SST": (
        ("eff_area_0deg_m2", 0.0, "eff_area", 7.913, None),
        ("r80_0deg_deg", 0.0, "psf_half_deg", 0.090, 0.004),
    ),
}
SITE_FOR_FAMILY = {"LST": "North", "MST": "North", "SST": "South"}


class AdapterError(ValueError):
    """Invalid scan configuration or result."""


# --------------------------------------------------------------------------------------------
# Pure functions (unit-tested with synthetic data)
# --------------------------------------------------------------------------------------------


def family_of(telescope: str) -> str:
    """Telescope family (LST, MST or SST) from the model name, for example MSTN-02 -> MST."""
    for family in ("LST", "MST", "SST"):
        if telescope.upper().startswith(family):
            return family
    raise AdapterError(f"unknown telescope family for {telescope}")


def offset_grid(
    max_offset_deg: float, step_deg: float, diagonals: bool = False
) -> list[tuple[float, float]]:
    """Offsets (x, y) in degrees: the centre, then each step along +x, -x, +y, -y (and the diagonals).

    A diagonal offset of angle a is (a / sqrt 2, a / sqrt 2) and its off-axis angle is a.
    """
    if step_deg <= 0 or max_offset_deg < 0:
        raise AdapterError(
            "offset step must be positive and the maximum offset non-negative"
        )
    count = round(max_offset_deg / step_deg)
    points: list[tuple[float, float]] = [(0.0, 0.0)]
    for index in range(1, count + 1):
        angle = round(index * step_deg, 6)
        points += [(angle, 0.0), (-angle, 0.0), (0.0, angle), (0.0, -angle)]
        if diagonals:
            side = round(angle / math.sqrt(2.0), 9)
            points += [(side, side), (-side, side), (side, -side), (-side, -side)]
    return points


def scan_max_offset(
    fov_diameter_deg: float, step_deg: float = DEFAULT_STEP_DEG
) -> float:
    """FoV edge (radius) + EXTRA_OFFSET_DEG, rounded up to a multiple of the step."""
    target = fov_diameter_deg / 2.0 + EXTRA_OFFSET_DEG
    return math.ceil(round(target / step_deg, 9)) * step_deg


def relative_difference(
    candidate: float | None, reference: float | None
) -> float | None:
    """candidate / reference - 1; None when either value is undefined (NaN or None)."""
    if candidate is None or reference is None:
        return None
    if math.isnan(candidate) or math.isnan(reference):
        return None
    if reference == 0:
        raise AdapterError("reference value is zero; relative difference undefined")
    return candidate / reference - 1.0


def seed_statistics(
    values_per_seed: list[list[float | None]],
) -> list[dict[str, Any] | None]:
    """Per offset: mean over the seeds, se = std / sqrt(K) (None below two seeds), K and the spread.

    values_per_seed[k][i] is the value of offset i for seed k (None when undefined). Returns one entry
    per offset (None when no seed has a value there).
    """
    stats: list[dict[str, Any] | None] = []
    if not values_per_seed:
        return stats
    for index in range(len(values_per_seed[0])):
        values = [seed[index] for seed in values_per_seed if seed[index] is not None]
        if not values:
            stats.append(None)
            continue
        count = len(values)
        mean = sum(values) / count
        if count < 2:
            se = None
        else:
            std = math.sqrt(sum((v - mean) ** 2 for v in values) / (count - 1))
            se = std / math.sqrt(count)
        stats.append(
            {
                "mean": mean,
                "se": se,
                "k": count,
                "std": None if se is None else se * math.sqrt(count),
            }
        )
    return stats


def worst_offset(
    stats: list[dict[str, Any] | None],
    offsets: list[tuple[float, float]],
    margin: float,
) -> dict[str, Any] | None:
    """Offset with the largest |mean| / margin: its value, se, offset and the number of offsets used."""
    best = None
    used = 0
    for index, entry in enumerate(stats):
        if entry is None:
            continue
        used += 1
        ratio = abs(entry["mean"]) / margin
        if best is None or ratio > best[0]:
            best = (ratio, index, entry)
    if best is None:
        return None
    _, index, entry = best
    off_x, off_y = offsets[index]
    return {
        "value": entry["mean"],
        "se": entry["se"],
        "k": entry["k"],
        "margin": margin,
        "angle_deg": math.hypot(off_x, off_y),
        "off_x_deg": off_x,
        "off_y_deg": off_y,
        "n_offsets": used,
    }


def centroid_angle_deg(
    eff_flen_cm: float, angle_deg: float, reference_cm: float
) -> float:
    """Angular position (deg) of the image centroid in the focal plane with the model focal length.

    The centroid radius is r = eff_flen * tan(theta) (simtools definition); the angle is
    atan(r / f_ref).
    """
    radius = eff_flen_cm * math.tan(math.radians(angle_deg))
    return math.degrees(math.atan(radius / reference_cm))


def per_seed_deltas(
    sim: dict[str, list], obd: dict[str, list], reference_flen_cm: float
) -> dict[str, list[float | None]]:
    """Per offset relative differences (obdeect/sim_telarray - 1) and the centroid shift in deg.

    Keys: psf_d80, psf_r80 (half of the D80 in both backends: relative value identical), eff_area,
    eff_flen, centroid_shift_deg (obdeect minus sim_telarray centroid angle).
    """
    out: dict[str, list[float | None]] = {
        "psf_d80": [],
        "psf_r80": [],
        "eff_area": [],
        "eff_flen": [],
        "centroid_shift_deg": [],
    }
    for index in range(len(sim["off_x"])):
        out["psf_d80"].append(
            relative_difference(obd["psf_cm"][index], sim["psf_cm"][index])
        )
        half_obd = None if obd["psf_cm"][index] is None else obd["psf_cm"][index] / 2.0
        half_sim = None if sim["psf_cm"][index] is None else sim["psf_cm"][index] / 2.0
        out["psf_r80"].append(relative_difference(half_obd, half_sim))
        out["eff_area"].append(
            relative_difference(obd["eff_area"][index], sim["eff_area"][index])
        )
        out["eff_flen"].append(
            relative_difference(obd["eff_flen"][index], sim["eff_flen"][index])
        )
        angle = math.hypot(sim["off_x"][index], sim["off_y"][index])
        flen_obd, flen_sim = obd["eff_flen"][index], sim["eff_flen"][index]
        if angle <= 1e-12 or flen_obd is None or flen_sim is None:
            out["centroid_shift_deg"].append(None)
        else:
            out["centroid_shift_deg"].append(
                centroid_angle_deg(flen_obd, angle, reference_flen_cm)
                - centroid_angle_deg(flen_sim, angle, reference_flen_cm)
            )
    return out


def requirement_values(
    table: dict[str, list], fov_radius_deg: float
) -> dict[str, float | None]:
    """Requirement observables of one backend (one seed).

    theta80_deg: largest D80 (deg) over offsets within 0.4 x FoV diameter (= 0.8 x FoV radius).
    area_min_fov_m2: smallest effective mirror area over offsets within the FoV radius.
    flen_mean_cm: mean effective focal length over the offsets off axis.
    """
    angles = [
        math.hypot(x, y) for x, y in zip(table["off_x"], table["off_y"], strict=True)
    ]
    region = [i for i, a in enumerate(angles) if a <= 0.8 * fov_radius_deg + 1e-9]
    fov = [i for i, a in enumerate(angles) if a <= fov_radius_deg + 1e-9]
    if not region or not fov:
        raise AdapterError("no offsets inside the FoV; extend the scan")
    flen = [
        table["eff_flen"][i]
        for i, a in enumerate(angles)
        if a > 1e-12 and table["eff_flen"][i] is not None
    ]
    return {
        "theta80_deg": max(table["psf_deg"][i] for i in region),
        "area_min_fov_m2": min(table["eff_area"][i] for i in fov),
        "flen_mean_cm": sum(flen) / len(flen) if flen else None,
    }


def requirement_deltas(
    sim_req: list[dict[str, float | None]], obd_req: list[dict[str, float | None]]
) -> dict[str, list[float | None]]:
    """Per seed relative differences of the requirement observables (obdeect/sim_telarray - 1)."""
    return {
        "theta80": [
            relative_difference(o["theta80_deg"], s["theta80_deg"])
            for s, o in zip(sim_req, obd_req, strict=True)
        ],
        "area_min_fov": [
            relative_difference(o["area_min_fov_m2"], s["area_min_fov_m2"])
            for s, o in zip(sim_req, obd_req, strict=True)
        ],
    }


def mean_of(values: list[float | None]) -> float | None:
    """Mean of the defined values (None when none is defined)."""
    defined = [v for v in values if v is not None]
    return sum(defined) / len(defined) if defined else None


def interpolate_axis(table: dict[str, list], quantity: str, angle_deg: float) -> float:
    """Linear interpolation of a quantity along the +x axis (offsets with y = 0, x >= 0)."""
    points = sorted(
        (x, value)
        for x, y, value in zip(
            table["off_x"], table["off_y"], table[quantity], strict=True
        )
        if abs(y) < 1e-12 and x >= -1e-12 and value is not None
    )
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    if not xs or angle_deg < xs[0] - 1e-9 or angle_deg > xs[-1] + 1e-9:
        raise AdapterError(f"offset {angle_deg} deg outside the scanned +x axis")
    return float(_interp(angle_deg, xs, ys))


def _interp(x: float, xs: list[float], ys: list[float]) -> float:
    for (x0, y0), (x1, y1) in zip(
        zip(xs, ys, strict=False), zip(xs[1:], ys[1:], strict=False), strict=False
    ):
        if x0 <= x <= x1:
            if x1 == x0:
                return y0
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return ys[-1]


def apply_injection(
    table: dict[str, list], inject_scale: float, inject_psf_scale: float
) -> dict[str, list]:
    """Candidate table with the injected errors (effective area x scale, D80 x scale)."""
    out = {key: list(values) for key, values in table.items()}
    if inject_scale != 1.0:
        out["eff_area"] = [
            None if v is None else v * inject_scale for v in out["eff_area"]
        ]
    if inject_psf_scale != 1.0:
        out["psf_cm"] = [
            None if v is None else v * inject_psf_scale for v in out["psf_cm"]
        ]
        out["psf_deg"] = [
            None if v is None else v * inject_psf_scale for v in out["psf_deg"]
        ]
    return out


# --------------------------------------------------------------------------------------------
# Simtools execution and IO (not unit-tested; the container run is the check)
# --------------------------------------------------------------------------------------------


def read_backend(directory: Path) -> dict[str, list]:
    """Table of one backend: simtools columns (sv._table) and psf_deg read from the same ECSV."""
    import astropy.units as u
    from astropy.table import QTable

    table = sv._table(directory)
    files = sorted(directory.glob("results/*.ecsv"))
    qtable = QTable.read(files[0], format="ascii.ecsv")
    table["psf_deg"] = [float(v) for v in qtable["psf_deg"].to_value(u.deg)]
    return table


def write_offset_file(path: Path, offsets: list[tuple[float, float]]) -> Path:
    """ECSV file with the x, y offset columns (deg) read by simtools (offset_file)."""
    from astropy.table import Table

    table = Table(
        {"x": [x for x, _ in offsets], "y": [y for _, y in offsets]},
        names=("x", "y"),
    )
    table["x"].unit = "deg"
    table["y"].unit = "deg"
    table.write(path, format="ascii.ecsv", overwrite=True)
    return path


def simulation_models_root() -> Path:
    """Directory that holds the simulation-models/ folder (simtools' storage root).

    common.models_root() may return the inner checkout (the directory with productions/); simtools
    needs its parent, the storage root that contains simulation-models/productions.
    """
    root = common.models_root()
    if (root / "simulation-models" / "productions").is_dir():
        return root
    if root.name == "simulation-models" and (root / "productions").is_dir():
        return root.parent
    return root


def scan_options(
    telescope: str,
    site: str,
    model_version: str,
    *,
    source_distance_km: float,
    zenith_deg: float,
    max_offset_deg: float,
    step_deg: float,
    offset_file: Path,
    seeds: tuple[int, int],
    number_of_photons: int | None,
) -> dict[str, Any]:
    """simtools-validate-optics configuration (backend and output path are set by run_simtools)."""
    options: dict[str, Any] = {
        "site": site,
        "telescope": telescope,
        "model_version": model_version,
        "simulation_models_path": str(simulation_models_root()),
        "zenith_angle": zenith_deg,
        "source_distance": source_distance_km,
        "max_offset": max_offset_deg,
        "offset_step": step_deg,
        "offset_file": str(offset_file),
        "simulation_seed": [seeds[0], seeds[1]],
        "max_workers": 2,
    }
    if number_of_photons is not None:
        options["number_of_photons"] = number_of_photons
    return options


def execute(
    *,
    telescope: str,
    site: str,
    fov_diameter_deg: float,
    output: Path,
    source_distance_km: float = 10.0,
    seeds: int = DEFAULT_SEEDS,
    step_deg: float = DEFAULT_STEP_DEG,
    max_offset_deg: float | None = None,
    diagonals: bool = False,
    zenith_deg: float = 20.0,
    model_version: str = "8.0.0",
    number_of_photons: int | None = None,
    null_reference: bool = False,
    inject_scale: float = 1.0,
    inject_psf_scale: float = 1.0,
    runner=sv.run_simtools,
) -> tuple[dict[str, float | int | None], dict[str, Any]]:
    """Run the scan for K seed pairs, compute the gate quantities and requirement observables.

    runner(application, options, backend, directory) runs one simtools application (tests replace it).
    Returns (metrics, details); the caller writes them.
    """
    if seeds < 2:
        raise AdapterError("at least two seeds are needed for a standard error")
    family = family_of(telescope)
    fov_radius = fov_diameter_deg / 2.0
    if max_offset_deg is None:
        max_offset_deg = scan_max_offset(fov_diameter_deg, step_deg)
    offsets = offset_grid(max_offset_deg, step_deg, diagonals=diagonals)
    output.mkdir(parents=True, exist_ok=True)
    offset_file = write_offset_file(output / "offsets.ecsv", offsets)
    reference_flen = MODEL_FOCAL_LENGTH_CM[family]

    sim_tables: list[dict[str, list]] = []
    cand_tables: list[dict[str, list]] = []
    for k in range(seeds):
        instrument_seed = INSTRUMENT_SEED_BASE + k
        simulation_seed = SIMULATION_SEED_BASE + k
        seed_dir = output / f"seed{k:02d}"
        common_options = scan_options(
            telescope,
            site,
            model_version,
            source_distance_km=source_distance_km,
            zenith_deg=zenith_deg,
            max_offset_deg=max_offset_deg,
            step_deg=step_deg,
            offset_file=offset_file,
            seeds=(instrument_seed, simulation_seed),
            number_of_photons=number_of_photons,
        )
        runner(APPLICATION, common_options, "sim_telarray", seed_dir / "sim_telarray")
        if null_reference:
            null_options = dict(common_options)
            null_options["simulation_seed"] = [
                instrument_seed,
                simulation_seed + NULL_SIMULATION_SHIFT,
            ]
            candidate_dir = seed_dir / "sim_telarray-null"
            runner(APPLICATION, null_options, "sim_telarray", candidate_dir)
        else:
            candidate_dir = seed_dir / "obdeect"
            runner(APPLICATION, common_options, "obdeect", candidate_dir)
        sim_tables.append(_sorted_table(read_backend(seed_dir / "sim_telarray")))
        cand_tables.append(_sorted_table(read_backend(candidate_dir)))

    cand_tables = [
        apply_injection(table, inject_scale, inject_psf_scale) for table in cand_tables
    ]
    return _analyse(
        sim_tables,
        cand_tables,
        offsets=sorted(offsets),
        family=family,
        fov_radius=fov_radius,
        reference_flen=reference_flen,
        params={
            "telescope": telescope,
            "site": site,
            "model_version": model_version,
            "fov_diameter_deg": fov_diameter_deg,
            "source_distance_km": source_distance_km,
            "zenith_deg": zenith_deg,
            "max_offset_deg": max_offset_deg,
            "step_deg": step_deg,
            "diagonals": diagonals,
            "seeds": seeds,
            "number_of_photons": number_of_photons,
            "null_reference": null_reference,
            "inject_scale": inject_scale,
            "inject_psf_scale": inject_psf_scale,
            "candidate": "sim_telarray second simulation seed"
            if null_reference
            else "obdeect",
            "versions": sv._versions(),
        },
    )


def _sorted_table(table: dict[str, list]) -> dict[str, list]:
    """Rows sorted by offset (same order for both backends)."""
    return sv._sorted(table)


def _analyse(
    sim_tables: list[dict[str, list]],
    cand_tables: list[dict[str, list]],
    *,
    offsets: list[tuple[float, float]],
    family: str,
    fov_radius: float,
    reference_flen: float,
    params: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Pure analysis of the per-seed tables (sorted by offset, candidate already injected)."""
    sorted_offsets = [
        (t["off_x"][i], t["off_y"][i])
        for t in sim_tables[:1]
        for i in range(len(t["off_x"]))
    ]
    if sorted_offsets and len(sorted_offsets) != len(offsets):
        raise AdapterError("scan offsets do not match the tables")
    deltas = [
        per_seed_deltas(s, c, reference_flen)
        for s, c in zip(sim_tables, cand_tables, strict=True)
    ]
    gate: dict[str, dict] = {}
    rows_stats: dict[str, list] = {}
    for quantity in (
        "psf_d80",
        "psf_r80",
        "eff_area",
        "eff_flen",
        "centroid_shift_deg",
    ):
        stats = seed_statistics([d[quantity] for d in deltas])
        rows_stats[quantity] = stats
        margin = MARGINS.get(quantity, MARGINS.get(quantity.replace("_deg", "")))
        gate[quantity] = worst_offset(stats, sorted_offsets, margin)

    # Requirement-level observables (per seed, both backends).
    sim_req = [requirement_values(t, fov_radius) for t in sim_tables]
    obd_req = [requirement_values(t, fov_radius) for t in cand_tables]
    req_deltas = requirement_deltas(sim_req, obd_req)
    metrics: dict[str, Any] = {
        "n_offsets": len(sorted_offsets),
        "seeds": params["seeds"],
    }
    details: dict[str, Any] = {
        "reference_class": "sim_telarray (parity, class B)",
        "statistics": (
            "se = std / sqrt(K) of the per-seed values (K seed pairs, same pair for both backends)"
        ),
        "margins": MARGINS,
        "worst_rule": "largest |mean| / margin over offsets",
        "statistical_uncertainty": {
            "psf_d80": "seed spread (K seeds)",
            "psf_r80": "seed spread; R80 = D80 / 2, so the relative value equals the D80 value",
            "eff_area": "seed spread (K seeds)",
            "eff_flen": "seed spread (K seeds)",
            "centroid_shift_deg": (
                "seed spread; centroid angle atan(eff_flen tan(theta) / f_ref), f_ref the model "
                "focal length; radial only (simtools writes no centroid positions)"
            ),
        },
        "not_implemented": {
            "D95": "simtools writes no 95 % containment (photon lists needed)",
            "time_spread": "B-MST-0140 needs arrival times; not in simtools optics validation",
            "total_efficiency": "A-PERF-2025 total efficiency: separate camera workflow",
        },
        "params": params,
        "worst": gate,
    }
    for quantity, stats in rows_stats.items():
        worst = gate[quantity]
        name = {
            "psf_d80": "psf_d80_rel",
            "psf_r80": "psf_r80_rel",
            "eff_area": "eff_area_rel",
            "eff_flen": "eff_flen_rel",
            "centroid_shift_deg": "centroid_shift_deg",
        }[quantity]
        if worst is None:
            raise AdapterError(f"no defined values for {quantity}")
        metrics[f"{name}_worst"] = worst["value"]
        metrics[f"{name}_worst_se"] = worst["se"]
        metrics[f"{name}_worst_angle_deg"] = worst["angle_deg"]
        metrics[f"{name}_margin"] = worst["margin"]
        metrics[f"{name}_n_offsets"] = worst["n_offsets"]
        metrics[f"{name}_exceeded_offsets"] = sum(
            1
            for entry in stats
            if entry is not None and abs(entry["mean"]) > worst["margin"]
        )

    theta_sim = [r["theta80_deg"] for r in sim_req]
    theta_obd = [r["theta80_deg"] for r in obd_req]
    area_sim = [r["area_min_fov_m2"] for r in sim_req]
    area_obd = [r["area_min_fov_m2"] for r in obd_req]
    metrics["theta80_sim_deg"] = mean_of(theta_sim)
    metrics["theta80_obd_deg"] = mean_of(theta_obd)
    metrics["theta80_rel"] = mean_of(req_deltas["theta80"])
    metrics["theta80_rel_se"] = _se_of(req_deltas["theta80"])
    metrics["theta80_req_met_sim"] = int(
        metrics["theta80_sim_deg"] < THETA80_REQUIREMENT_DEG
    )
    metrics["theta80_req_met_obd"] = int(
        metrics["theta80_obd_deg"] < THETA80_REQUIREMENT_DEG
    )
    metrics["area_min_fov_sim_m2"] = mean_of(area_sim)
    metrics["area_min_fov_obd_m2"] = mean_of(area_obd)
    metrics["area_min_fov_rel"] = mean_of(req_deltas["area_min_fov"])
    metrics["area_min_fov_rel_se"] = _se_of(req_deltas["area_min_fov"])
    if family in AREA_REQUIREMENT_M2:
        requirement = AREA_REQUIREMENT_M2[family]
        metrics["area_min_fov_req_m2"] = requirement
        metrics["area_req_met_sim"] = int(metrics["area_min_fov_sim_m2"] > requirement)
        metrics["area_req_met_obd"] = int(metrics["area_min_fov_obd_m2"] > requirement)
    flen_sim = mean_of([r["flen_mean_cm"] for r in sim_req])
    flen_obd = mean_of([r["flen_mean_cm"] for r in obd_req])
    metrics["f_eff_sim_cm"] = flen_sim
    metrics["f_eff_obd_cm"] = flen_obd
    metrics["f_eff_model_rel_sim"] = flen_sim / reference_flen - 1.0
    metrics["f_eff_model_rel_obd"] = flen_obd / reference_flen - 1.0

    # Measurement comparisons (record only): values of the mean over seeds at the given offsets.
    measurement_rows = []
    for name, angle, quantity, reference, sigma in MEASUREMENTS.get(family, ()):
        try:
            sim_value = _mean_interp(sim_tables, quantity, angle)
            obd_value = _mean_interp(cand_tables, quantity, angle)
        except AdapterError:
            # The reference offset lies outside this scan (for example a short test scan).
            sim_value = obd_value = None
        metrics[f"meas_{name}_ref"] = reference
        metrics[f"meas_{name}_sim"] = sim_value
        metrics[f"meas_{name}_obd"] = obd_value
        measurement_rows.append(
            {
                "name": name,
                "angle_deg": angle,
                "reference": reference,
                "sigma": sigma,
                "sim": sim_value,
                "obd": obd_value,
            }
        )
    details["measurements"] = measurement_rows
    details["requirements"] = {
        "theta80": {
            "definition": "max D80 (deg) over offsets <= 0.4 FoV diameter",
            "limit_deg": THETA80_REQUIREMENT_DEG,
            "status": "record",
        },
        "area_min_fov": {
            "definition": "min effective area over offsets <= FoV radius",
            "limit_m2": AREA_REQUIREMENT_M2.get(family),
            "status": "record",
        },
    }
    details["rows"] = [
        {
            "off_x_deg": x,
            "off_y_deg": y,
            "angle_deg": math.hypot(x, y),
            **{
                f"{q}_mean": (rows_stats[q][i]["mean"] if rows_stats[q][i] else None)
                for q in rows_stats
            },
            **{
                f"{q}_se": (rows_stats[q][i]["se"] if rows_stats[q][i] else None)
                for q in rows_stats
            },
        }
        for i, (x, y) in enumerate(sorted_offsets)
    ]
    return metrics, details


def _se_of(per_seed: list[float | None]) -> float | None:
    """Standard error of the seed mean of one scalar observable: std / sqrt(K), None below 2 seeds."""
    values = [v for v in per_seed if v is not None]
    if len(values) < 2:
        return None
    mean = sum(values) / len(values)
    std = math.sqrt(sum((v - mean) ** 2 for v in values) / (len(values) - 1))
    return std / math.sqrt(len(values))


def _mean_interp(tables: list[dict[str, list]], quantity: str, angle: float) -> float:
    """Seed-mean of a quantity interpolated along +x at angle (used for the measurement comparisons)."""
    values = [
        interpolate_axis(
            t, quantity if quantity != "psf_half_deg" else "psf_deg", angle
        )
        for t in tables
    ]
    if quantity == "psf_half_deg":
        values = [v / 2.0 for v in values]
    return sum(values) / len(values)


# --------------------------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--telescope", required=True)
    parser.add_argument("--site", default=None)
    parser.add_argument(
        "--fov-diameter", type=float, required=True, help="FoV diameter, deg"
    )
    parser.add_argument(
        "--source-distance-km",
        type=float,
        default=10.0,
        help="source distance, km (1e7 km stands for infinity)",
    )
    parser.add_argument("--seeds", type=int, default=DEFAULT_SEEDS)
    parser.add_argument("--step", type=float, default=DEFAULT_STEP_DEG)
    parser.add_argument(
        "--max-offset", type=float, default=None, help="deg; default FoV edge + 0.5 deg"
    )
    parser.add_argument("--diagonals", action="store_true")
    parser.add_argument("--zenith", type=float, default=20.0)
    parser.add_argument("--model-version", default="8.0.0")
    parser.add_argument("--number-of-photons", type=int, default=None)
    parser.add_argument("--null-reference", action="store_true")
    parser.add_argument("--inject-scale", type=float, default=1.0)
    parser.add_argument("--inject-psf-scale", type=float, default=1.0)
    parser.add_argument("--work", type=Path, default=Path("scan"))
    args = parser.parse_args(argv)
    try:
        site = args.site or SITE_FOR_FAMILY[family_of(args.telescope)]
        metrics, details = execute(
            telescope=args.telescope,
            site=site,
            fov_diameter_deg=args.fov_diameter,
            output=args.work,
            source_distance_km=args.source_distance_km,
            seeds=args.seeds,
            step_deg=args.step,
            max_offset_deg=args.max_offset,
            diagonals=args.diagonals,
            zenith_deg=args.zenith,
            model_version=args.model_version,
            number_of_photons=args.number_of_photons,
            null_reference=args.null_reference,
            inject_scale=args.inject_scale,
            inject_psf_scale=args.inject_psf_scale,
        )
        common.write_results(metrics, details, Path.cwd())
        return 0
    except (AdapterError, sv.AdapterError, OSError, ValueError) as exc:
        print(f"optics scan adapter: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
