"""Optics scan with seed uncertainties: obdeect vs sim_telarray through simtools-validate-optics.

For K seed pairs (instrument and simulation seed, the same pair for both backends) the scan runs
simtools-validate-optics with sim_telarray and with obdeect over the offset grid (x and y axes,
plus the diagonals when requested). Per offset and per seed the relative differences
obdeect/sim_telarray - 1 of PSF D80, effective area and effective focal length are formed. The mean
over the seeds is the value; its standard error is the spread over the seeds, se = std / sqrt(K),
with K - 1 degrees of freedom. The worst offset of each quantity by equivalence verdict
(gates.worst_by_verdict, margins from the case) gives the gate quantities <name>_worst,
<name>_worst_se and <name>_dof.

Records: theta80 (largest D80 in degrees over offsets within 0.4 x FoV diameter, B-MST-0130), the
minimum effective mirror area over the FoV (B-MST-0110, SST > 5 m2) and the mean effective focal
length against the model value.

Not in this adapter: the photon arrival-time spread (B-MST-0140), the total efficiency (A-PERF-2025)
and the D95 containment (simtools does not write it; the photon lists would be needed).

Variants: null_reference replaces obdeect by a second sim_telarray run with the simulation seed
shifted by NULL_SIMULATION_SHIFT; inject_scale multiplies the candidate effective area and
inject_psf_scale the candidate D80 (analysis level, after simtools).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

from obdeect_validation import gates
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
#: Gated quantities (name in the adapter -> name of the gate quantity in the case file).
GATE_NAMES = {
    "psf_d80": "psf_d80_rel",
    "eff_area": "eff_area_rel",
    "eff_flen": "eff_flen_rel",
}
#: LST-OPT-03: "off-axis change < 1 m^2" over the off-axis range of the PSF scan (lst.md, 0..2.5 deg).
AREA_CHANGE_ANGLE_DEG = 2.5
#: Requirement-level observables (records).
THETA80_DEFINITION = "max D80 (deg) over offsets <= 0.4 FoV diameter (0.8 FoV radius)"
SITE_FOR_FAMILY = {"LST": "North", "MST": "North", "SST": "South"}
#: Model effective focal length (cm), 8.0.0 (lst.md, mst-structure.md, sst.md).
MODEL_FOCAL_LENGTH_CM = {"LST": 2923.7, "MST": 1644.51, "SST": 215.191}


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
    """Per offset: mean over the seeds, se = std / sqrt(K) (None below two seeds), and K.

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
        mean, se = gates.cluster_mean_se(values)
        stats.append(
            {
                "mean": mean,
                "se": None if math.isinf(se) else se,
                "k": len(values),
            }
        )
    return stats


def per_seed_deltas(
    sim: dict[str, list], obd: dict[str, list]
) -> dict[str, list[float | None]]:
    """Per offset relative differences obdeect/sim_telarray - 1 of D80, effective area and focal length."""
    return {
        "psf_d80": [
            relative_difference(o, s)
            for o, s in zip(obd["psf_cm"], sim["psf_cm"], strict=True)
        ],
        "eff_area": [
            relative_difference(o, s)
            for o, s in zip(obd["eff_area"], sim["eff_area"], strict=True)
        ],
        "eff_flen": [
            relative_difference(o, s)
            for o, s in zip(obd["eff_flen"], sim["eff_flen"], strict=True)
        ],
    }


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


def area_summary(
    tables: list[dict[str, list]], max_angle_deg: float
) -> dict[str, float]:
    """Seed-mean effective area on axis and its largest change within max_angle_deg [m^2]."""
    angles = [
        math.hypot(x, y)
        for x, y in zip(tables[0]["off_x"], tables[0]["off_y"], strict=True)
    ]
    means = [
        sum(t["eff_area"][i] for t in tables) / len(tables) for i in range(len(angles))
    ]
    inside = [
        m for a, m in zip(angles, means, strict=True) if a <= max_angle_deg + 1e-9
    ]
    return {
        "area_on_axis_m2": means[min(range(len(angles)), key=angles.__getitem__)],
        "area_offaxis_change_m2": max(inside) - min(inside),
    }


def mean_of(values: list[float | None]) -> float | None:
    """Mean of the defined values (None when none is defined)."""
    defined = [v for v in values if v is not None]
    return sum(defined) / len(defined) if defined else None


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


def parse_margins(text: str) -> dict[str, float]:
    """Equivalence margins from the command line: JSON object with psf_d80, eff_area, eff_flen."""
    try:
        value = json.loads(text)
    except json.JSONDecodeError as exc:
        raise AdapterError(f"--margins is not JSON: {exc}") from exc
    if not isinstance(value, dict) or set(value) != set(GATE_NAMES):
        raise AdapterError(f"--margins must define exactly {', '.join(GATE_NAMES)}")
    for key, margin in value.items():
        if (
            isinstance(margin, bool)
            or not isinstance(margin, (int, float))
            or not margin > 0
        ):
            raise AdapterError(f"--margins.{key} must be a positive number")
    return {key: float(margin) for key, margin in value.items()}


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
    margins: dict[str, float],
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
    """Run the scan for K seed pairs, compute the gate quantities and records.

    margins: equivalence margin per gated quantity (psf_d80, eff_area, eff_flen; the case holds the
    same values); used to choose the worst offset.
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
        margins=margins,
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
    margins: dict[str, float],
    params: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Pure analysis of the per-seed tables (sorted by offset, candidate already injected)."""
    if len(sim_tables) != len(cand_tables) or len(sim_tables) < 2:
        raise AdapterError("two backends and at least two seeds are needed")
    k_seeds = len(sim_tables)
    sorted_offsets = [
        (t["off_x"][i], t["off_y"][i])
        for t in sim_tables[:1]
        for i in range(len(t["off_x"]))
    ]
    if len(sorted_offsets) != len(offsets):
        raise AdapterError("scan offsets do not match the tables")
    deltas = [
        per_seed_deltas(s, c) for s, c in zip(sim_tables, cand_tables, strict=True)
    ]

    metrics: dict[str, Any] = {"n_offsets": len(sorted_offsets), "seeds": k_seeds}
    rows_stats: dict[str, list] = {}
    worst_info: dict[str, Any] = {}
    for quantity, name in GATE_NAMES.items():
        stats = seed_statistics([d[quantity] for d in deltas])
        rows_stats[quantity] = stats
        defined = [(i, s) for i, s in enumerate(stats) if s is not None]
        if not defined:
            raise AdapterError(f"no defined values for {quantity}")
        rows = [{"value": s["mean"], "se": s["se"]} for _, s in defined]
        worst = gates.worst_by_verdict(rows, margins[quantity], dof=k_seeds - 1)
        index = defined[worst["index"]][0]
        off_x, off_y = sorted_offsets[index]
        metrics[f"{name}_worst"] = worst["value"]
        metrics[f"{name}_worst_se"] = worst["se"]
        metrics[f"{name}_dof"] = k_seeds - 1
        worst_info[quantity] = {
            "verdict": worst["verdict"],
            "margin": margins[quantity],
            "off_x_deg": off_x,
            "off_y_deg": off_y,
            "angle_deg": math.hypot(off_x, off_y),
        }

    # Records: requirement-level observables (per seed, both backends) and the focal length.
    sim_req = [requirement_values(t, fov_radius) for t in sim_tables]
    obd_req = [requirement_values(t, fov_radius) for t in cand_tables]
    req_deltas = requirement_deltas(sim_req, obd_req)
    metrics["theta80_rel"] = mean_of(req_deltas["theta80"])
    theta80_stats = seed_statistics([[v] for v in req_deltas["theta80"]])[0]
    metrics["theta80_rel_se"] = theta80_stats["se"]
    metrics["theta80_rel_dof"] = theta80_stats["k"] - 1
    metrics["theta80_deg_sim"] = mean_of([r["theta80_deg"] for r in sim_req])
    metrics["theta80_deg_obd"] = mean_of([r["theta80_deg"] for r in obd_req])

    # Effective area of each tool (LST-OPT-03: change within the scanned PSF field).
    for tool, tables in (("sim", sim_tables), ("obd", cand_tables)):
        for name, value in area_summary(tables, AREA_CHANGE_ANGLE_DEG).items():
            metrics[f"{name.removesuffix('_m2')}_{tool}_m2"] = value
    metrics["area_min_fov_rel"] = mean_of(req_deltas["area_min_fov"])
    flen_sim = mean_of([r["flen_mean_cm"] for r in sim_req])
    flen_obd = mean_of([r["flen_mean_cm"] for r in obd_req])
    metrics["f_eff_model_rel_sim"] = flen_sim / reference_flen - 1.0
    metrics["f_eff_model_rel_obd"] = flen_obd / reference_flen - 1.0

    details: dict[str, Any] = {
        "reference_class": "sim_telarray (parity, class B)",
        "statistics": (
            "se = std / sqrt(K) of the per-seed values (K seed pairs, same pair for both backends); "
            "dof = K - 1 for the equivalence quantile"
        ),
        "margins": margins,
        "worst_rule": "worst offset by equivalence verdict (gates.worst_by_verdict)",
        "worst": worst_info,
        "not_implemented": {
            "D95": "simtools writes no 95 % containment (photon lists needed)",
            "time_spread": "B-MST-0140 needs arrival times; not in simtools optics validation",
            "total_efficiency": "A-PERF-2025 total efficiency: separate camera workflow",
        },
        "params": params,
        "requirements": {
            "theta80": {"definition": THETA80_DEFINITION, "status": "record"},
            "area_min_fov": {
                "definition": "min effective area over offsets <= FoV radius",
                "status": "record",
            },
        },
        "rows": [
            {
                "off_x_deg": x,
                "off_y_deg": y,
                "angle_deg": math.hypot(x, y),
                **{
                    f"{q}_mean": (
                        rows_stats[q][i]["mean"] if rows_stats[q][i] else None
                    )
                    for q in rows_stats
                },
                **{
                    f"{q}_se": (rows_stats[q][i]["se"] if rows_stats[q][i] else None)
                    for q in rows_stats
                },
            }
            for i, (x, y) in enumerate(sorted_offsets)
        ],
    }
    return metrics, details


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
    parser.add_argument(
        "--margins",
        required=True,
        help='equivalence margins as JSON, e.g. {"psf_d80": 0.02, "eff_area": 0.005, "eff_flen": 0.0005}',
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
            margins=parse_margins(args.margins),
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
