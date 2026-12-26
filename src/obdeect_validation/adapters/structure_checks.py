"""MST structure and optics checks (validation plan mst-structure.md).

Subcommands, all for one MST telescope of model 8.0.0:

- import (MST-IMP-04): every row of the telescope_structure table against the obstacle of the same
  name in the compiled obdeect model (end points, diameter, polyhedron corners; the dish frame is
  shifted by mirror_offset). Needs a checkout with telescope_structure (simulation-models-dev).
- explicit (MST-OPT-03, MST-REQ-01, MST-REQ-05; obdeect only): geometric effective area and on-axis
  and 2.8 deg D80 of the explicit structure model, with and without all obstacles, at 60 deg
  elevation, source at 10 km. The case gates them against the CSS study values.
- rods (MST-OPT-11): obdeect with the cylinders of telescope_structure vs sim_telarray built here
  with -DRAYTRACING_INTERSECT_RODS and the same cylinders (sim_telarray has no polyhedra, so both
  sides drop them). No telescope_transmission on either side.
- facets (MST-OPT-07): D80 vs off-axis for 84, 86, 88 and 90 facets, obdeect vs sim_telarray with
  the same modified mirror list.
- timespread (MST-REQ-03): rms photon arrival time in the focal plane vs off-axis, obdeect vs
  sim_telarray.

rods, facets and timespread trace a star in both tools with the same pointing, distance and number of
photons and analyse both with simtools' PSFImage (D80 about the centroid, area = detected / thrown x
sampled area). The sim_telarray command line is the one simtools uses (taken from its log).
Variants: --null-reference replaces obdeect by sim_telarray with another simulation seed;
--inject-scale scales the candidate D80 and time rms up and the area down by that factor.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import shutil
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import common

MODEL_VERSION = "8.0.0"
SITE = {"N": "North", "S": "South"}
SEEDS = 5
PHOTONS = 100_000
SOURCE_DISTANCE_KM = 10.0
ZENITH_DEG = 20.0
#: MST-REQ-05: 60 deg elevation.
EXPLICIT_ZENITH_DEG = 30.0
NULL_SEED_SHIFT = 500
FACET_COUNTS = (84, 86, 88, 90)
#: Lattice pitch of the MST facet positions [cm] (mirror_list: x = i dx, y = j dy, i + j even).
LATTICE_CM = (62.08, 107.53)
MODE3_SOURCE = Path("/opt/mode3-src")
HESSIO_PATH = "/opt/hessio-src/hessioxxx"
DEFINES = (
    "-DCTA_PROD6 -DMAXIMUM_TELESCOPES=99 -DWITH_GSL -DWITH_GSL_RNG "
    "-DRAYTRACING_INTERSECT_RODS"
)


# ---------------------------------------------------------------- pure functions


def area_row(line: bytes) -> tuple[int, float]:
    """Thrown photons and sampled area [m^2] of an imaging-list header line."""
    words = line.split()
    return int(words[4]), float(words[14])


def parse_imaging_list(path: Path) -> dict:
    """Positions [cm], arrival times [ns], thrown photons and sampled area of a sim_telarray list."""
    x, y, t = [], [], []
    thrown, area = 0, None
    with open(path, "rb") as handle:
        for line in handle:
            if b"falling on an area of" in line:
                n, area = area_row(line)
                thrown += n
            elif line.strip() and b"#" not in line:
                words = line.split()
                x.append(float(words[2]))
                y.append(float(words[3]))
                t.append(float(words[7]))
    if not x or area is None:
        raise ValueError(f"no photons or no area line in {path}")
    return {
        "x": np.asarray(x),
        "y": np.asarray(y),
        "t": np.asarray(t),
        "thrown": thrown,
        "area_m2": area,
    }


def image_values(photons: dict) -> dict:
    """D80 [cm] about the centroid (simtools PSFImage), geometric area [m^2], time rms [ns]."""
    from simtools.ray_tracing.psf_analysis import PSFImage

    image = PSFImage()
    image.set_photon_positions(
        photons["x"], photons["y"], photons["thrown"], photons["area_m2"]
    )
    return {
        "d80_cm": float(image.get_psf(0.8)),
        "area_m2": float(image.get_effective_area()),
        "time_rms_ns": float(np.std(photons["t"])),
    }


def facet_list(xy: np.ndarray, count: int) -> tuple[list[int], list[tuple]]:
    """Facets to keep (row indices) and positions to add [cm] to reach count facets.

    Fewer facets: drop the outermost (ties by x, y). More facets: add the empty lattice sites
    nearest the dish centre among those beyond 0.8 of the outermost facet radius (outer ring; the
    central hole stays empty).
    """
    radius = np.hypot(xy[:, 0], xy[:, 1])
    order = sorted(range(len(xy)), key=lambda i: (radius[i], xy[i, 0], xy[i, 1]))
    if count <= len(xy):
        return sorted(order[:count]), []
    dx, dy = LATTICE_CM
    used = {(round(x / dx), round(y / dy)) for x, y in xy}
    empty = []
    for i in range(-14, 15):
        for j in range(-9, 10):
            r = math.hypot(i * dx, j * dy)
            if (i + j) % 2 == 0 and (i, j) not in used and r > 0.8 * radius.max():
                empty.append((r, i, j))
    add = [(i * dx, j * dy) for _, i, j in sorted(empty)[: count - len(xy)]]
    if len(add) != count - len(xy):
        raise ValueError(f"no lattice sites for {count} facets")
    return list(range(len(xy))), add


def structure_differences(rows: list[dict], obstacles: dict, offset_m: float) -> dict:
    """Largest geometry differences of the compiled obstacles against the table rows."""
    unmatched, worst = [], 0.0
    for row in rows:
        obstacle = obstacles.get(row["id"])
        shape = {"cylinder": "cylinder", "convex_polyhedron": "polyhedron"}.get(
            row["shape"]
        )
        if obstacle is None or obstacle["shape"] != shape:
            unmatched.append(row["id"])
            continue
        points = []
        for i in range(1, 9):
            if f"x{i}" in row and not math.isnan(row[f"x{i}"]):
                points.append([row[f"x{i}"], row[f"y{i}"], row[f"z{i}"] - offset_m])
        if shape == "cylinder":
            compiled = [obstacle["start_m"], obstacle["end_m"]]
            worst = max(worst, abs(obstacle["diameter_m"] - row["diameter"]))
        else:
            compiled = obstacle["vertices_m"]
        if len(compiled) != len(points):
            unmatched.append(row["id"])
            continue
        worst = max(worst, float(np.max(np.abs(np.subtract(compiled, points)))))
    return {"unmatched": unmatched, "max_error_m": worst}


def rod_lines(rows: list[dict]) -> str:
    """sim_telarray MASTS_File content [cm] of the cylinder rows."""
    lines = []
    for row in rows:
        if row["shape"] != "cylinder":
            continue
        a = ",".join(f"{100 * row[k]:.3f}" for k in ("x1", "y1", "z1"))
        b = ",".join(f"{100 * row[k]:.3f}" for k in ("x2", "y2", "z2"))
        lines.append(f"{a} {b} {100 * row['diameter']:.3f}")
    return "\n".join(lines) + "\n"


def paired_relative(
    reference: list[dict], candidate: list[dict], quantity: str
) -> tuple[float, float]:
    """Mean over seeds of candidate / reference - 1, and its standard error."""
    values = [
        c[quantity] / r[quantity] - 1.0
        for r, c in zip(reference, candidate, strict=True)
    ]
    mean, se = gates.cluster_mean_se(values)
    return mean, se


def worst_metrics(rows: list[dict], name: str, margin: float, metrics: dict) -> None:
    """Gate metrics <name>_worst, _worst_se, _dof from rows with value and se."""
    worst = gates.worst_by_verdict(rows, margin, dof=rows[0]["dof"])
    metrics[f"{name}_worst"] = worst["value"]
    metrics[f"{name}_worst_se"] = worst["se"]
    metrics[f"{name}_dof"] = rows[0]["dof"]


# ---------------------------------------------------------------- obdeect


def _records(telescope: str):
    from obdeect.ray_tracing.importers.simulation_models import read_telescope

    return read_telescope(common.models_root(), telescope, MODEL_VERSION)


def obdeect_model(
    telescope: str, seed: int, zenith: float = ZENITH_DEG, files: dict | None = None
):
    """obdeect optical model; files replaces the text of named parameter files."""
    from obdeect.ray_tracing import optical_model_from_records

    loaded = _records(telescope)
    replaced = files or {}
    return optical_model_from_records(
        loaded.records,
        lambda name: replaced.get(name) or loaded.read_file(name),
        configuration_seed=seed,
        zenith_deg=zenith,
        propagation_group_index=loaded.propagation_group_index,
        camera_window="flat",
    )


def modified_model(model, shapes: tuple[str, ...] | None):
    """Copy without the structure polyhedra (shapes=("polyhedron",)) or all obstacles (None)."""
    from obdeect.ray_tracing.hashing import model_hash
    from obdeect.ray_tracing.model import OpticalModel

    document = model.document
    optics = document["optics"]
    optics["obscurers"] = (
        []
        if shapes is None
        else [o for o in optics["obscurers"] if o["shape"] not in shapes]
    )
    optics["telescope_transmission"] = None
    document["sha256"] = model_hash(document)
    return OpticalModel(document)


def obdeect_star(
    model,
    offset: tuple[float, float],
    seed: int,
    *,
    zenith: float,
    distance_km: float,
    photons: int,
) -> dict:
    """Detected photons of a star at the camera offset, in the imaging-list layout."""
    from obdeect.ray_tracing.model import DETECTED
    from simtools.ray_tracing.backends.obdeect import star_direction

    sample = model.star_photons(
        photons,
        seed=seed,
        towards_source=star_direction(zenith, *offset),
        distance_m=distance_km * 1000.0,
    )
    traced = model.trace(sample, seed=seed, apply_responses=False)
    keep = traced["status"] == DETECTED
    position = 100.0 * traced["position_m"][keep]
    return {
        "x": position[:, 0],
        "y": position[:, 1],
        "t": traced["time_ns"][keep],
        "thrown": photons,
        "area_m2": model.sampling_area_m2,
    }


def _parameter(records: dict, name: str) -> float:
    """Numeric value of a model parameter record (first element of a list)."""
    value = records[name]["value"]
    return float(value[0] if isinstance(value, list) else value)


def structure_rows(telescope: str) -> tuple[list[dict], float]:
    """Rows of the telescope_structure table [m] and mirror_offset [m]."""
    loaded = _records(telescope)
    if "telescope_structure" not in loaded.files:
        raise ValueError(
            f"{telescope} has no telescope_structure in {common.models_root()} "
            "(simulation-models-dev is needed)"
        )
    table = common.read_ecsv(loaded.files["telescope_structure"])[0]
    names = list(table)
    rows = []
    for i in range(len(table["id"])):
        rows.append(
            {
                k: (
                    str(table[k][i])
                    if k in ("id", "group", "shape")
                    else float(table[k][i])
                )
                for k in names
            }
        )
    offset = 0.0
    if "mirror_offset" in loaded.records:
        unit = loaded.records["mirror_offset"].get("unit")
        offset = (
            _parameter(loaded.records, "mirror_offset")
            * {
                "cm": 0.01,
                "m": 1.0,
            }[unit]
        )
    return rows, offset


# ---------------------------------------------------------------- sim_telarray


class SimtelStar:
    """sim_telarray star runs with the configuration and options simtools uses."""

    def __init__(self, telescope: str, work: Path):
        from obdeect_validation.adapters import optics_scan as scan
        from obdeect_validation.adapters import simtools_validate_optics as sv

        work.mkdir(parents=True, exist_ok=True)
        offsets = scan.write_offset_file(work / "offsets.ecsv", [(0.0, 0.0)])
        options = scan.scan_options(
            telescope,
            SITE[telescope[3]],
            MODEL_VERSION,
            source_distance_km=SOURCE_DISTANCE_KM,
            zenith_deg=ZENITH_DEG,
            max_offset_deg=1.0,
            step_deg=1.0,
            offset_file=offsets,
            seeds=(1, 2),
            number_of_photons=1000,
        )
        sv.run_simtools(scan.APPLICATION, options, "sim_telarray", work / "setup")
        logs = sorted((work / "setup").glob("ray_tracing_log_*.log"))
        if not logs:
            raise ValueError(f"no sim_telarray log in {work / 'setup'}")
        line = next(
            line
            for line in logs[0].read_text(errors="replace").splitlines()
            if "following arguments:" in line
        )
        self.binary = line.split()[1]
        self.args = re.findall(r"\[([^\]]*)\]", line.split("arguments:", 1)[1])
        cfg = Path(self.args[self.args.index("-c") + 1])
        self.cfg_dir = cfg.parent
        self.work = work

    def without_transmission(self) -> None:
        """Configuration with telescope_transmission = 1.

        The structure is traced, and the RAYTRACING_INTERSECT_RODS build reads one value only.
        """
        index = self.args.index("-c") + 1
        cfg = Path(self.args[index])
        text = re.sub(
            r"(?im)^\s*telescope_transmission\s*=.*$",
            "telescope_transmission = 1",
            cfg.read_text(),
        )
        copy = cfg.with_name(f"rods-{cfg.name}")
        copy.write_text(text)
        self.args[index] = str(copy)

    def run(
        self,
        tag: str,
        offset: tuple[float, float],
        seeds: tuple[int, int],
        *,
        zenith: float = ZENITH_DEG,
        distance_km: float = SOURCE_DISTANCE_KM,
        photons: int = PHOTONS,
        extra: tuple[str, ...] = (),
        binary: str | None = None,
    ) -> dict:
        """One star run; returns the parsed imaging list."""
        from simtools.utils.geometry import telescope_pointing

        directory = self.work / tag
        directory.mkdir(parents=True, exist_ok=True)
        listing = directory / "photons.lis"
        listing.unlink(missing_ok=True)
        stars = directory / "stars.lis"
        stars.write_text(f"0. {90.0 - zenith} 1.0 {distance_km}\n")
        theta, phi = telescope_pointing(zenith, *offset)
        replaced = {
            "IMAGING_LIST": listing,
            "stars": stars,
            "telescope_theta": theta,
            "telescope_phi": phi,
            "star_photons": photons,
            "random_seed": f"{seeds[0]},{seeds[1]}",
        }
        argv = []
        for item in self.args:
            key = item.split("=", 1)[0]
            argv.append(f"{key}={replaced[key]}" if key in replaced else item)
        dummy = argv.pop()
        for value in extra:
            argv += ["-C", value]
        common.command([binary or self.binary, *argv, dummy], directory / "run.log")
        result = parse_imaging_list(listing)
        listing.unlink()
        return result


def build_rods_binary(work: Path) -> str:
    """sim_telarray of the image's reference source built with RAYTRACING_INTERSECT_RODS."""
    source = work / "rods-source"
    shutil.copytree(MODE3_SOURCE, source, symlinks=True, dirs_exist_ok=True)
    for directory in ("common", "corsika", "hess"):
        for obj in (source / directory).glob("*.o"):
            obj.unlink()
    (source / "sim_telarray").unlink(missing_ok=True)
    common.command(
        [
            "make",
            "-j8",
            "sim_telarray",
            f"HESSIO_PATH={HESSIO_PATH}",
            f"EXTRA_DEFINES={DEFINES}",
            "EXTRA_CFLAGS=-I/opt/gsl-include",
            "CDEBUGFLAGS=-O2",
        ],
        work / "rods-build.log",
        cwd=source,
    )
    # sim_telarray runs the configuration preprocessor found beside the binary
    shutil.copy2("/opt/mode3/pfp", source / "pfp")
    os.environ["LD_LIBRARY_PATH"] = (
        f"/opt/mode3/lib:{os.environ.get('LD_LIBRARY_PATH', '')}"
    )
    return str(source / "sim_telarray")


# ---------------------------------------------------------------- checks


def check_import(args) -> tuple[dict, dict]:
    """MST-IMP-04."""
    rows, offset = structure_rows(args.telescope)
    document = obdeect_model(args.telescope, 1).document
    obstacles = {
        o["name"]: o
        for o in document["optics"]["obscurers"]
        if o.get("group") not in ("camera", "secondary")
    }
    result = structure_differences(rows, obstacles, offset)
    metrics = {
        "rows_table": len(rows),
        "obstacles_model": len(obstacles),
        "count_difference": len(obstacles) - len(rows),
        "unmatched": len(result["unmatched"]),
        "max_geometry_error_um": result["max_error_m"] * 1e6,
    }
    details = {
        "telescope": args.telescope,
        "unmatched": result["unmatched"],
        "mirror_offset_m": offset,
    }
    return metrics, details


def check_explicit(args) -> tuple[dict, dict]:
    """MST-OPT-03, MST-REQ-01, MST-REQ-05 (obdeect explicit structure)."""
    f_eff_cm = _parameter(_records(args.telescope).records, "effective_focal_length")
    offsets = {
        "0": [(0.0, 0.0)],
        "2p8": [(2.8, 0.0), (-2.8, 0.0), (0.0, 2.8), (0.0, -2.8)],
        "4": [(4.0, 0.0), (-4.0, 0.0), (0.0, 4.0), (0.0, -4.0)],
        "fov": [
            (s * a, (1 - s * s) * a) for a in (1.0, 2.0, 3.0, 3.85) for s in (1, -1, 0)
        ]
        + [(0.0, -a) for a in (1.0, 2.0, 3.0, 3.85)],
    }
    values: dict[str, list[dict]] = {}
    for seed in range(1, 4):
        model = obdeect_model(args.telescope, seed, zenith=EXPLICIT_ZENITH_DEG)
        if not model.has_structure:
            raise ValueError("the compiled model has no explicit structure")
        free = modified_model(model, None)
        for name, points in offsets.items():
            for kind, traced_model in (("shadowed", model), ("free", free)):
                per_point = [
                    image_values(
                        obdeect_star(
                            traced_model,
                            point,
                            seed,
                            zenith=EXPLICIT_ZENITH_DEG,
                            distance_km=SOURCE_DISTANCE_KM,
                            photons=args.photons,
                        )
                    )
                    for point in points
                ]
                area = [v["area_m2"] for v in per_point]
                values.setdefault(f"{kind}_{name}", []).append(
                    {
                        "area_m2": min(area) if name == "fov" else float(np.mean(area)),
                        "d80_deg": float(
                            np.degrees(
                                np.mean([v["d80_cm"] for v in per_point]) / f_eff_cm
                            )
                        ),
                    }
                )
    mean = {
        key: {q: float(np.mean([v[q] for v in per_seed])) for q in per_seed[0]}
        for key, per_seed in values.items()
    }
    metrics = {
        "area_0_m2": mean["shadowed_0"]["area_m2"],
        "area_2p8_m2": mean["shadowed_2p8"]["area_m2"],
        "area_min_fov_m2": mean["shadowed_fov"]["area_m2"],
        "d80_free_0_deg": mean["free_0"]["d80_deg"],
        "d80_free_2p8_deg": mean["free_2p8"]["d80_deg"],
        "d80_shadowed_0_deg": mean["shadowed_0"]["d80_deg"],
        "d80_shadowed_2p8_deg": mean["shadowed_2p8"]["d80_deg"],
    }
    for name in ("0", "2p8", "4"):
        metrics[f"shadow_fraction_{name}"] = (
            1.0 - mean[f"shadowed_{name}"]["area_m2"] / mean[f"free_{name}"]["area_m2"]
        )
    details = {
        "telescope": args.telescope,
        "zenith_deg": EXPLICIT_ZENITH_DEG,
        "source": "point source at 10 km (the camera is focused at a finite distance)",
        "f_eff_cm": f_eff_cm,
        "photons_per_point": args.photons,
        "seeds": 3,
        "values": mean,
        "area_definition": "geometric (no reflectivity), detected / thrown x sampled area",
    }
    return metrics, details


def _grid(max_deg: float, step: float) -> list[tuple[float, float]]:
    points = [(0.0, 0.0)]
    for i in range(1, round(max_deg / step) + 1):
        a = i * step
        points += [(a, 0.0), (-a, 0.0), (0.0, a), (0.0, -a)]
    return points


def compare_tools(
    args,
    offsets,
    simtel: SimtelStar,
    model_of,
    *,
    tag: str,
    extra: tuple[str, ...] = (),
    binary: str | None = None,
) -> list[dict]:
    """Per offset: the image values of both tools for every seed."""
    models = [model_of(seed) for seed in range(1, args.seeds + 1)]
    results = []
    for n, offset in enumerate(offsets):
        row = {"offset": offset, "sim": [], "cand": []}
        for k, model in enumerate(models):
            seed = k + 1
            seeds = (1000 + seed, 2000 + seed)

            def run(name, seeds_used, offset=offset):
                return image_values(
                    simtel.run(
                        f"{tag}-{name}",
                        offset,
                        seeds_used,
                        extra=extra,
                        binary=binary,
                        photons=args.photons,
                    )
                )

            row["sim"].append(run("ref", seeds))
            if args.null_reference:
                value = run("null", (seeds[0], seeds[1] + NULL_SEED_SHIFT))
            else:
                value = image_values(
                    obdeect_star(
                        model,
                        offset,
                        2000 + seed + 17 * n,
                        zenith=ZENITH_DEG,
                        distance_km=SOURCE_DISTANCE_KM,
                        photons=args.photons,
                    )
                )
            value["d80_cm"] *= args.inject_scale
            value["time_rms_ns"] *= args.inject_scale
            value["area_m2"] /= args.inject_scale
            row["cand"].append(value)
        results.append(row)
    return results


def _rows_for(results: list[dict], quantity: str, seeds: int) -> list[dict]:
    rows = []
    for row in results:
        value, se = paired_relative(row["sim"], row["cand"], quantity)
        rows.append(
            {"value": value, "se": se, "dof": seeds - 1, "offset": row["offset"]}
        )
    return rows


def _table(results: list[dict]) -> list[dict]:
    return [
        {
            "offset_deg": row["offset"],
            **{
                f"{tool}_{key}": float(np.mean([v[key] for v in row[tool]]))
                for tool in ("sim", "cand")
                for key in ("d80_cm", "area_m2", "time_rms_ns")
            },
        }
        for row in results
    ]


def check_rods(args) -> tuple[dict, dict]:
    """MST-OPT-11."""
    rows, _ = structure_rows(args.telescope)
    work = args.work
    binary = build_rods_binary(work)
    rods = work / "rods.dat"
    rods.write_text(rod_lines(rows))
    simtel = SimtelStar(args.telescope, work / "simtel")
    simtel.without_transmission()
    results = compare_tools(
        args,
        _grid(3.0, 1.0),
        simtel,
        lambda seed: modified_model(
            obdeect_model(args.telescope, 1000 + seed), ("polyhedron",)
        ),
        tag="rods",
        extra=(f"MASTS_File={rods.resolve()}",),
        binary=binary,
    )
    log = (work / "simtel" / "rods-ref" / "run.log").read_text(errors="replace")
    # sim_telarray reads the default masts first; each MASTS_File read replaces the list
    added = sum(f"Rod added: {line}" in log for line in rod_lines(rows).splitlines())
    metrics: dict = {
        "rods_in_table": sum(r["shape"] == "cylinder" for r in rows),
        "rods_read_by_sim_telarray": added,
    }
    metrics["rods_missing"] = metrics["rods_in_table"] - added
    worst_metrics(_rows_for(results, "area_m2", args.seeds), "area_rel", 0.005, metrics)
    worst_metrics(_rows_for(results, "d80_cm", args.seeds), "d80_rel", 0.02, metrics)
    details = {
        "telescope": args.telescope,
        "polyhedra_dropped": sum(r["shape"] != "cylinder" for r in rows),
        "rows": _table(results),
    }
    return metrics, details


def check_facets(args) -> tuple[dict, dict]:
    """MST-OPT-07."""
    loaded = _records(args.telescope)
    ecsv = loaded.read_file("mirror_list")
    head, _, body = ecsv.partition("\nmirror_x ")
    columns, *lines = body.strip().splitlines()
    xy = np.array([[float(v) for v in line.split()[:2]] for line in lines])
    simtel = SimtelStar(args.telescope, args.work / "simtel")
    d80_rows, table = [], {}
    offsets = _grid(3.0, 1.0)
    for count in FACET_COUNTS:
        keep, add = facet_list(xy, count)
        template = lines[0].split()
        new = [lines[i] for i in keep]
        for n, (x, y) in enumerate(add):
            new.append(
                " ".join([f"{x:.2f}", f"{y:.2f}", *template[2:-1], str(len(xy) + n)])
            )
        text = f"{head}\nmirror_x {columns}\n" + "\n".join(new) + "\n"
        dat = args.work / f"mirrors-{count}.dat"
        dat.write_text("\n".join(new) + "\n")
        results = compare_tools(
            args,
            offsets,
            simtel,
            lambda seed, text=text: obdeect_model(
                args.telescope, 1000 + seed, files={"mirror_list": text}
            ),
            tag=f"facets{count}",
            extra=(f"mirror_list={dat.resolve()}",),
        )
        log = (args.work / "simtel" / f"facets{count}-ref" / "run.log").read_text(
            errors="replace"
        )
        if f"mirrors-{count}.dat" not in log:
            raise ValueError(f"sim_telarray did not read the {count}-facet list")
        d80_rows += _rows_for(results, "d80_cm", args.seeds)
        table[str(count)] = _table(results)
    metrics: dict = {"facet_configurations": len(table)}
    worst_metrics(d80_rows, "d80_rel", 0.02, metrics)
    for count, rows in table.items():
        metrics[f"d80_outer_over_axis_sim_{count}"] = float(
            np.mean([r["sim_d80_cm"] for r in rows[-4:]]) / rows[0]["sim_d80_cm"]
        )
        metrics[f"area_axis_sim_{count}_m2"] = rows[0]["sim_area_m2"]
    details = {
        "telescope": args.telescope,
        "facet_rule": facet_list.__doc__,
        "rows": table,
    }
    return metrics, details


def check_timespread(args) -> tuple[dict, dict]:
    """MST-REQ-03."""
    simtel = SimtelStar(args.telescope, args.work / "simtel")
    results = compare_tools(
        args,
        _grid(3.0, 1.5),
        simtel,
        lambda seed: obdeect_model(args.telescope, 1000 + seed),
        tag="time",
    )
    metrics: dict = {}
    worst_metrics(
        _rows_for(results, "time_rms_ns", args.seeds), "time_rms_rel", 0.03, metrics
    )
    table = _table(results)
    metrics["time_rms_max_sim_ns"] = max(r["sim_time_rms_ns"] for r in table)
    metrics["time_rms_max_obd_ns"] = max(r["cand_time_rms_ns"] for r in table)
    details = {
        "telescope": args.telescope,
        "region": "offsets up to 3 deg (80 % of the FoV diameter), x and y, source at 10 km",
        "rows": table,
    }
    return metrics, details


CHECKS = {
    "import": check_import,
    "explicit": check_explicit,
    "rods": check_rods,
    "facets": check_facets,
    "timespread": check_timespread,
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("check", choices=CHECKS)
    parser.add_argument("--telescope", required=True)
    parser.add_argument("--photons", type=int, default=PHOTONS)
    parser.add_argument("--seeds", type=int, default=SEEDS)
    parser.add_argument("--null-reference", action="store_true")
    parser.add_argument("--inject-scale", type=float, default=1.0)
    parser.add_argument("--work", type=Path, default=Path("structure-work"))
    common.add_injection_argument(parser)
    args = parser.parse_args(argv)
    args.work = args.work.resolve()
    metrics, details = CHECKS[args.check](args)
    common.write_results(metrics, details, Path.cwd())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
