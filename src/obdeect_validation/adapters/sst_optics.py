"""SST optics at the focal surface: sim_telarray ray tracing (star-light photon list) vs obdeect.

sim_telarray runs in its star-light mode (``stars`` file, ``IMAGING_LIST``): it traces parallel
photons, uniform on a disc in the plane z = 0 of the telescope frame, and lists those that reach
the focal surface (starting point, focal position, pixel number, arrival time). obdeect traces
photons sampled the same way (or, for paired checks, the very same starting points) through the
compiled 8.0.0 model. The telescope frames agree axis by axis (checked: the same photons without
mirror scatter give the same focal positions to below 1 um). Counts are geometric: no
reflectivity, filter or photon detection efficiency acts, and T(theta) is applied by neither.

Checks (``--check``):
  shower-directions   SST-DBG-02: stars at photon directions of a CORSIKA shower file
  point-source        SST-DBG-04: point source at 0, 2, 4 deg and a flat field over the FoV
  obscurers           SST-DBG-05 (a): the sim_telarray-equivalent obscurers, with their size
  camera-front        SST-DBG-06: sim_telarray rebuilt with RAYTRACING_CAMERA_FRONT_AFTER_PRIMARY
  area-map            SST-REQ-01: geometric effective area over the FoV (axis and corner directions)
  pixel-assignment    SST-CAM-07: the pixel of every photon, obdeect PixelIndex vs sim_telarray
  misalignment        SST-OPT-09: D80 vs primary segment tilt, obdeect vs small-angle estimate
  window-frame        SST-OPT-10: area loss by the octagonal window frame (obdeect only)
"""

from __future__ import annotations

import argparse
import copy
import math
import shutil
import subprocess
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common
from obdeect_validation.adapters import import_checks as ic

TELESCOPE = "SSTS-01"
ZENITH_DEG = 20.0
#: Effective focal length of SSTS-01 [cm] (sst.md).
FLEN_CM = 215.191
#: Half of the camera field of view [deg] (sst.md, SST-IMP-05).
FOV_RADIUS_DEG = 8.842 / 2.0
#: Window frame (sst.md, camera design): octagonal opening and square enclosure widths [m].
WINDOW_OPENING_M = 0.430
ENCLOSURE_M = 0.570
#: Heights of the frame above the focal-surface vertex [m]; not given by any model parameter.
WINDOW_HEIGHTS_M = (0.02, 0.05, 0.08)
SEED = 1
NULL_SEED = 2
CHUNKS = 10  # subsamples for the standard error of containment radii
C_M_PER_NS = 0.299792458
CAMERA_OBSCURERS = ("camera-back", "camera-side-wall", "secondary-baffle")
BUILD_DEFINES = "-DCTA_PROD6 -DMAXIMUM_TELESCOPES=99"


# ---------------------------------------------------------------- photons and the two tracers


def sim_star(
    args,
    root: Path,
    tag: str,
    offset,
    count: int,
    *,
    seed: int,
    scatter=True,
    binary=None,
) -> np.ndarray:
    """Imaging list of sim_telarray for one star at camera offset (x, y) [deg], count photons."""
    from simtools.utils.geometry import telescope_pointing

    work = root / tag
    work.mkdir(parents=True, exist_ok=True)
    theta, phi = telescope_pointing(ZENITH_DEG, *offset)
    stars, photons = work / "stars.lis", work / "photons.lis"
    stars.write_text(f"0. {90.0 - ZENITH_DEG} 1.0 0\n", encoding="utf-8")
    photons.unlink(missing_ok=True)
    config = args.config.resolve()
    argv = [
        str(binary or args.binary),
        "-c",
        str(config),
        f"-I{config.parent}",
        f"-I{common.REFERENCE / 'cfg/common'}",
        f"-I{common.REFERENCE / 'cfg/CTA'}",
        "-DCTA_SOUTH",
        "-DNUM_TELESCOPES=1",
        "-DTELESCOPE=1",
    ]
    options = {
        "random_state": "none",
        "random_seed": seed,
        "IMAGING_LIST": photons,
        "stars": stars,
        "altitude": 2147,
        "telescope_theta": f"{theta:.9f}",
        "telescope_phi": f"{phi:.9f}",
        "star_photons": count,
        "camera_transmission": 1.0,
        "camera_filter": "none",
        "nightsky_background": "all:0.",
        "trigger_current_limit": "1e10",
        "telescope_random_angle": 0,
        "telescope_random_error": 0,
        "convergent_depth": 0,
        "maximum_telescopes": 1,
        "show": "all",
        "histogram_file": work / "sim.hdata",
        "output_file": work / "sim.simtel",
    }
    if not scatter:
        options["mirror_reflection_random_angle"] = 0
    for key, value in options.items():
        argv += ["-C", f"{key}={value}"]
    common.command([*argv, "/dev/null"], work / "sim_telarray.log")
    rows = np.loadtxt(photons, ndmin=2)
    if rows.shape[0] < 2 or rows.shape[1] < 25:
        raise RuntimeError(
            f"{tag}: sim_telarray listed no photons, see {work}/sim_telarray.log"
        )
    shutil.rmtree(work)
    return rows


def optical_document(args, root: Path, *, scatter=True) -> dict:
    """Compiled obdeect model; scatter False: without the mirror reflection random angle."""
    without = () if scatter else ("mirror_reflection_random_angle",)
    return ic.compile_document(TELESCOPE, root, without=without)


def obdeect_model(document: dict):
    from obdeect.ray_tracing import OpticalModel
    from obdeect.ray_tracing.hashing import model_hash

    document = copy.deepcopy(document)
    document["sha256"] = model_hash(document)
    return OpticalModel(document)


def source_direction(offset) -> np.ndarray:
    """Unit vector towards the star in the telescope frame for a camera offset [deg]."""
    from simtools.ray_tracing.backends.obdeect import star_direction

    return np.asarray(star_direction(ZENITH_DEG, *offset), dtype=float)


def disc_points(radius_m: float, count: int, seed: int) -> np.ndarray:
    """Uniform points of the plane z = 0 within radius_m (the sim_telarray sampling)."""
    rng = np.random.default_rng(seed)
    r = radius_m * np.sqrt(rng.random(count))
    phi = 2.0 * math.pi * rng.random(count)
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), np.zeros(count)])


def photons_from(points: np.ndarray, towards: np.ndarray, start_z_m: float) -> dict:
    """Parallel photons through the z = 0 points, started at z = start_z_m, common wavefront time."""
    n = len(points)
    start = points + towards * ((start_z_m - points[:, 2]) / towards[2])[:, None]
    return {
        "position_m": start,
        "direction": np.tile(-towards, (n, 1)),
        "wavelength_nm": np.full(n, 400.0),
        "time_ns": -(start @ towards) / C_M_PER_NS,
        "weight": np.ones(n),
        "photon_id": np.arange(n, dtype=np.uint64),
    }


def obdeect_star(model, offset, count: int, *, seed: int) -> dict:
    """obdeect trace of count photons from one star; only the detected photons are returned."""
    from obdeect.ray_tracing import DETECTED

    sampling = model.document["sampling"]
    towards = source_direction(offset)
    kept: list[dict] = []
    block = 1_000_000
    for first in range(0, count, block):
        n = min(block, count - first)
        points = disc_points(sampling["disk_radius_m"], n, seed * 1000 + first // block)
        out = model.trace(
            photons_from(points, towards, sampling["start_z_m"]),
            seed=seed + first // block,
            apply_responses=False,
        )
        det = out["status"] == DETECTED
        kept.append({k: out[k][det] for k in ("position_m", "time_ns")})
    return {k: np.concatenate([b[k] for b in kept]) for k in kept[0]}


def disc_area_m2(model) -> float:
    return math.pi * model.document["sampling"]["disk_radius_m"] ** 2


# ---------------------------------------------------------------- statistics


def containment_radius(x, y, fraction: float = 0.8) -> float:
    r = np.hypot(x - np.mean(x), y - np.mean(y))
    return float(np.quantile(r, fraction))


def d80_with_se(x_cm, y_cm) -> tuple[float, float]:
    """D80 [cm] about the centroid and its standard error from CHUNKS subsamples."""
    parts = [
        2.0 * containment_radius(x_cm[i::CHUNKS], y_cm[i::CHUNKS])
        for i in range(CHUNKS)
    ]
    return 2.0 * containment_radius(x_cm, y_cm), float(
        np.std(parts, ddof=1) / math.sqrt(CHUNKS)
    )


def compare_images(sim_xy, cand_xy, thrown: int, inject: float = 1.0) -> dict:
    """Area, centroid and D80 of two focal-surface photon sets [cm] from thrown photons each."""
    n_sim, n_cand = len(sim_xy), len(cand_xy) * inject
    p_sim, p_cand = n_sim / thrown, n_cand / thrown
    area = (n_cand - n_sim) / n_sim
    area_se = math.sqrt(
        (1.0 - p_sim) / (p_sim * thrown) + max(0.0, 1.0 - p_cand) / (p_cand * thrown)
    )
    offset = cand_xy.mean(axis=0) - sim_xy.mean(axis=0)
    error = np.sqrt(
        sim_xy.var(axis=0) / len(sim_xy) + cand_xy.var(axis=0) / len(cand_xy)
    )
    axis = int(np.argmax(np.abs(offset)))
    to_deg = math.degrees(1.0 / FLEN_CM)
    d_sim, se_sim = d80_with_se(sim_xy[:, 0], sim_xy[:, 1])
    d_cand, se_cand = d80_with_se(cand_xy[:, 0], cand_xy[:, 1])
    return {
        "area_rel": float(area),
        "area_rel_se": float(area_se),
        "centroid_deg": float(offset[axis] * to_deg),
        "centroid_deg_se": float(error[axis] * to_deg),
        "d80_rel": float(d_cand / d_sim - 1.0),
        "d80_rel_se": float(math.hypot(se_sim, se_cand) / d_sim),
        "n_sim": n_sim,
        "n_cand": len(cand_xy),
        "d80_sim_cm": d_sim,
        "d80_cand_cm": d_cand,
    }


def worst(rows: list[dict], name: str) -> dict:
    """Metrics of the row with the largest |value| + 1.645 se (nearest to leaving the margin)."""
    row = max(rows, key=lambda r: abs(r[name]) + 1.645 * r[f"{name}_se"])
    return {f"{name}_worst": row[name], f"{name}_worst_se": row[f"{name}_se"]}


def worst_all(rows: list[dict]) -> dict:
    return {
        key: value
        for name in ("area_rel", "centroid_deg", "d80_rel")
        for key, value in worst(rows, name).items()
    }


def sim_xy_cm(rows: np.ndarray) -> np.ndarray:
    return rows[:, 2:4]


def cand_xy_cm(out: dict) -> np.ndarray:
    return 100.0 * out["position_m"][:, :2]


# ---------------------------------------------------------------- checks


def shower_offsets(path: Path, root: Path, count: int) -> list[tuple[float, float]]:
    """Offsets [deg] of count photon directions drawn (by weight) from a CORSIKA file.

    The offsets are taken about the weighted mean photon direction of each event, so no
    pointing or azimuth convention enters.
    """
    from obdeect.stream.stream import Reader

    stream = root / "showers.gst"
    common.command(
        ["obdeect", "stream", "from-corsika", str(path)],
        root / "from-corsika.log",
        stdout_file=stream,
    )
    offsets, weights = [], []
    event: list[np.ndarray] = []

    def close() -> None:
        if event:
            cx, cy, w = np.concatenate(event, axis=1)
            if w.sum() > 0:
                offsets.append(
                    np.column_stack(
                        [cx - np.average(cx, weights=w), cy - np.average(cy, weights=w)]
                    )
                )
                weights.append(w)
        event.clear()

    for record in Reader(str(stream)):
        if record["type"] == "event":
            close()
        elif record["type"] == "photons":
            c = record["columns"]
            event.append(np.array([c["cx"], c["cy"], c["w"]], dtype=float))
    close()
    stream.unlink()
    values, w = np.concatenate(offsets), np.concatenate(weights)
    inside = np.hypot(*values.T) < math.sin(math.radians(FOV_RADIUS_DEG))
    values, w = values[inside], w[inside]
    pick = np.random.default_rng(SEED).choice(len(values), size=count, p=w / w.sum())
    return [
        (float(math.degrees(math.asin(x))), float(math.degrees(math.asin(y))))
        for x, y in values[pick]
    ]


def _pooled(args, root: Path, tag: str, offsets, per_star: int):
    """Both sides summed over several stars; returns (sim xy, candidate xy, thrown per side)."""
    model = obdeect_model(optical_document(args, root))
    sims, cands = [], []
    for i, offset in enumerate(offsets):
        sims.append(
            sim_xy_cm(
                sim_star(args, root, f"{tag}{i}", offset, per_star, seed=SEED + i)
            )
        )
        if args.null_reference:
            rows = sim_star(
                args, root, f"{tag}{i}n", offset, per_star, seed=1000 * NULL_SEED + i
            )
            cands.append(sim_xy_cm(rows))
        else:
            cands.append(
                cand_xy_cm(obdeect_star(model, offset, per_star, seed=SEED + i))
            )
    return np.concatenate(sims), np.concatenate(cands), per_star * len(offsets)


def _shower_directions(args, root: Path):
    offsets = shower_offsets(args.input.resolve(), root, args.stars)
    sim, cand, thrown = _pooled(
        args, root, "shower", offsets, args.photons // args.stars
    )
    row = compare_images(sim, cand, thrown, args.inject_scale)
    metrics = {k: row[k] for k in row}
    details = {
        "input": str(args.input),
        "stars": args.stars,
        "photons_per_side": thrown,
        "offset_radius_rms_deg": float(
            np.sqrt(np.mean(np.sum(np.square(offsets), axis=1)))
        ),
        "comparison": row,
    }
    return metrics, details


def _point_source(args, root: Path):
    from obdeect_validation.adapters.optics_details import vogel_offsets

    rows = []
    for off in (0.0, 2.0, 4.0):
        sim, cand, thrown = _pooled(args, root, f"p{off:g}", [(off, 0.0)], args.photons)
        rows.append(
            {
                "source": f"point {off:g} deg",
                **compare_images(sim, cand, thrown, args.inject_scale),
            }
        )
    flat = vogel_offsets(FOV_RADIUS_DEG, args.stars)
    sim, cand, thrown = _pooled(args, root, "flat", flat, args.photons // args.stars)
    rows.append(
        {"source": "flat field", **compare_images(sim, cand, thrown, args.inject_scale)}
    )
    # the centroid of a field filled by many stars says nothing (its spread is the field size)
    metrics = {**worst_all(rows), **worst(rows[:-1], "centroid_deg")}
    return metrics, {"rows": rows, "photons_per_source": args.photons}


def _map_offsets() -> list[tuple[str, float, float]]:
    """On axis, then along x, y (edge directions) and the diagonals (corner directions)."""
    points = [("axis", 0.0, 0.0)]
    for radius in (1.0, 2.0, 3.0, 3.8, FOV_RADIUS_DEG):
        d = radius / math.sqrt(2.0)
        points += [
            ("edge+x", radius, 0.0),
            ("edge-x", -radius, 0.0),
            ("edge+y", 0.0, radius),
            ("corner++", d, d),
            ("corner-+", -d, d),
        ]
    return points


def _area_rows(args, root: Path, offsets, document=None) -> tuple[list[dict], float]:
    model = obdeect_model(document or optical_document(args, root))
    rows = []
    for i, (name, x, y) in enumerate(offsets):
        sim = sim_xy_cm(
            sim_star(args, root, f"m{i}", (x, y), args.photons, seed=SEED + i)
        )
        if args.null_reference:
            cand = sim_xy_cm(
                sim_star(
                    args,
                    root,
                    f"m{i}n",
                    (x, y),
                    args.photons,
                    seed=1000 * NULL_SEED + i,
                )
            )
        else:
            cand = cand_xy_cm(obdeect_star(model, (x, y), args.photons, seed=SEED + i))
        row = compare_images(sim, cand, args.photons, args.inject_scale)
        area = disc_area_m2(model) / args.photons
        rows.append(
            {
                "direction": name,
                "offset_deg": [x, y],
                "area_sim_m2": row["n_sim"] * area,
                "area_cand_m2": row["n_cand"] * area * args.inject_scale,
                **row,
            }
        )
    return rows, disc_area_m2(model)


def _area_map(args, root: Path):
    rows, _ = _area_rows(args, root, _map_offsets())
    metrics = {
        **worst(rows, "area_rel"),
        "area_min_sim_m2": min(r["area_sim_m2"] for r in rows),
        "area_min_cand_m2": min(r["area_cand_m2"] for r in rows),
        "area_axis_sim_m2": rows[0]["area_sim_m2"],
        "area_axis_cand_m2": rows[0]["area_cand_m2"],
    }
    details = {
        "rows": rows,
        "note": "geometric area: no reflectivity, T(theta) or detection efficiency. The ROBAST "
        "explicit-structure map (G-MEAS) is not available as data and is not compared",
    }
    return metrics, details


def _without_obscurers(document: dict, names) -> dict:
    out = copy.deepcopy(document)
    out["optics"]["obscurers"] = [
        o for o in out["optics"]["obscurers"] if o["name"] not in names
    ]
    return out


def _obscurers(args, root: Path):
    offsets = [(f"{o:g}deg", o, 0.0) for o in (0.0, 2.0, 4.0)]
    document = optical_document(args, root)
    rows, _ = _area_rows(args, root, offsets, document)
    bare = obdeect_model(_without_obscurers(document, CAMERA_OBSCURERS))
    removed = []
    for i, ((_, x, y), row) in enumerate(zip(offsets, rows, strict=True)):
        n = len(obdeect_star(bare, (x, y), args.photons, seed=SEED + i)["time_ns"])
        area = n * disc_area_m2(bare) / args.photons
        removed.append(row["area_cand_m2"] / (args.inject_scale * area) - 1.0)
    metrics = {
        **worst(rows, "area_rel"),
        "leg_obscurer_area_rel_axis": removed[0],
        "leg_obscurer_area_rel_worst": min(removed),
    }
    details = {
        "rows": rows,
        "obscurers": [
            {k: o.get(k) for k in ("name", "legs", "shape")}
            for o in document["optics"]["obscurers"]
        ],
        "telescope_transmission": document["optics"]["telescope_transmission"],
        "removed_for_size": list(CAMERA_OBSCURERS),
        "explicit_structure": "DBG-05 (b) not run: the 8.0.0 SSTS model has no telescope_structure "
        "and the ROBAST area map is not available as data",
    }
    return metrics, details


def build_camera_front(root: Path) -> Path:
    """sim_telarray of the image's reference source with RAYTRACING_CAMERA_FRONT_AFTER_PRIMARY."""
    source = root / "build"
    shutil.copytree("/opt/mode3-src", source, symlinks=True)
    for pattern in ("common", "corsika", "hess"):
        for obj in (source / pattern).glob("*.o"):
            obj.unlink()
    (source / "sim_telarray").unlink(missing_ok=True)
    common.command(
        [
            "make",
            "-C",
            str(source),
            "-j8",
            "sim_telarray",
            "HESSIO_PATH=/opt/hessio-src/hessioxxx",
            (
                f"EXTRA_DEFINES={BUILD_DEFINES} -DWITH_GSL -DWITH_GSL_RNG "
                "-DRAYTRACING_CAMERA_FRONT_AFTER_PRIMARY"
            ),
            "EXTRA_CFLAGS=-I/opt/gsl-include",
            "CDEBUGFLAGS=-O2",
        ],
        root / "build.log",
    )
    shutil.copy2("/opt/mode3/pfp", source / "pfp")  # the configuration preprocessor
    wrapper = root / "sim_telarray_front"
    wrapper.write_text(
        "#!/bin/sh\nLD_LIBRARY_PATH=/opt/mode3/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} "
        f'exec {source / "sim_telarray"} "$@"\n',
        encoding="utf-8",
    )
    wrapper.chmod(0o755)
    return wrapper


def _camera_front(args, root: Path):
    enabled = build_camera_front(root)
    rows = []
    for i, off in enumerate((0.0, 1.0, 2.0, 3.0, 4.0)):
        plain = len(sim_star(args, root, f"f{i}", (off, 0.0), args.photons, seed=SEED))
        front = len(
            sim_star(
                args, root, f"g{i}", (off, 0.0), args.photons, seed=SEED, binary=enabled
            )
        )
        rows.append(
            {
                "offset_deg": off,
                "n_default": plain,
                "n_front": front,
                "area_rel": front / plain - 1.0,
            }
        )
    metrics = {
        "front_area_rel_axis": rows[0]["area_rel"],
        "front_area_rel_worst": min(r["area_rel"] for r in rows),
    }
    return metrics, {
        "rows": rows,
        "build": "make sim_telarray with -DRAYTRACING_CAMERA_FRONT_AFTER_PRIMARY",
    }


DRIVER = r"""
#include "obdeect/camera/geometry.hpp"
#include "obdeect/camera/model_json.hpp"
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
int main(int, char **argv) {
  std::ifstream model_file(argv[1]);
  const std::string text((std::istreambuf_iterator<char>(model_file)), {});
  const auto model = obdeect::camera::load_camera_model_json(text);
  const obdeect::camera::PixelIndex index(model);
  std::FILE *in = std::fopen(argv[2], "rb"), *out = std::fopen(argv[3], "wb");
  double p[6];
  while (std::fread(p, sizeof(double), 6, in) == 6) {
    const auto hit = index.locate(p[0], p[1], p[2], p[3], p[4], p[5]);
    const std::int32_t id = hit.pixel < 0 ? -1 : hit.pixel;
    std::fwrite(&id, sizeof(id), 1, out);
  }
  std::fclose(out);
  return 0;
}
"""


def build_locator(root: Path) -> Path:
    """Compile the pixel lookup of obdeect (header-only PixelIndex) into root."""
    from obdeect_validation.adapters import trigger_kernels as tk

    include = tk.default_obdeect_include()
    source, binary = root / "locate.cpp", root / "locate"
    source.write_text(DRIVER, encoding="utf-8")
    includes = [f"-I{d}" for d in sorted(include.parents[2].glob("*/cpp/include"))]
    subprocess.run(
        ["g++", "-std=c++20", "-O2", *includes, str(source), "-o", str(binary)],
        check=True,
    )
    return binary


def _pixel_assignment(args, root: Path):
    from obdeect.ray_tracing import DETECTED

    from obdeect_validation.adapters.optics_details import vogel_offsets

    camera = ic._export_camera(TELESCOPE, root)
    ids = np.asarray(camera["model"]["pixels"]["id"])
    locator = build_locator(root)
    document = optical_document(args, root, scatter=False)
    model = obdeect_model(document)
    vertex_z = document["optics"]["focal_surface"]["asphere"]["vertex_z_m"]
    start_z = document["sampling"]["start_z_m"]
    offsets = vogel_offsets(FOV_RADIUS_DEG, args.stars)
    total = in_pixel = mismatch = not_traced = 0
    listed: list[dict] = []
    for i, offset in enumerate(offsets):
        rows = sim_star(
            args,
            root,
            f"x{i}",
            offset,
            args.photons // args.stars,
            seed=SEED + i,
            scatter=False,
        )
        towards = source_direction(offset)
        points = np.column_stack([rows[:, 4:6] / 100.0, np.zeros(len(rows))])
        out = model.trace(
            photons_from(points, towards, start_z), seed=SEED, apply_responses=False
        )
        det = out["status"] == DETECTED
        not_traced += int((~det).sum())
        rows = rows[det]
        hits = np.column_stack(
            [out["position_m"][det] - [0.0, 0.0, vertex_z], out["direction"][det]]
        )
        # injection: the candidate hit points shifted along x (mm)
        hits[:, 0] += (args.inject_scale - 1.0) * 1e-2
        hits.astype(float).tofile(root / "hits.bin")
        subprocess.run(
            [
                str(locator),
                camera["path"],
                str(root / "hits.bin"),
                str(root / "ids.bin"),
            ],
            check=True,
        )
        index = np.fromfile(root / "ids.bin", dtype=np.int32)
        pixel = np.where(index >= 0, ids[np.maximum(index, 0)], -1)
        reference = rows[:, 1].astype(int)
        if args.null_reference:
            pixel = reference
        differ = np.flatnonzero(pixel != reference)
        total += len(rows)
        in_pixel += int((reference >= 0).sum())
        mismatch += len(differ)
        listed += [
            {
                "offset_deg": list(offset),
                "x_cm": float(rows[j, 2]),
                "y_cm": float(rows[j, 3]),
                "sim_pixel": int(reference[j]),
                "obdeect_pixel": int(pixel[j]),
            }
            for j in differ[: max(0, 200 - len(listed))]
        ]
    metrics = {
        "photons_compared": total,
        "photons_in_a_sim_pixel": in_pixel,
        "pixel_mismatches": mismatch,
        "pixel_mismatch_fraction": mismatch / total,
        "not_traced_by_obdeect_fraction": not_traced / (total + not_traced),
    }
    return metrics, {
        "listed_mismatches": listed,
        "stars": args.stars,
        "mirror_scatter": "off on both sides",
    }


def tilted_segments(document: dict, tilts_rad: np.ndarray) -> dict:
    """Document with primary segment i rotated by tilts_rad[i] = (rx, ry) about its centre."""
    out = copy.deepcopy(document)
    for segment, (rx, ry) in zip(
        out["optics"]["primary"]["segments"], tilts_rad, strict=True
    ):
        segment["alignment"] = {
            "translation_m": [0.0, 0.0, 0.0],
            "rotation_xyz_deg": [math.degrees(rx), math.degrees(ry), 0.0],
        }
    return out


def _misalignment(args, root: Path):
    from obdeect.ray_tracing import DETECTED

    document = optical_document(args, root, scatter=False)
    nominal = obdeect_model(document)
    segments = document["optics"]["primary"]["segments"]
    centres = np.array([s["centre_xy_m"] for s in segments])
    sampling = document["sampling"]
    towards = source_direction((0.0, 0.0))
    photons = photons_from(
        disc_points(sampling["disk_radius_m"], args.photons, SEED),
        towards,
        sampling["start_z_m"],
    )

    def image(model):
        out = model.trace(photons, seed=SEED, apply_responses=False)
        det = out["status"] == DETECTED
        xy = 100.0 * out["position_m"][:, :2]
        segment = np.argmin(
            np.linalg.norm(out["primary_point_m"][:, None, :2] - centres, axis=2),
            axis=1,
        )
        return xy, det, segment

    xy0, det0, segment = image(nominal)

    def d80(xy):
        return 2.0 * containment_radius(xy[:, 0], xy[:, 1])

    def estimate(tilts):
        """Small-angle estimate: a tilt a turns the ray by 2 a; image shift 2 a f_eff."""
        shift = 2.0 * FLEN_CM * np.column_stack([tilts[:, 1], -tilts[:, 0]])
        return xy0[det0] + shift[segment[det0]]

    # orientation of (rx, ry) -> (x, y) image shift, fixed from one tilt of all segments
    probe = np.tile([1e-4, 3e-4], (len(segments), 1))
    xy, det, _ = image(obdeect_model(tilted_segments(document, probe)))
    measured = xy[det].mean(axis=0) - xy0[det0].mean(axis=0)
    predicted = estimate(probe).mean(axis=0) - xy0[det0].mean(axis=0)
    sign = np.sign(measured * predicted)
    base = d80(xy0[det0])
    rng = np.random.default_rng(SEED)
    unit = rng.standard_normal((len(segments), 2))
    rows = []
    for sigma_deg in (0.005, 0.01, 0.0255, 0.05):
        tilts = unit * math.radians(sigma_deg) * args.inject_scale
        xy, det, _ = image(obdeect_model(tilted_segments(document, tilts)))
        nominal_tilts = unit * math.radians(sigma_deg)
        shift = estimate(nominal_tilts) - xy0[det0]
        rows.append(
            {
                "tilt_sigma_deg": sigma_deg,
                "d80_cm": d80(xy[det]),
                "d80_estimate_cm": d80(xy0[det0] + shift * sign),
                "detected_rel": float(det.sum() / det0.sum() - 1.0),
            }
        )
    for row in rows:
        row["d80_rel_estimate"] = row["d80_cm"] / row["d80_estimate_cm"] - 1.0
    scattered = obdeect_model(optical_document(args, root))
    xy, det, _ = image(scattered)
    scatter_d80 = d80(xy[det])
    tilt_equivalent = float(
        np.interp(
            scatter_d80,
            [base, *(r["d80_cm"] for r in rows)],
            [0.0, *(r["tilt_sigma_deg"] for r in rows)],
        )
    )
    metrics = {
        "d80_nominal_cm": base,
        "d80_rel_estimate_worst": max((r["d80_rel_estimate"] for r in rows), key=abs),
        "d80_growth_cm_max_tilt": rows[-1]["d80_cm"] - base,
        "d80_random_angle_cm": scatter_d80,
        "tilt_sigma_equivalent_deg": tilt_equivalent,
    }
    details = {
        "rows": rows,
        "segments": len(segments),
        "tilts": "one Gaussian draw per segment and axis, scaled by sigma; same draw at every sigma",
        "estimate": "nominal hit positions shifted per segment by 2 alpha f_eff (f_eff 215.191 cm)",
        "tilt_sigma_equivalent": "segment tilt sigma with the D80 of the model's "
        "mirror_reflection_random_angle 0.0255 deg applied to both mirrors",
    }
    return metrics, details


def _prism(
    name: str, corners: np.ndarray, z0: float, z1: float, surface_id: int
) -> dict:
    """Convex prism over a counter-clockwise x-y polygon between z0 and z1."""
    vertices = [[float(x), float(y), z] for z in (z0, z1) for x, y in corners]
    planes = [[0.0, 0.0, -1.0, -z0], [0.0, 0.0, 1.0, z1]]
    for a, b in zip(corners, np.roll(corners, -1, axis=0), strict=True):
        edge = b - a
        normal = np.array([edge[1], -edge[0]]) / np.linalg.norm(edge)
        planes.append([float(normal[0]), float(normal[1]), 0.0, float(normal @ a)])
    return {
        "id": surface_id,
        "name": name,
        "group": "camera",
        "legs": ["after_secondary"],
        "shape": "polyhedron",
        "vertices_m": vertices,
        "planes": planes,
    }


def window_frame(z_m: float, thickness_m: float = 0.005) -> list[dict]:
    """Eight prisms filling the square enclosure outside the octagonal window opening."""
    a, b = WINDOW_OPENING_M / 2.0, ENCLOSURE_M / 2.0
    t = a * math.tan(math.pi / 8.0)  # half length of an octagon side
    # octagon vertices counter-clockwise from the right side, and their outward points
    inner = [(a, -t), (a, t), (t, a), (-t, a), (-a, t), (-a, -t), (-t, -a), (t, -a)]
    outer = [(b, -t), (b, t), (t, b), (-t, b), (-b, t), (-b, -t), (-t, -b), (t, -b)]
    corners = {1: (b, b), 3: (-b, b), 5: (-b, -b), 7: (b, -b)}
    pieces = []
    for i in range(8):
        j = (i + 1) % 8
        polygon = [inner[i], outer[i]]
        if i in corners:  # the diagonal piece takes the corner of the square
            polygon.append(corners[i])
        polygon += [outer[j], inner[j]]
        pieces.append(
            _prism(
                f"window-frame-{i}", np.array(polygon), z_m, z_m + thickness_m, 40 + i
            )
        )
    return pieces


def _window_frame(args, root: Path):
    document = optical_document(args, root)
    vertex_z = document["optics"]["focal_surface"]["asphere"]["vertex_z_m"]
    offsets = [(0.0, 0.0), (2.0, 0.0), (3.0, 0.0), (FOV_RADIUS_DEG, 0.0)]
    d = FOV_RADIUS_DEG / math.sqrt(2.0)
    offsets.append((d, d))
    bare = obdeect_model(document)
    counts = [
        len(obdeect_star(bare, o, args.photons, seed=SEED)["time_ns"]) for o in offsets
    ]
    rows = []
    for height in WINDOW_HEIGHTS_M:
        framed = copy.deepcopy(document)
        framed["optics"]["obscurers"] += window_frame(vertex_z + height)
        model = obdeect_model(framed)
        for offset, n0 in zip(offsets, counts, strict=True):
            n = len(obdeect_star(model, offset, args.photons, seed=SEED)["time_ns"])
            rows.append(
                {
                    "height_m": height,
                    "offset_deg": list(offset),
                    "area_loss": 1.0 - n / n0,
                }
            )
    metrics = {
        f"area_loss_fov_edge_h{int(100 * h)}cm": max(
            r["area_loss"]
            for r in rows
            if r["height_m"] == h
            and math.hypot(*r["offset_deg"]) > FOV_RADIUS_DEG - 0.01
        )
        for h in WINDOW_HEIGHTS_M
    }
    metrics["area_loss_axis_max"] = max(
        r["area_loss"] for r in rows if r["offset_deg"] == [0.0, 0.0]
    )
    details = {
        "rows": rows,
        "frame": f"octagonal opening {WINDOW_OPENING_M} m in a {ENCLOSURE_M} m square, 5 mm thick",
        "assumption": "height of the frame above the focal-surface vertex is in no model "
        "parameter: three heights are recorded",
    }
    return metrics, details


CHECKS = {
    "shower-directions": _shower_directions,
    "point-source": _point_source,
    "obscurers": _obscurers,
    "camera-front": _camera_front,
    "area-map": _area_map,
    "pixel-assignment": _pixel_assignment,
    "misalignment": _misalignment,
    "window-frame": _window_frame,
}


def _arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--check", required=True, choices=sorted(CHECKS))
    parser.add_argument(
        "--config",
        type=Path,
        help="CTAO.cfg of SSTS-01 (simtools-generate-array-config)",
    )
    parser.add_argument(
        "--binary",
        type=Path,
        default=Path("/opt/mode3/sim_telarray"),
        help="reference sim_telarray",
    )
    parser.add_argument(
        "--input", type=Path, help="CORSIKA IACT file (shower-directions)"
    )
    parser.add_argument(
        "--photons", type=int, default=1_000_000, help="thrown photons per source"
    )
    parser.add_argument(
        "--stars", type=int, default=100, help="sources of pooled checks"
    )
    parser.add_argument(
        "--null-reference",
        action="store_true",
        help="second sim_telarray seed as candidate",
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="injected error on the obdeect side",
    )


def _analyse(root: Path, args):
    metrics, details = CHECKS[args.check](args, root.resolve())
    details = {
        "check": args.check,
        "telescope": TELESCOPE,
        "model_version": ic.MODEL_VERSION,
        "injection": args.inject_scale,
        "null_reference": args.null_reference,
        **details,
    }
    return metrics, details


def main(argv=None) -> None:
    common.results_main(
        _analyse, __doc__.splitlines()[0], add_arguments=_arguments, argv=argv
    )


if __name__ == "__main__":
    main()
