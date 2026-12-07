"""Illuminators ILLN-01/02, ILLS-01..04 (model 8.0.0): geometry, flux law and timing (obdeect only).

Usage (in an empty case directory):
    python -m obdeect_validation.adapters.cal_illuminator MODE [ILLUMINATOR]

MODE:
  geometry  CAL-IL-01 / CAL-IL-09: model positions (array_element_position_ground + tower height)
            against the plan values of ILLN-01, ILLN-02, ILLS-01 (relative to the array centre,
            m); distance and height difference to the target telescope (LSTN-01 / LSTS-01, or the
            nearest telescope of the same site for the other illuminators); beam zenith/azimuth.
  flux      CAL-IL-02 / CAL-IL-08: photon hit fraction of the illuminator (point source, isotropic,
            obdeect point-source preset) at several distances against the exact cone formula
            f = (1 - cos alpha)/2, sin alpha = R / D; equivalence margin 1e-4 with the binomial
            standard error (underpowered at the photon numbers that a local run can afford).
  lidar     CAL-LAS-02: RLDN-01 layout position recorded; model element presence (record).
  timing    CAL-IL-05: arrival time at the plane through the telescope centre perpendicular to the
            line of sight, t_emit + path / c, against D / c (margin 0.01 ns).

Reference class: analytic (geometry from the model file, flux and arrival time from the cone
formula). The xyzls/sim_telarray comparisons (CAL-IL-03/04/07) need the container and are not here.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import cal_methods as cm
from obdeect_validation.adapters import common, readers
from obdeect_validation.adapters import illuminator as ill
from obdeect_validation.adapters import obdeect_cli as cli

ILLUMINATORS = ("ILLN-01", "ILLN-02", "ILLS-01", "ILLS-02", "ILLS-03", "ILLS-04")
# Plan CAL-IL-09 values (m, relative to the array centre) for the three illuminators it lists.
PLAN_POSITIONS_M = {
    "ILLN-01": (-587.0, 3.0, 137.0),
    "ILLN-02": (-541.0, -671.0, 221.0),
    "ILLS-01": (-775.0, -891.0, 88.0),
}
TELESCOPE_RADIUS_M = 12.5
WAVELENGTH_NM = 300.0  # ILL design wavelength in the model (ILLN-design, ILLS-design)
SEED = 20261207
FLUX_DISTANCES_M = (20.0, 50.0, 100.0)
FLUX_PHOTONS = 10_000_000  # counted fraction is recorded only; the gate is geometric
SPEED_OF_LIGHT = cm.C_M_NS  # m/ns
ALPHA_KS_FLUX = 0.001  # Holm threshold of the uniformity test (G-DIST)
TIMING_DISTANCE_M = 1000.0


def _site_telescopes(site_suffix):
    """(name, ground position m) of the LST/MST/SST elements of one site with a ground position."""
    root = common.models_root() / "model_parameters"
    out = []
    for path in sorted(root.glob("*/array_element_position_ground")):
        name = path.parent.name
        if (
            name[:3] not in ("LST", "MST", "SST")
            or name.split("-")[0][-1] != site_suffix
        ):
            continue
        files = sorted(path.glob("*.json"))
        if files:
            value = json.loads(files[-1].read_text(encoding="utf-8"))["value"]
            out.append((name, np.asarray(value, dtype=float)))
    return out


def target_for(illuminator):
    """Target telescope: the mapped LST of the site (illuminator.ILLUMINATORS), else the nearest
    telescope of the same site (site from the illuminator name: N = North, S = South)."""
    if illuminator in ill.ILLUMINATORS:
        name = ill.ILLUMINATORS[illuminator]["telescope"]
        return name, ill._ground_position(name), "mapped in illuminator.py"
    site = (
        "N" if illuminator.startswith("ILLN") else "S"
    )  # illuminator name; telescope site below
    source = ill.illuminator_position(illuminator)
    candidates = _site_telescopes(site)
    name, pos = min(candidates, key=lambda c: np.linalg.norm(c[1] - source))
    return name, pos, "nearest telescope of the same site (model positions)"


def geometry_mode(root, args):
    metrics, per = {}, {}
    for name in ILLUMINATORS:
        tel_name, tel_pos, how = target_for(name)
        emit = ill.illuminator_position(name)
        unit, theta, phi = ill.pointing(emit, tel_pos)
        dist = float(np.linalg.norm(tel_pos - emit))
        entry = {
            "model_ground_m": ill._ground_position(name).tolist(),
            "tower_height_m": float(
                ill._model_file(name, "illuminator_tower_height")["value"]
            ),
            "emission_m": emit.tolist(),
            "target": tel_name,
            "target_selection": how,
            "distance_m": dist,
            "height_difference_m": float(emit[2] - tel_pos[2]),
            "beam_zenith_deg": theta,
            "beam_azimuth_deg": phi,
            "beam_unit": unit.tolist(),
        }
        per[name] = entry
        if name in PLAN_POSITIONS_M:
            plan = np.asarray(PLAN_POSITIONS_M[name], dtype=float)
            rel = ill._ground_position(name)
            key = name.lower().replace("-", "_")
            metrics[f"{key}_position_max_abs_diff_m"] = float(
                np.max(np.abs(rel - plan))
            )
    metrics["illuminators_checked"] = len(ILLUMINATORS)
    metrics["positions_matching_plan_within_0p5m"] = int(
        all(
            v < 0.5 for k, v in metrics.items() if k.endswith("position_max_abs_diff_m")
        )
    )
    metrics["min_target_distance_m"] = min(e["distance_m"] for e in per.values())
    details = {
        "reference_class": "analytic",
        "reference_note": "plan values (CAL-IL-09, rounded to 1 m) are the array-centre frame of the model; "
        "the illuminator design wavelength and pulse are checked in the metrics of the flux and timing modes",
        "illuminators": per,
        "model_design": {
            "wavelength_nm": WAVELENGTH_NM,
            "pulse": "Gauss, width 0 (instantaneous)",
            "angular": "gauss width 0 (isotropic)",
        },
    }
    return metrics, details


def _point_argv(distance_m, photons, out, bunch=None):
    return cli.obdeect(
        "sources",
        "run",
        "point-source",
        observation_level="2150",
        spectrum=f"fixed:wavelength_nm={WAVELENGTH_NM:g}",
        position=f"0,0,{distance_m:g}",
        photons=str(photons),
        events="1",
        telescope_radius=f"{TELESCOPE_RADIUS_M:g}",
        seed=str(SEED),
        o=str(out),
    )


def flux_mode(root, args):
    """Flux law check without counting noise on the gate.

    The Monte Carlo hit fraction f = N_hit / N has relative error sqrt((1-f)/(f N)); a 1e-4 gate
    needs ~1e9 hits, far beyond a local run. The gated quantities are therefore geometric and
    deterministic: (1) every hit direction lies inside the exact cone of the telescope sphere,
    theta <= alpha with sin alpha = R/D (excess of the largest hit angle over alpha, gate 1e-4);
    (2) the hit directions are uniform in solid angle inside that cone (u = 1 - cos theta uniform
    on [0, u_alpha], KS p, Holm over the distances). The counted fraction with its binomial error
    is recorded against the exact cone formula; it is not gated.
    """
    from scipy import stats

    rows, p_values, excess = [], [], []
    for distance in args.distances:
        out = root / f"flux-{distance:g}m.pst"
        common.command(
            _point_argv(distance, args.photons, out), root / f"flux-{distance:g}m.log"
        )
        _, data = readers.read_native(
            out, keys=("cx", "cy", "cz"), require_events=False
        )
        out.unlink(missing_ok=True)
        hits = int(data["cz"].size)
        expected = cm.hit_fraction_isotropic_sphere(distance, TELESCOPE_RADIUS_M)
        alpha = math.asin(TELESCOPE_RADIUS_M / distance)
        theta = np.arccos(
            np.clip(-data["cz"], -1.0, 1.0)
        )  # source at (0, 0, D) looks along -z
        excess.append(float(theta.max() / alpha - 1.0))
        u_alpha = 1.0 - math.cos(alpha)
        u = 1.0 - np.cos(theta)
        p_values.append(
            float(stats.kstest(u / u_alpha, lambda x: np.clip(x, 0.0, 1.0)).pvalue)
        )
        obs = hits / args.photons
        rows.append(
            {
                "distance_m": distance,
                "hits": hits,
                "counted_fraction": obs,
                "expected_fraction": expected,
                "counted_relative_difference": obs / expected - 1.0,
                "counted_relative_se": cm.poisson_relative_error(
                    hits, args.photons, expected
                ),
                "max_angle_over_alpha_minus_one": excess[-1],
                "uniformity_ks_p": p_values[-1],
            }
        )
    rejected = gates.holm(p_values, ALPHA_KS_FLUX)
    metrics = {
        "cone_edge_excess_max": max(excess),
        "uniformity_holm_rejections": int(sum(rejected)),
        "uniformity_ks_p_min": min(p_values),
        "distances_checked": len(rows),
        "photons_per_distance": args.photons,
        "counted_relative_difference_max_abs": max(
            abs(r["counted_relative_difference"]) for r in rows
        ),
    }
    details = {
        "reference_class": "analytic",
        "rows": rows,
        "gate_note": "flux law: the counted fraction needs ~1e9 hits for a 1e-4 gate (not run); "
        "the gate uses the exact cone edge and the solid-angle uniformity of the hits. The counted "
        "fraction is recorded with its binomial error (see rows).",
        "law": "Phi = K P exp(-mu D) / D^2; geometric part here: fraction = (1 - cos alpha)/2, sin alpha = R/D",
        "horizontal_extinction": "not implemented: a horizontal-path check needs an obdeect propagation run on a horizontal geometry",
        "seed": SEED,
    }
    return metrics, details


def timing_mode(root, args):
    out = root / "timing.pst"
    common.command(
        _point_argv(TIMING_DISTANCE_M, args.photons, out), root / "timing.log"
    )
    _counts, data = readers.read_native(
        out, keys=("x", "y", "z", "t"), require_events=False
    )
    if data["t"].size == 0:
        raise RuntimeError("timing run wrote no photons")
    # The point-source stream stores the emission point (x, y, z) of each photon, here the source at
    # (0, 0, D). Plane through the telescope centre perpendicular to the line of sight: z = 0.
    # Path from the emission point to that plane is |z|, which is D for the on-axis source.
    plane_path = np.abs(data["z"])
    arrival = data["t"] + plane_path / SPEED_OF_LIGHT
    expected = TIMING_DISTANCE_M / SPEED_OF_LIGHT
    deviation = arrival - expected
    metrics = {
        "arrival_mean_deviation_ns": float(np.mean(deviation)),
        "arrival_max_abs_deviation_ns": float(np.max(np.abs(deviation))),
        "arrival_expected_ns": expected,
        "photons": int(data["t"].size),
        "emission_time_mean_ns": float(np.mean(data["t"])),
    }
    details = {
        "reference_class": "analytic",
        "note": "stream t is the emission time (fixed pulse at 0) and (x, y, z) the emission point; the "
        "arrival at the plane z = 0 is t + |z| / c. This checks the time convention and the axial path, not "
        "an independent propagation: the expected value D/c is the same geometry",
        "distance_m": TIMING_DISTANCE_M,
        "seed": SEED,
    }
    return metrics, details


LIDAR_LAYOUT_M = (
    217381.0,
    3185155.0,
    2158.5,
)  # RLDN-01, layout document (UTM 28R / 19J)


def lidar_mode(root, args):
    """CAL-LAS-02: is RLDN-01 a model element? Position check against the layout value (record)."""
    del root, args
    root_dir = common.models_root() / "model_parameters"
    elements = sorted(p.name for p in root_dir.glob("*")) if root_dir.is_dir() else []
    lidar = [
        name for name in elements if "RLD" in name.upper() or "LIDAR" in name.upper()
    ]
    metrics = {
        "lidar_model_elements_found": len(lidar),
        "layout_position_easting_m": LIDAR_LAYOUT_M[0],
        "layout_position_northing_m": LIDAR_LAYOUT_M[1],
        "layout_position_altitude_m": LIDAR_LAYOUT_M[2],
    }
    details = {
        "reference_class": "measurement",
        "lidar_elements": lidar,
        "record_reason": "the Raman lidar RLDN-01 is not an element of simulation models 8.0.0 "
        "(no RLDN/lidar directory in model_parameters); the layout value is recorded and the "
        "geometry check of the lidar cases cannot be made from the model",
    }
    return metrics, details


def pulse_mode(root, args):
    """CAL-IL-06: illuminator pulse. Jitter 0.25 ns (Gaussian) and a top-hat of width 2 ns (the
    ASTRI pulser width option >= 2 ns): KS against the analytic shape, Holm over the two, and the
    normalised moments with delta-method standard errors (gate margin 1e-3, se <= margin/4).
    The point source is at 20 m so that about 1.6e7 photons hit the telescope sphere (11 %)."""
    from scipy import stats

    distance = 20.0
    results = {}
    for label, option, sigma_or_width, shape in (
        ("gauss_jitter", "gauss:sigma_ns=0.25", 0.25, "gauss"),
        ("tophat_2ns", "tophat:width_ns=2", 2.0, "tophat"),
    ):
        out = root / f"pulse-{label}.pst"
        argv = _point_argv(distance, args.photons, out)
        argv = [*argv, "--pulse", option]
        common.command(argv, root / f"pulse-{label}.log")
        _, data = readers.read_native(out, keys=("t",), require_events=False)
        out.unlink(missing_ok=True)
        t = data["t"]
        if shape == "gauss":
            ks = stats.kstest(t / sigma_or_width, "norm")
            sd_an = sigma_or_width
        else:
            half = sigma_or_width / 2.0
            ks = stats.kstest(
                t,
                lambda x, h=half, w=sigma_or_width: np.clip((x + h) / w, 0.0, 1.0),
            )
            sd_an = sigma_or_width / math.sqrt(12.0)
        n_hit = t.size
        mean_dev = float(t.mean()) / sd_an
        std_dev = float(t.std(ddof=1)) / sd_an - 1.0
        m4 = float(np.mean((t - t.mean()) ** 4))
        std_t = float(t.std(ddof=1))
        results[label] = {
            "hits": int(n_hit),
            "ks_p": float(ks.pvalue),
            "ks_statistic": float(ks.statistic),
            "mean_normalised_deviation": mean_dev,
            "mean_normalised_deviation_se": 1.0 / math.sqrt(n_hit),
            "std_normalised_deviation": std_dev,
            "std_normalised_deviation_se": math.sqrt(
                max(m4 - std_t**4, 0.0) / (4 * std_t**2 * n_hit)
            )
            / sd_an,
            "analytic_sd_ns": sd_an,
        }
    p_values = [results[k]["ks_p"] for k in results]
    rejected = gates.holm(p_values, ALPHA_KS_FLUX)
    metrics = {
        "pulse_holm_rejections": int(sum(rejected)),
        "gauss_jitter_ks_p": results["gauss_jitter"]["ks_p"],
        "tophat_2ns_ks_p": results["tophat_2ns"]["ks_p"],
        "gauss_jitter_mean_normalised_deviation": results["gauss_jitter"][
            "mean_normalised_deviation"
        ],
        "gauss_jitter_mean_normalised_deviation_se": results["gauss_jitter"][
            "mean_normalised_deviation_se"
        ],
        "gauss_jitter_std_normalised_deviation": results["gauss_jitter"][
            "std_normalised_deviation"
        ],
        "gauss_jitter_std_normalised_deviation_se": results["gauss_jitter"][
            "std_normalised_deviation_se"
        ],
        "tophat_2ns_mean_normalised_deviation": results["tophat_2ns"][
            "mean_normalised_deviation"
        ],
        "tophat_2ns_mean_normalised_deviation_se": results["tophat_2ns"][
            "mean_normalised_deviation_se"
        ],
        "tophat_2ns_std_normalised_deviation": results["tophat_2ns"][
            "std_normalised_deviation"
        ],
        "tophat_2ns_std_normalised_deviation_se": results["tophat_2ns"][
            "std_normalised_deviation_se"
        ],
    }
    details = {
        "reference_class": "analytic",
        "results": results,
        "note": "stream t is the emission time of the pulse (point source at (0,0,20 m)); jitter 0.25 ns "
        "Gaussian and 2 ns top-hat as the ASTRI pulser options (illuminator design: Gauss width 0 in the model)",
        "photons_per_run": args.photons,
        "seed": SEED,
    }
    return metrics, details


def muon_mode(root, args):
    """CAL-MU-01 (aperture level): Cherenkov photons of a head-on muon through the telescope sphere.

    Track: vertical (zenith 0), impact (0, 0), from 10 km to the ground; index n - 1 = 2.9e-4; band
    300-600 nm. A photon emitted at height h on the track at the Cherenkov angle (cos theta = 1/n)
    reaches the sphere (radius R, centre on the track) when h sin theta <= R, whatever its azimuth. The
    expected count per event is therefore dN/dx * R / sin theta with dN/dx the Frank-Tamm yield of the
    band (cal_methods.frank_tamm_yield_per_m). Counts are Poisson draws; events are summed over
    args.events so that the statistical error is below the 2 % gate. The azimuthal uniformity of the
    emission about the track (ring symmetry) is tested with KS. Optical efficiency of the telescope
    (ray tracing of the 8.0.0 optical model) is NOT applied here: the comparison is the aperture yield.
    """
    from scipy import stats

    n_minus_one = 2.9e-4
    radius = TELESCOPE_RADIUS_M
    out = root / "muon.pst"
    argv = cli.obdeect(
        "sources",
        "run",
        "muon",
        observation_level="2150",
        wavelength_min="300",
        wavelength_max="600",
        n_minus_one=f"{n_minus_one:g}",
        telescope_radius=f"{radius:g}",
        start_height="10000",
        impact_x="0",
        impact_y="0",
        zenith="0",
        azimuth="0",
        events=str(args.events),
        seed=str(SEED),
        o=str(out),
    )
    common.command(argv, root / "muon.log")
    counts, data = readers.read_native(
        out, keys=("cx", "cy", "cz"), require_events=False
    )
    out.unlink(missing_ok=True)
    counts = np.asarray(counts, dtype=float)
    cos_c = 1.0 / (1.0 + n_minus_one)
    sin_c = math.sqrt(1.0 - cos_c**2)
    dndx = cm.frank_tamm_yield_per_m(n_minus_one, 300.0, 600.0)
    expected = dndx * radius / sin_c
    mean = float(counts.mean())
    se = (
        float(counts.std(ddof=1) / math.sqrt(counts.size))
        if counts.size > 1
        else float("inf")
    )
    phi = np.arctan2(data["cy"].astype(float), data["cx"].astype(float))
    ks = stats.kstest(phi, stats.uniform(loc=-math.pi, scale=2 * math.pi).cdf)
    metrics = {
        "events": int(counts.size),
        "photons_total": int(data["cz"].size),
        "yield_per_event": mean,
        "expected_per_event": expected,
        "yield_relative_difference": mean / expected - 1.0,
        "yield_relative_difference_se": se / expected,
        "azimuth_ks_p": float(ks.pvalue),
        "dndx_per_m": dndx,
        "max_track_height_m": radius / sin_c,
    }
    details = {
        "reference_class": "analytic",
        "track": {"zenith_deg": 0.0, "impact_m": [0.0, 0.0], "start_height_m": 10000.0},
        "cherenkov_cos": cos_c,
        "analytic": "N = dN/dx * R / sin(theta_c), Frank-Tamm dN/dx over 300-600 nm",
        "limitation": "aperture yield; optical efficiency (ray tracing of the 8.0.0 telescope) not included",
        "seed": SEED,
    }
    return metrics, details


def image_mode(root, args):
    """CAL-IL-03 / CAL-IL-04 / CAL-IL-07: illuminator image and pe versus xyzls + sim_telarray (container).

    Runs the existing illuminator comparison (illuminator.analyse, imported) for args.illuminator at the three
    distances, with the number of events and photons per event of this call (smoke statistics first). The
    gated metrics are the photon and pe ratios of the illuminator adapter (G-EQ); the pixel-map chi2 is
    recorded as the image comparison. D80 and centroid of CAL-IL-03 are not computed by that adapter
    (recorded as not implemented)."""
    from obdeect_validation.adapters import illuminator as ill

    ill.EVENTS = args.events
    ill.PHOTONS_PER_EVENT = args.photons
    namespace = argparse.Namespace(instrument=args.illuminator)
    metrics, details = ill.analyse(root, namespace)
    details["cal_mapping"] = {
        "CAL-IL-03": "pixel-map chi2 of the camera image (illuminator adapter); D80 and centroid not computed",
        "CAL-IL-04": "photon and pe ratios (illuminator adapter), G-EQ",
        "CAL-IL-07": "end-to-end pe per photon of the chain (same ratio, recorded)",
        "events": args.events,
        "photons_per_event": args.photons,
    }
    return metrics, details


MODES = {
    "geometry": geometry_mode,
    "flux": flux_mode,
    "timing": timing_mode,
    "lidar": lidar_mode,
    "pulse": pulse_mode,
    "muon": muon_mode,
    "image": image_mode,
}


def analyse(root: Path, args):
    return MODES[args.mode](root, args)


def _add_arguments(parser):
    parser.add_argument("mode", choices=sorted(MODES))
    parser.add_argument("illuminator", nargs="?", default="ILLN-01")
    parser.add_argument(
        "--photons", type=int, default=FLUX_PHOTONS
    )  # pulse mode: 1.5e8
    parser.add_argument(
        "--distances", type=float, nargs="+", default=list(FLUX_DISTANCES_M)
    )
    parser.add_argument("--events", type=int, default=100)  # muon mode


def main():
    common.results_main(analyse, __doc__.splitlines()[0], add_arguments=_add_arguments)


if __name__ == "__main__":
    main()
