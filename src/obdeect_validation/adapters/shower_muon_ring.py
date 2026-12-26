"""Muon rings (LST-SHW-06).

Mode aperture (G-ANA): obdeect sources run muon, vertical muons at impact distances 0-12 m. The
photons on the telescope sphere per unit arc of the ring (azimuth phi of the photon direction)
against the analytic value per event

    dN/dphi = (dN/dx) / (2 pi) * D(phi) / sin(theta_c),

with dN/dx the Frank-Tamm yield of the wavelength band and D(phi) the length of the chord through
the dish, from the muon impact point in direction phi.

Mode camera (G-EQ): CORSIKA muons through direct sim_telarray and through obdeect (optics) plus
the sim_telarray camera. A circle is fitted to the detected photo-electrons of each side on its
own (each run has its own random mirror alignment, which shifts the image; a common circle would
move photo-electrons between sectors): photo-electrons per arc sector of the ring annulus, and the
ring width (photo-electron weighted RMS of the radial distance). Events triggered on both sides.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import chain_optics as co
from obdeect_validation.adapters import chain_showers as cs
from obdeect_validation.adapters import common, readers
from obdeect_validation.adapters import obdeect_cli as cli
from obdeect_validation.adapters import shower_chain_params as scp

N_MINUS_ONE = 2.9e-4
BAND_NM = (300.0, 600.0)
DISH_RADIUS_M = 11.5
IMPACTS_M = (0.0, 3.0, 6.0, 9.0, 12.0)
ARCS = 12
SECTORS = 8
#: Aperture arcs with less than this fraction of the largest expected arc are not compared.
ARC_FLOOR = 0.25
#: Ring selection of the camera comparison.
MIN_PE = 100.0
ANNULUS_DEG = 0.25
RADIUS_DEG = (0.4, 1.5)


# ------------------------------------------------------------------ aperture


def chord_length(phi, impact: float, radius: float) -> np.ndarray:
    """Length inside the dish of the ray from (impact, 0) in direction phi."""
    phi = np.asarray(phi, float)
    along = impact * np.cos(phi)
    under = radius**2 - (impact * np.sin(phi)) ** 2
    root = np.sqrt(np.maximum(under, 0.0))
    far, near = -along + root, -along - root
    return np.where(under > 0, np.maximum(far, 0.0) - np.maximum(near, 0.0), 0.0)


def expected_arcs(impact, radius, dndx, sin_c, arcs=ARCS, sub=200) -> np.ndarray:
    """Expected photons per event in each of the arcs equal bins of phi in [-pi, pi)."""
    width = 2.0 * math.pi / arcs
    phi = -math.pi + (np.arange(arcs * sub) + 0.5) * width / sub
    density = dndx / (2.0 * math.pi) * chord_length(phi, impact, radius) / sin_c
    return density.reshape(arcs, sub).sum(axis=1) * width / sub


def aperture(root, args):
    from obdeect_validation.adapters import cal_methods as cm

    cos_c = 1.0 / (1.0 + N_MINUS_ONE)
    sin_c = math.sqrt(1.0 - cos_c**2)
    dndx = cm.frank_tamm_yield_per_m(N_MINUS_ONE, *BAND_NM)
    rows, points = [], []
    for impact in IMPACTS_M:
        out = root / f"muon-{impact:g}.pst"
        common.command(
            cli.obdeect(
                "sources", "run", "muon",
                observation_level="2150",
                wavelength_min=f"{BAND_NM[0]:g}",
                wavelength_max=f"{BAND_NM[1]:g}",
                n_minus_one=f"{N_MINUS_ONE:g}",
                telescope_radius=f"{DISH_RADIUS_M:g}",
                start_height="10000",
                impact_x=f"{impact:g}",
                impact_y="0",
                zenith="0",
                azimuth="0",
                events=str(args.events),
                seed=str(common.SIMTEL_SEED),
                o=str(out),
            ),
            root / f"muon-{impact:g}.log",
        )  # fmt: skip
        counts, data = readers.read_native(
            out, keys=("cx", "cy", "w"), require_events=False
        )
        out.unlink()
        events = len(counts)
        phi = np.arctan2(data["cy"].astype(float), data["cx"].astype(float))
        phi = (phi + args.inject_rotation + math.pi) % (2 * math.pi) - math.pi
        weight = data["w"].astype(float)
        found, _ = np.histogram(
            phi, bins=ARCS, range=(-math.pi, math.pi), weights=weight
        )
        square, _ = np.histogram(
            phi, bins=ARCS, range=(-math.pi, math.pi), weights=weight**2
        )
        expected = expected_arcs(impact, DISH_RADIUS_M, dndx, sin_c) * events
        for arc in np.flatnonzero(expected > ARC_FLOOR * expected.max()):
            rows.append(
                {
                    "impact_m": impact,
                    "arc": int(arc),
                    "value": float(found[arc] / expected[arc] * args.inject_scale - 1),
                    "se": float(math.sqrt(square[arc]) / expected[arc]),
                }
            )
        points.append(
            {
                "impact_m": impact,
                "events": events,
                "photons": float(found.sum()),
                "photon_rows": int(phi.size),
                "expected": float(expected.sum()),
            }
        )
    worst = gates.worst_by_verdict(rows, args.margin)
    metrics = {
        "ring_arc_analytic_rel_worst": worst["value"],
        "ring_arc_analytic_rel_worst_se": worst["se"],
        "ring_arcs_compared": len(rows),
    }
    return metrics, {"impacts": points, "arcs": rows, "dndx_per_m": dndx}


# ------------------------------------------------------------------ camera


def fit_circle(x, y, weight, iterations: int = 5):
    """Weighted least-squares circle (cx, cy, r) with re-selection of the pixels near the ring.

    Algebraic (Kasa) fit; after the first pass only pixels within ANNULUS_DEG of the circle are
    used. Returns None when fewer than 6 pixels carry signal or the radius is not positive.
    """
    use = weight > 1.0
    result = None
    for _ in range(iterations):
        if use.sum() < 6:
            return result
        w = np.sqrt(weight[use])
        a = np.column_stack([x[use], y[use], np.ones(use.sum())]) * w[:, None]
        b = (x[use] ** 2 + y[use] ** 2) * w
        solution = np.linalg.lstsq(a, b, rcond=None)[0]
        cx, cy = solution[0] / 2, solution[1] / 2
        squared = solution[2] + cx**2 + cy**2
        if squared <= 0:
            return result
        result = (float(cx), float(cy), float(math.sqrt(squared)))
        distance = np.hypot(x - cx, y - cy) - result[2]
        use = (weight > 1.0) & (np.abs(distance) < ANNULUS_DEG)
    return result


def ring_quantities(x, y, pe, circle, sectors: int = SECTORS):
    """(pe per arc sector within the annulus, pe-weighted RMS of the radial distance)."""
    cx, cy, radius = circle
    distance = np.hypot(x - cx, y - cy) - radius
    inside = np.abs(distance) < ANNULUS_DEG
    weight = pe[inside]
    if weight.sum() <= 0:
        return np.zeros(sectors), float("nan")
    phi = np.arctan2(y[inside] - cy, x[inside] - cx)
    arcs, _ = np.histogram(phi, bins=sectors, range=(-math.pi, math.pi), weights=weight)
    mean = np.average(distance[inside], weights=weight)
    width = math.sqrt(np.average((distance[inside] - mean) ** 2, weights=weight))
    return arcs, width


def ring_pairs(reference, candidate, x, y):
    """Per matched muon ring: arc photo-electrons and width of both sides, and the radius."""
    arcs_ref, arcs_cand, width_ref, width_cand, radii = [], [], [], [], []
    showers = []
    for key in sorted(set(reference) & set(candidate), key=int):
        a = reference[key].get("photoelectrons", {}).get(0)
        b = candidate[key].get("photoelectrons", {}).get(0)
        if a is None or b is None:
            continue
        pa = np.asarray(a["photoelectrons"], float)
        pb = np.asarray(b["photoelectrons"], float)
        if min(pa.sum(), pb.sum()) < MIN_PE:
            continue
        circles = [fit_circle(x, y, pe) for pe in (pa, pb)]
        if any(c is None or not RADIUS_DEG[0] < c[2] < RADIUS_DEG[1] for c in circles):
            continue
        ra, wa = ring_quantities(x, y, pa, circles[0])
        rb, wb = ring_quantities(x, y, pb, circles[1])
        if not (wa > 0 and wb > 0):
            continue
        arcs_ref.append(ra)
        arcs_cand.append(rb)
        width_ref.append(wa)
        width_cand.append(wb)
        radii.append(circles[0][2])
        showers.append(int(key) // 100)
    return (np.array(arcs_ref), np.array(arcs_cand), np.array(width_ref),
            np.array(width_cand), np.array(radii), np.array(showers))  # fmt: skip


def camera(root, args):
    source = args.input.resolve()
    config = args.config.resolve()
    config_dir = config.parent
    altitude = float(co.cfg_value(config.read_text(), "altitude"))
    cfg_text = (config_dir / f"CTAO-{args.telescope}.cfg").read_text()
    zenith, azimuth, header = co.pointing(source, args.zenith, args.azimuth)
    unit = common.write_zero_depth_table(root, co.UNIT_ATMOSPHERE)
    extra = [
        "-I" + str(config_dir), "-DTELESCOPE=1", "-C", "maximum_telescopes=1",
        "-C", f"atmospheric_transmission={unit}", "-C", "trigger_telescopes=1",
        # one draw of the pixel-to-pixel QE and gain spread moves a ring sector by 2 %, which
        # would compare the draws of two seeds: both sides use the nominal pixels
        "-C", "qe_variation=0", "-C", "gain_variation=0",
    ]  # fmt: skip

    def simulate(input_file, name, bypass, seed=()):
        return cs.simulate(
            root, input_file, name, bypass=bypass, config=str(config),
            extra=[*extra, *seed], zenith=zenith, azimuth=azimuth,
            altitude=f"{altitude:g}",
        )  # fmt: skip

    reference_path = simulate(source, "direct", 0)
    a = cs.camera_events(reference_path)
    if args.null_reference:
        second = ["-C", f"random_seed={co.NULL_SEED}"]
        b = cs.camera_events(simulate(source, "direct-null", 0, second))
    else:
        iact, bypass = co.candidate_stream(
            root,
            source,
            co.camera_rotation_deg(config_dir, cfg_text),
            telescope=args.telescope,
            model_version=args.model_version,
            zenith=zenith,
            azimuth=azimuth,
            mirror_class=co.camera_class(cfg_text),
            site_altitude_m=altitude,
        )
        b = cs.camera_events(simulate(iact, f"bypass{bypass}", bypass))
    x, y = scp.pixel_geometry(reference_path, 0)
    if args.inject_scale != 1.0:
        co.inject_candidate(b, args.inject_scale, 0.0)
    arcs_ref, arcs_cand, width_ref, width_cand, radii, showers = ring_pairs(a, b, x, y)
    if len(radii) < 2:
        raise RuntimeError("fewer than two muon rings in both runs")
    rows = []
    for sector in range(SECTORS):
        r, c = arcs_ref[:, sector], arcs_cand[:, sector]
        # ratio of the summed photo-electrons; se from the per-ring differences,
        # clustered by shower (five reuses of one muon)
        mean, se = gates.clustered_mean_se(c - r, showers)
        scale = len(r) / r.sum()
        rows.append(
            {"sector": sector, "value": float(mean * scale), "se": float(se * scale)}
        )
    worst = gates.worst_by_verdict(rows, args.margin)
    width_value, width_se = gates.clustered_mean_se(
        width_cand / width_ref - 1.0, showers
    )
    metrics = {
        "ring_arc_pe_rel_worst": worst["value"],
        "ring_arc_pe_rel_worst_se": worst["se"],
        "ring_width_rel": width_value,
        "ring_width_rel_se": width_se,
        "rings_compared": len(radii),
        "showers_compared": int(np.unique(showers).size),
        "ring_radius_mean_deg": float(radii.mean()),
        "ring_width_reference_deg": float(width_ref.mean()),
    }
    details = {
        "input": str(source),
        "arcs": rows,
        "selection": {
            "min_pe": MIN_PE,
            "annulus_deg": ANNULUS_DEG,
            "radius_deg": RADIUS_DEG,
        },
        "pointing": {"zenith_deg": zenith, "azimuth_deg": azimuth, "header": header},
    }
    return metrics, details


def analyse(root, args):
    root = Path(root).resolve()
    return {"aperture": aperture, "camera": camera}[args.mode](root, args)


def _add_arguments(parser):
    parser.add_argument("--mode", choices=("aperture", "camera"), required=True)
    parser.add_argument(
        "--events", type=int, default=100, help="aperture: muons per impact"
    )
    parser.add_argument("--margin", type=float, default=None)
    cli.input_argument(parser)
    parser.add_argument("--config", type=Path, help="camera: CTAO.cfg")
    parser.add_argument("--telescope", default="LSTN-01")
    parser.add_argument("--model-version", default="8.0.0")
    parser.add_argument("--zenith", type=float, default=None)
    parser.add_argument("--azimuth", type=float, default=None)
    parser.add_argument("--null-reference", action="store_true")
    parser.add_argument("--inject-scale", type=float, default=1.0)
    parser.add_argument("--inject-rotation", type=float, default=0.0)


def main():
    common.results_main(analyse, "LST-SHW-06 muon rings", add_arguments=_add_arguments)


if __name__ == "__main__":
    main()
