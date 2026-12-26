"""simtools flasher chain (obdeect photon stream) against the default light-emission chain.

Reference: ``simtools-simulate-flasher`` with the default chain (LightEmission program of
sim_telarray, then sim_telarray). Candidate: the same flasher with the obdeect chain
(``obdeect_flasher stream_to_simtel sim_telarray:bypass_optics=camera_entrance``). Both use the light source
LSFS-design, telescope LSTS-01, South, model 7.0.0, and the same flasher photon yield per event.
The two samples are independent (different random seeds), so events are not paired.

Both runs must use the same instrument seed (``--instrument_seed 1``): the instrument seed sets
the per-pixel realisation (gains, mirror deviations). With different instrument seeds the pixel
shapes differ by more than the statistics (two default runs with different seeds: reduced chi2
about 11, 230 pixels beyond 5 sigma; with the same seed: chi2 about 1, none). The simulation seeds
differ, so the samples are independent.

Values written (standard errors from the event-to-event scatter of each sample); the tolerances
are in the case files (sources.simtools-flasher-chain*):
- Total photoelectrons per event: candidate/reference ratio with its standard error
  (``source_camera.camera_metrics``).
- Pixel shape: per pixel, the share of the event total (pixel p.e. over the event p.e.). The
  difference of the mean shares is compared with its standard error. The reduced chi2 over the
  tested pixels and the largest per-pixel significance are written (the shares sum to one, which
  removes one degree of freedom). Only pixels with at least ``MIN_PIXEL_PE`` mean p.e. per event
  in both samples are tested.

Moment gate (``--gate moments``, used by the illuminator case): the illuminator spot is
reflected by the mirrors, and the mirror misalignment realisation differs between sim_telarray
(its instrument seed) and obdeect (its model seed). The per-pixel test is therefore not a valid
gate for this case. Reference-vs-reference check (South ILLS-01/LSTS-01, 40 events, instrument
seeds 1 and 2, same simulation settings): per-pixel reduced chi2 70.4 with 74 of 138 pixels
beyond 5 sigma; centroid x differs by 0.73 +- 0.21 mm, width by 1.03 +- 0.09 mm (0.7 %). The
reference-vs-candidate per-pixel chi2 (28.5) is of the same order, so it is recorded only.
The moment values, per event means: centroid x and y in degrees (camera mm over the effective
focal length of the simtel file) and in pixel pitches, with their standard errors; length and width (sqrt of the eigenvalues of the second moments) as relative differences.
No standard error is written for length and width: the reference-vs-reference width differs by
1.03 +- 0.09 mm (0.7 %), i.e. 12 standard errors, so the event scatter does not bound the
run-to-run (mirror realisation) spread of the size. Total p.e. ratio: as above.
"""

from pathlib import Path

import numpy as np
from eventio import SimTelFile

from obdeect_validation.adapters import common, source_camera

MIN_PIXEL_PE = 10.0  # mean p.e. per event in both samples for a pixel to be tested
TELESCOPE = 0  # sim_telarray index of the one telescope of the flasher runs


def event_images(path, telescope=TELESCOPE):
    """Return the photoelectrons per pixel of each triggered event: array (events, pixels)."""
    images = []
    with SimTelFile(str(path)) as stream:
        for event in stream:
            pe = event.get("photoelectrons", {}).get(telescope)
            if pe is not None:
                images.append(np.asarray(pe["photoelectrons"], dtype=np.float64))
    if not images:
        raise ValueError(f"no triggered events of telescope {telescope} in {path}")
    return np.vstack(images)


def _mean_and_error(values):
    """Mean over events and its standard error (event-to-event scatter)."""
    if values.shape[0] < 2:
        raise ValueError("pixel comparison needs at least two events per sample")
    return values.mean(axis=0), values.std(axis=0, ddof=1) / np.sqrt(values.shape[0])


def pixel_comparison(reference_events, candidate_events, min_pe=MIN_PIXEL_PE):
    """
    Compare the pixel shapes of two samples of events and return the metrics.

    Parameters
    ----------
    reference_events, candidate_events : array
        Photoelectrons per pixel, one row per event (independent samples).
    min_pe : float
        Minimum mean photoelectrons per event in both samples for a pixel to be tested.

    Returns
    -------
    dict
        Tested pixels, pixels beyond 5 sigma, the largest significance and the reduced chi2.
    """
    reference = np.asarray(reference_events, dtype=float)
    candidate = np.asarray(candidate_events, dtype=float)
    ref_share = reference / reference.sum(axis=1, keepdims=True)
    cand_share = candidate / candidate.sum(axis=1, keepdims=True)
    ref_mean, ref_error = _mean_and_error(ref_share)
    cand_mean, cand_error = _mean_and_error(cand_share)
    tested = (
        (reference.mean(axis=0) >= min_pe)
        & (candidate.mean(axis=0) >= min_pe)
        & (ref_error > 0)
        & (cand_error > 0)
    )
    if not tested.any():
        raise ValueError("pixel comparison: no pixel with enough p.e. in both samples")
    significance = np.abs(cand_mean - ref_mean)[tested] / np.hypot(
        ref_error[tested], cand_error[tested]
    )
    ndof = max(int(tested.sum()) - 1, 1)
    from scipy import stats

    chi2 = float(np.sum(significance**2))
    return {
        "image_chi2_ndf": ndof,
        "image_chi2_p_value": float(stats.chi2.sf(chi2, ndof)),
        "pixels_tested": int(tested.sum()),
        "pixels_beyond_5_sigma": int(np.count_nonzero(significance > 5.0)),
        "pixel_max_significance": float(significance.max()),
        "image_reduced_chi2": float(np.sum(significance**2) / ndof),
    }


def _camera_settings(path):
    """sim_telarray camera settings of the first telescope in the file."""
    with SimTelFile(str(path)) as stream:
        for _ in stream:
            break
        description = stream.telescope_descriptions[
            next(iter(stream.telescope_descriptions))
        ]
        return description["camera_settings"]


def camera_positions_mm(path, telescope=TELESCOPE):
    """Pixel x and y [mm] of one telescope (sim_telarray camera settings, metres)."""
    settings = _camera_settings(path)
    return (
        np.asarray(settings["pixel_x"], dtype=np.float64) * 1000.0,
        np.asarray(settings["pixel_y"], dtype=np.float64) * 1000.0,
    )


def effective_focal_length_mm(settings) -> float:
    """Effective focal length [mm] of camera settings (metres); the nominal one if not set."""
    value = float(settings.get("effective_focal_length", 0.0) or 0.0)
    if not value > 0.0:
        value = float(settings["focal_length"])
    if not value > 0.0:
        raise ValueError("camera settings have no positive focal length")
    return value * 1000.0


def mm_to_deg(value_mm: float, focal_length_mm: float) -> float:
    """Angle [deg] of a camera-plane offset [mm] at the focal length [mm] (small angles)."""
    return float(np.degrees(value_mm / focal_length_mm))


def containment_diameter(pe, radius, fraction=0.8):
    """Diameter of the circle containing fraction of the p.e., from the pixel distances radius to
    the centre; linear interpolation of the cumulative p.e. between pixel radii."""
    order = np.argsort(radius)
    cumulative = np.concatenate([[0.0], np.cumsum(pe[order])])
    distances = np.concatenate([[0.0], radius[order]])
    return 2.0 * float(np.interp(fraction * cumulative[-1], cumulative, distances))


def event_moments(images, x, y):
    """Per event: total p.e., centroid x, y, length, width, D80 [mm] (rows of the array)."""
    rows = []
    for pe in images:
        total = pe.sum()
        if total <= 0:
            continue
        cx = (pe * x).sum() / total
        cy = (pe * y).sum() / total
        dx, dy = x - cx, y - cy
        sxx = (pe * dx * dx).sum() / total
        syy = (pe * dy * dy).sum() / total
        sxy = (pe * dx * dy).sum() / total
        eigenvalues = np.linalg.eigvalsh(np.array([[sxx, sxy], [sxy, syy]]))
        d80 = containment_diameter(pe, np.hypot(dx, dy))
        rows.append(
            (total, cx, cy, np.sqrt(eigenvalues[1]), np.sqrt(eigenvalues[0]), d80)
        )
    if len(rows) < 2:
        raise ValueError(
            "moment comparison needs at least two triggered events per sample"
        )
    return np.array(rows)


def moment_comparison(reference_path, candidate_path):
    """Moment values (see module docstring): centroid differences in pixel pitches with their
    standard errors, and relative length and width differences."""
    x, y = camera_positions_mm(reference_path)
    x_cand, y_cand = camera_positions_mm(candidate_path)
    if not (np.allclose(x, x_cand) and np.allclose(y, y_cand)):
        raise ValueError(
            "reference and candidate cameras differ: moment gate not applicable"
        )
    nearest = _nearest_pitch_mm(x, y)
    focal = effective_focal_length_mm(_camera_settings(reference_path))
    focal_cand = effective_focal_length_mm(_camera_settings(candidate_path))
    if not np.isclose(focal, focal_cand, rtol=1e-6):
        raise ValueError(
            "reference and candidate focal lengths differ: moment gate not applicable"
        )
    ref = event_moments(event_images(reference_path), x, y)
    cand = event_moments(event_images(candidate_path), x, y)
    ref_mean, ref_error = _mean_and_error(ref)
    cand_mean, cand_error = _mean_and_error(cand)
    difference = cand_mean - ref_mean
    error = np.hypot(ref_error, cand_error)
    return {
        "centroid_x_difference_deg": mm_to_deg(difference[1], focal),
        "centroid_x_difference_deg_se": mm_to_deg(error[1], focal),
        "centroid_y_difference_deg": mm_to_deg(difference[2], focal),
        "centroid_y_difference_deg_se": mm_to_deg(error[2], focal),
        "effective_focal_length_mm": focal,
        "centroid_x_difference_pitch": float(difference[1] / nearest),
        "centroid_x_difference_pitch_se": float(error[1] / nearest),
        "centroid_y_difference_pitch": float(difference[2] / nearest),
        "centroid_y_difference_pitch_se": float(error[2] / nearest),
        "length_relative_difference": float(difference[3] / ref_mean[3]),
        "width_relative_difference": float(difference[4] / ref_mean[4]),
        "d80_relative_difference": float(difference[5] / ref_mean[5]),
        "d80_relative_difference_se": float(error[5] / ref_mean[5]),
        "centroid_pitch_mm": nearest,
        "mean_reference": dict(zip(MOMENT_NAMES, ref_mean.tolist(), strict=True)),
        "mean_candidate": dict(zip(MOMENT_NAMES, cand_mean.tolist(), strict=True)),
        "difference": dict(zip(MOMENT_NAMES, difference.tolist(), strict=True)),
        "error": dict(zip(MOMENT_NAMES, error.tolist(), strict=True)),
    }


MOMENT_NAMES = (
    "pe_total",
    "centroid_x_mm",
    "centroid_y_mm",
    "length_mm",
    "width_mm",
    "d80_mm",
)


def _nearest_pitch_mm(x, y):
    """Median nearest-neighbour distance of the pixels [mm] (the pixel pitch)."""
    points = np.column_stack([x, y])
    distances = np.sqrt(((points[:, None, :] - points[None, :, :]) ** 2).sum(axis=2))
    np.fill_diagonal(distances, np.inf)
    return float(np.median(distances.min(axis=1)))


def camera_comparison(reference_path, candidate_path):
    """Return (metrics, details) of the comparison of two sim_telarray outputs."""
    reference = source_camera.camera_totals(reference_path)
    candidate = source_camera.camera_totals(candidate_path)
    camera = source_camera.camera_metrics(reference, candidate)
    pixels = pixel_comparison(
        event_images(reference_path), event_images(candidate_path)
    )
    reference_events = reference[TELESCOPE][0].size
    candidate_events = candidate[TELESCOPE][0].size
    metrics = {
        "reference_event_count": int(reference_events),
        "candidate_event_count": int(candidate_events),
        "event_count_delta": int(candidate_events - reference_events),
        "pe_ratio": camera["pe_ratio"],
        "pe_ratio_se": camera["pe_ratio_se"],
        "image_reduced_chi2": pixels["image_reduced_chi2"],
        "image_chi2_p_value": pixels["image_chi2_p_value"],
        "pixel_max_significance": pixels["pixel_max_significance"],
    }
    details = {
        "camera": camera,
        "pixels": pixels,
        "min_pixel_pe_per_event": MIN_PIXEL_PE,
        "reference": str(reference_path),
        "candidate": str(candidate_path),
    }
    return metrics, details


def moment_camera_comparison(reference_path, candidate_path):
    """Return (metrics, details) with the moment gate; per-pixel chi2 is recorded only."""
    reference = source_camera.camera_totals(reference_path)
    candidate = source_camera.camera_totals(candidate_path)
    camera = source_camera.camera_metrics(reference, candidate)
    moments = moment_comparison(reference_path, candidate_path)
    pixels = pixel_comparison(
        event_images(reference_path), event_images(candidate_path)
    )
    reference_events = reference[TELESCOPE][0].size
    candidate_events = candidate[TELESCOPE][0].size
    metrics = {
        "reference_event_count": int(reference_events),
        "candidate_event_count": int(candidate_events),
        "event_count_delta": int(candidate_events - reference_events),
        "pe_ratio": camera["pe_ratio"],
        "pe_ratio_se": camera["pe_ratio_se"],
        "centroid_x_difference_deg": moments["centroid_x_difference_deg"],
        "centroid_x_difference_deg_se": moments["centroid_x_difference_deg_se"],
        "centroid_y_difference_deg": moments["centroid_y_difference_deg"],
        "centroid_y_difference_deg_se": moments["centroid_y_difference_deg_se"],
        "centroid_x_difference_pitch": moments["centroid_x_difference_pitch"],
        "centroid_x_difference_pitch_se": moments["centroid_x_difference_pitch_se"],
        "centroid_y_difference_pitch": moments["centroid_y_difference_pitch"],
        "centroid_y_difference_pitch_se": moments["centroid_y_difference_pitch_se"],
        "length_relative_difference": moments["length_relative_difference"],
        "width_relative_difference": moments["width_relative_difference"],
        "d80_relative_difference": moments["d80_relative_difference"],
        "d80_relative_difference_se": moments["d80_relative_difference_se"],
    }
    details = {
        "camera": camera,
        "moments": moments,
        "pixels_recorded_only": pixels,
        "reference": str(reference_path),
        "candidate": str(candidate_path),
    }
    return metrics, details


#: Moment values averaged over instrument seeds, with the standard error from their scatter.
SEED_GATED = (
    "pe_ratio",
    "centroid_x_difference_deg",
    "centroid_y_difference_deg",
    "centroid_x_difference_pitch",
    "centroid_y_difference_pitch",
    "length_relative_difference",
    "width_relative_difference",
    "d80_relative_difference",
)


def seed_average(per_seed):
    """Metrics of several instrument seeds: mean of each value of SEED_GATED, its standard error
    from the scatter between seeds (ddof 1) and the degrees of freedom. The scatter holds the
    mirror realisation, which the event statistics of one seed do not."""
    n = len(per_seed)
    metrics = {}
    for name in SEED_GATED:
        values = np.array([m[name] for m in per_seed], dtype=float)
        metrics[name] = float(values.mean())
        metrics[f"{name}_se"] = float(values.std(ddof=1) / np.sqrt(n))
    for name in ("reference_event_count", "candidate_event_count"):
        metrics[name] = int(sum(m[name] for m in per_seed))
    metrics["event_count_delta"] = int(
        sum(abs(m["event_count_delta"]) for m in per_seed)
    )
    metrics["seed_dof"] = n - 1
    return metrics


def _add_arguments(parser):
    parser.add_argument("--reference", type=Path, nargs="+", required=True)
    parser.add_argument("--candidate", type=Path, nargs="+", required=True)
    parser.add_argument("--gate", choices=("pixels", "moments"), default="pixels")


def analyse(root, args):
    """Metrics and details of the comparison; a candidate that did not produce output is blocked."""
    if len(args.reference) != len(args.candidate):
        raise ValueError("one candidate file per reference file (instrument seed)")
    for path in args.candidate:
        if not path.exists():
            raise FileNotFoundError(f"candidate sim_telarray output missing: {path}")
    compare = moment_camera_comparison if args.gate == "moments" else camera_comparison
    results = [
        compare(r.resolve(), c.resolve())
        for r, c in zip(args.reference, args.candidate, strict=True)
    ]
    if len(results) == 1:
        return results[0]
    if args.gate != "moments":
        raise ValueError("several instrument seeds need --gate moments")
    return seed_average([m for m, _ in results]), {"seeds": [d for _, d in results]}


def main():
    """Compare the two flasher outputs and write metrics.json and details.json."""
    common.results_main(analyse, __doc__, add_arguments=_add_arguments)


if __name__ == "__main__":
    main()
