"""Image parameters of telescope camera images (S5, package showers): pure analysis.

Inputs are per-pixel photo-electrons, per-pixel mean arrival times and pixel positions; no
sim_telarray or obdeect is needed. Positions may be in any unit (the adapters pass metres
or degrees); times are in ns; the time gradient is in ns per position unit.

Contents:
  - tail-cut cleaning (picture and boundary thresholds, configurable per camera);
  - Hillas parameters (size, width, length, distance, skewness, time gradient);
  - paired comparison of Hillas parameters per telescope event (G-EQ on relative means with
    event-cluster standard errors, G-DIST with an unbinned two-sample test and Holm correction
    over the parameters; the decision uses the KS p-value, see paired_comparison);
  - muon ring fit (algebraic circle fit, ring width, intensity per unit arc).
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np

from obdeect_validation import gates

#: Tail-cut thresholds [pe] (picture, boundary) per camera. Conventional Hillas values; the
#: camera-specific choice is recorded in each case's details.json and can be overridden.
CAMERA_THRESHOLDS = {
    "LST": (8.0, 4.0),
    "MST": (8.0, 4.0),
    "SST": (8.0, 4.0),
}
#: Neighbours are pixels closer than this factor times the median nearest-neighbour spacing.
NEIGHBOUR_FACTOR = 1.5
#: Minimum number of cleaned pixels for a Hillas parameterisation.
MIN_PIXELS = 3
#: Holm-corrected significance level of the distribution test (G-DIST, plan README).
DIST_ALPHA = 0.001
#: Parameters compared with a relative (G-EQ) difference. The time gradient is not one of them: it
#: is zero-centred (mean-free slope in ns per position unit), so per-event ratios are heavy-tailed.
RELATIVE_PARAMETERS = ("size", "width", "length", "distance")
#: Parameters compared as absolute differences (candidate - reference, per event).
ABSOLUTE_PARAMETERS = ("skewness", "time_gradient")
HILLAS_PARAMETERS = RELATIVE_PARAMETERS + ABSOLUTE_PARAMETERS


def thresholds_for(camera: str) -> tuple[float, float]:
    """(picture, boundary) thresholds [pe] of a camera family; KeyError for unknown cameras."""
    return CAMERA_THRESHOLDS[camera]


def neighbour_matrix(x, y, factor: float = NEIGHBOUR_FACTOR) -> np.ndarray:
    """Boolean pixel adjacency: pixels closer than factor x median nearest-neighbour spacing."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size < 2:
        return np.zeros((x.size, x.size), dtype=bool)
    d = np.hypot(x[:, None] - x[None, :], y[:, None] - y[None, :])
    np.fill_diagonal(d, np.inf)
    spacing = float(np.median(d.min(axis=1)))
    adjacent = d < factor * spacing
    np.fill_diagonal(adjacent, False)
    return adjacent


def tailcut(pe, adjacent, picture: float, boundary: float) -> np.ndarray:
    """Tail-cut mask: core pixels with pe >= picture, plus boundary pixels with pe >= boundary
    that touch a core pixel. One pass (no iteration over boundary pixels)."""
    pe = np.asarray(pe, dtype=float)
    core = pe >= picture
    touches_core = adjacent.astype(int) @ core.astype(int) > 0
    return core | ((pe >= boundary) & touches_core)


def hillas(x, y, w, t=None) -> dict | None:
    """Hillas parameters of one image from pixel positions x, y and weights w (pe).

    Returns None when fewer than MIN_PIXELS pixels have w > 0 or the image has no spread.
    size: sum of w. distance: distance of the centre of gravity from the origin (camera centre).
    The major axis points away from the origin; skewness is the third moment along it in units
    of length^3. time_gradient: weighted least-squares slope of t against the coordinate along the
    major axis (ns per position unit); nan without times or with fewer than two timed pixels.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    w = np.asarray(w, dtype=float)
    keep = w > 0
    if np.count_nonzero(keep) < MIN_PIXELS:
        return None
    x, y, w = x[keep], y[keep], w[keep]
    size = float(w.sum())
    cx, cy = float(np.sum(w * x) / size), float(np.sum(w * y) / size)
    dx, dy = x - cx, y - cy
    cov = (
        np.array(
            [
                [np.sum(w * dx * dx), np.sum(w * dx * dy)],
                [np.sum(w * dx * dy), np.sum(w * dy * dy)],
            ]
        )
        / size
    )
    evals, evecs = np.linalg.eigh(cov)
    if evals[1] <= 0:
        return None
    # pixels on a line have zero width: width below 1e-3 of the length is rounding or the pixel
    # position accuracy (~1e-17 to 1e-4 deg); a zero reference is then excluded from the relative
    # differences instead of blowing them up
    minor = evals[0] if evals[0] > 1e-6 * evals[1] else 0.0
    length, width = math.sqrt(evals[1]), math.sqrt(minor)
    vx, vy = evecs[0, 1], evecs[1, 1]
    if cx * vx + cy * vy < 0:  # point the major axis away from the camera centre
        vx, vy = -vx, -vy
    p = dx * vx + dy * vy
    skewness = float(np.sum(w * p**3) / size / length**3)
    time_gradient = float("nan")
    if t is not None:
        t = np.asarray(t, dtype=float)[keep]
        finite = np.isfinite(t)
        if np.count_nonzero(finite) >= 2 and np.ptp(p[finite]) > 0:
            pw, tw, ww = p[finite], t[finite], w[finite]
            pm = np.sum(ww * pw) / ww.sum()
            tm = np.sum(ww * tw) / ww.sum()
            denom = np.sum(ww * (pw - pm) ** 2)
            if denom > 0:
                time_gradient = float(np.sum(ww * (pw - pm) * (tw - tm)) / denom)
    return {
        "size": size,
        "cog_x": cx,
        "cog_y": cy,
        "distance": math.hypot(cx, cy),
        "width": width,
        "length": length,
        "skewness": skewness,
        "time_gradient": time_gradient,
        "n_pixels": int(keep.sum()),
    }


def image_parameters(pe, times, x, y, adjacent, picture: float, boundary: float):
    """Tail-cut cleaning of one telescope image, then Hillas parameters of the surviving pixels.

    Returns None when the cleaned image has too few pixels. Only pixels with pe > 0 carry
    times; a pixel without a finite time does not enter the time gradient.
    """
    pe = np.asarray(pe, dtype=float)
    mask = tailcut(pe, adjacent, picture, boundary)
    if np.count_nonzero(mask) < MIN_PIXELS:
        return None
    t = None if times is None else np.asarray(times, dtype=float)
    result = hillas(
        np.asarray(x, dtype=float)[mask],
        np.asarray(y, dtype=float)[mask],
        pe[mask],
        None if t is None else t[mask],
    )
    if result is not None:
        result["picture"] = picture
        result["boundary"] = boundary
    return result


def paired_comparison(
    reference: Sequence[dict], candidate: Sequence[dict]
) -> dict[str, dict[str, float]]:
    """Paired per-event comparison of Hillas parameters (events = clusters).

    reference and candidate hold one Hillas dict per matched telescope event, in the same order.
    Relative parameters: per-event 2 (candidate - reference) / (candidate + reference) with
    event-cluster standard error (only events with both values > 0 contribute). Absolute parameters: per-event difference. Per parameter also
    an unbinned k-sample Anderson-Darling p-value (ad_p, as SciPy reports it, clamped to
    [0.001, 0.25]) and ``ad_p_floored``; one value per event, so events are the samples. The
    Holm-corrected decision (G-DIST, alpha DIST_ALPHA) uses the AD test only, a floored p-value
    counting as p <= 0.001, under "_dist" (rejected names).
    """
    if len(reference) != len(candidate):
        raise ValueError("reference and candidate need the same number of events")
    # rows of one shower (reused core positions, several telescopes) form one cluster
    shower = np.array([row.get("shower", i) for i, row in enumerate(reference)])
    out: dict[str, dict[str, float]] = {}
    pvalues: dict[str, float] = {}
    for name in HILLAS_PARAMETERS:
        r = np.array([row[name] for row in reference], dtype=float)
        c = np.array([row[name] for row in candidate], dtype=float)
        ok = np.isfinite(r) & np.isfinite(c)
        r, c = r[ok], c[ok]
        if name in RELATIVE_PARAMETERS:
            mean, se = gates.paired_symmetric_difference(c, r, shower[ok])
        else:
            mean, se = gates.clustered_mean_se(c - r, shower[ok])
        entry = {"value": float(mean), "se": float(se), "n": int(ok.sum())}
        if r.size >= 10 and np.unique(np.concatenate([r, c])).size > 1:
            result = gates.distribution_pvalue(r, c)
            entry["ad_p"] = float(result["pvalue_scipy"])
            entry["ad_p_floored"] = result["floored"]
            pvalues[name] = float(result["pvalue"])
        else:  # constant parameter (e.g. fixed width): no distribution test
            entry["ad_p"] = float("nan")
        out[name] = entry
    rejected = []
    holm_min_p = None
    if pvalues:
        names = list(pvalues)
        flags = gates.holm([pvalues[n] for n in names], alpha=DIST_ALPHA)
        rejected = [n for n, f in zip(names, flags) if f]
        # Smallest Holm-adjusted p-value: min(1, m * p_min). Holm rejects nothing at level alpha
        # exactly when this value exceeds alpha, so the case gates it with a range (min alpha).
        holm_min_p = min(1.0, len(pvalues) * min(pvalues.values()))
    out["_dist"] = {"rejected": rejected, "holm_min_p": holm_min_p, "alpha": DIST_ALPHA}
    return out
