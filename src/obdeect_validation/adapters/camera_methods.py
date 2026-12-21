"""Pure analysis functions of the camera stage S3 (camera-s3 package).

Arrays in, numbers out: no simulation is run here, so every function is unit-tested with synthetic
data (tests/test_camera_methods.py). The run adapter (camera_stimuli.py) turns the simulator
outputs into the arrays these functions take.

Conventions:
- ``*_rel`` values are relative differences candidate/reference - 1 unless the name says otherwise.
- Standard errors are event-cluster errors (clusters = telescope events), never per pixel.
- Charges are high-gain window sums above the pedestal (ADC); pe values are simulator truth.
"""

from __future__ import annotations

import math

import numpy as np

from obdeect_validation import gates

#: Distribution test: Anderson-Darling p-values, Holm over this many pixel groups, alpha.
DIST_ALPHA = 0.001
DIST_GROUPS = 8
#: Afterpulse tail threshold [pe] (LST-CAM-09).
AFTERPULSE_PE = 4.0
#: Overlap window of the HG/LG charge ratio [pe] (NC-REQ-02).
HG_LG_OVERLAP_PE = (20.0, 400.0)


# --------------------------------------------------------------------------------------------
# Ratios and fractions with event-cluster errors
# --------------------------------------------------------------------------------------------


def _ratio_residuals(num, den) -> tuple[float, np.ndarray]:
    """Ratio of sums R = sum(num)/sum(den) and its per-event linearised residuals z_e.

    sum(z_e) = 0 by construction; z_e = (num_e - R den_e) / sum(den).
    """
    n = np.asarray(num, dtype=float)
    d = np.asarray(den, dtype=float)
    if n.size < 2 or d.sum() <= 0:
        raise ValueError(
            "a ratio needs at least two events with a positive denominator"
        )
    ratio = float(n.sum() / d.sum())
    return ratio, (n - ratio * d) / d.sum()


def _cluster_se(z) -> float:
    """Event-cluster standard error of a sum of per-event terms with zero total."""
    z = np.asarray(z, dtype=float)
    k = z.size
    return float(math.sqrt(k / (k - 1) * np.sum(z**2)))


def cluster_ratio_of_sums(num_a, den_a, num_b, den_b) -> tuple[float, float]:
    """Relative difference R_a / R_b - 1 of two ratios of sums, with a paired event-cluster se.

    R_a = sum(num_a)/sum(den_a) and likewise R_b. The two tools run on the same events, so the
    linearised residuals of the two ratios are paired (same event index): identical inputs give 0.
    """
    r_a, z_a = _ratio_residuals(num_a, den_a)
    r_b, z_b = _ratio_residuals(num_b, den_b)
    if r_b == 0:
        raise ValueError("reference ratio is zero")
    value = r_a / r_b - 1.0
    dz = z_a / r_b - r_a * z_b / r_b**2
    return float(value), _cluster_se(dz)


def fraction_difference(
    events_hits_n, events_total_n, events_hits_r, events_total_r
) -> tuple[float, float]:
    """Absolute difference of two fractions (candidate - reference), paired event-cluster se."""
    r_c, z_c = _ratio_residuals(events_hits_n, events_total_n)
    r_r, z_r = _ratio_residuals(events_hits_r, events_total_r)
    return float(r_c - r_r), _cluster_se(z_c - z_r)


def afterpulse_tail(pe_truth, threshold_pe: float = AFTERPULSE_PE) -> np.ndarray:
    """Per event: number of pixels with at least ``threshold_pe`` photoelectrons (truth)."""
    pe = np.asarray(pe_truth, dtype=float)
    if pe.ndim != 2:
        raise ValueError("pe_truth must be (events, pixels)")
    return (pe >= threshold_pe).sum(axis=1).astype(float)


def afterpulse_tail_ratio(pe_native, pe_sim, threshold_pe: float = AFTERPULSE_PE):
    """Tail fraction (pixels with >= threshold pe over all pixel-events), candidate/reference - 1."""
    pe_n = np.asarray(pe_native, dtype=float)
    pe_s = np.asarray(pe_sim, dtype=float)
    hits_n = afterpulse_tail(pe_n, threshold_pe)
    hits_s = afterpulse_tail(pe_s, threshold_pe)
    tot_n = np.full(hits_n.size, float(pe_n.shape[1]))
    tot_s = np.full(hits_s.size, float(pe_s.shape[1]))
    return cluster_ratio_of_sums(hits_n, tot_n, hits_s, tot_s)


# --------------------------------------------------------------------------------------------
# Single pe: distribution tests
# --------------------------------------------------------------------------------------------


def spectrum_distribution_test(
    charges_native, charges_sim, groups: int = DIST_GROUPS, alpha: float = DIST_ALPHA
) -> dict:
    """Two-sample Anderson-Darling per pixel group (pixel index mod groups), Holm over the groups.

    charges_*: (events, pixels). Pixels of one event share the light, gain and noise draw, so
    their charges are not independent samples. Each event contributes ONE value per pixel group,
    the mean charge over the pixels of the group, and the sample size is the number of events.
    A rejection makes the verdict FAIL (G-DIST, p-value alone never passes). A p-value that SciPy
    floors at 0.001 is a rejection candidate (p <= 0.001) and is flagged in ``floored``.
    """
    cn = np.asarray(charges_native, dtype=float)
    cs = np.asarray(charges_sim, dtype=float)
    if cn.shape != cs.shape or cn.ndim != 2:
        raise ValueError("charges must be two (events, pixels) arrays of equal shape")
    pvalues = []
    effective = []
    floored = []
    for g in range(groups):
        idx = np.arange(cn.shape[1]) % groups == g
        result = gates.distribution_pvalue(
            cn[:, idx].mean(axis=1), cs[:, idx].mean(axis=1)
        )
        effective.append(result["pvalue"])
        pvalues.append(result["pvalue_scipy"])
        floored.append(result["floored"])
    rejected = gates.holm(effective, alpha)
    return {
        "test": "ad",
        "events": int(cn.shape[0]),
        "p_values": pvalues,
        "floored": floored,
        "min_p": float(min(pvalues)),
        # Holm-adjusted smallest p-value: m * p_(1) (rejects at alpha exactly when a group is rejected).
        "holm_min_p": float(min(1.0, len(effective) * min(effective))),
        "min_p_floored": bool(any(floored)),
        "rejected": int(sum(rejected)),
        "reject": int(any(rejected)),
    }


def pe_relative_bias_per_event(charges_native, charges_sim) -> tuple[float, float, int]:
    """Mean charge per event (sum over pixels), candidate/reference - 1 and its se (paired events)."""
    cn = np.asarray(charges_native, dtype=float).sum(axis=1)
    cs = np.asarray(charges_sim, dtype=float).sum(axis=1)
    value, se = gates.paired_relative_difference(cn, cs)
    return float(value), float(se), int(cn.size)


# --------------------------------------------------------------------------------------------
# Single pe: photostatistics and two-Gaussian fit (NC-REQ-05, NC-REQ-06)
# --------------------------------------------------------------------------------------------


def photostatistics_gain(
    var_signal, var_pedestal, mean_signal, excess_factor: float = 0.0
) -> float:
    """Gain from the photostatistics relation sigma^2 - sigma_ped^2 = g (1 + beta^2) <x>.

    beta is the excess noise factor (0 for an ideal Poisson-only PMT). Units: ADC per pe.
    """
    if mean_signal <= 0:
        raise ValueError("mean_signal must be positive")
    return float((var_signal - var_pedestal) / ((1.0 + excess_factor**2) * mean_signal))


def two_gaussian_spe_gain(charges, bins: int = 200) -> dict:
    """Gain from a fit of pedestal + single-pe Gaussians to the charge histogram.

    Model (density in charge x): (1 - p) N(x; 0, s0) + p N(x; g, s1) with the pedestal at 0 (charges
    are pedestal-subtracted). Returns gain (ADC/pe), p (pe probability), widths, and the fit success.
    """
    from scipy.optimize import curve_fit

    q = np.asarray(charges, dtype=float).ravel()
    if q.size < 100:
        raise ValueError("the two-Gaussian fit needs at least 100 charges")
    sigma0 = 1.4826 * float(np.median(np.abs(q - np.median(q))))
    sigma0 = max(sigma0, 1e-6)
    # Initial single-pe position: median of the charges clearly above the pedestal peak.
    above = q[q > 3.0 * sigma0]
    g0 = float(np.median(above)) if above.size else 5.0 * sigma0
    p0 = float(np.clip(above.size / q.size, 0.01, 0.99))
    lo, hi = float(np.percentile(q, 0.1)), float(np.percentile(q, 99.9))
    hist, edges = np.histogram(q, bins=bins, range=(lo, hi), density=True)
    centres = 0.5 * (edges[1:] + edges[:-1])

    def model(x, p, g, s0, s1):
        def gauss(x, mu, s):
            return np.exp(-0.5 * ((x - mu) / s) ** 2) / (np.sqrt(2 * np.pi) * s)

        return (1 - p) * gauss(x, 0.0, s0) + p * gauss(x, g, s1)

    try:
        popt, _ = curve_fit(
            model,
            centres,
            hist,
            p0=[p0, g0, sigma0, max(sigma0, 0.5 * g0 / 2)],
            bounds=([0.0, 1e-3, 1e-6, 1e-6], [1.0, np.inf, np.inf, np.inf]),
            maxfev=20000,
        )
        ok = True
    except RuntimeError, ValueError:
        popt = np.array([np.nan, np.nan, np.nan, np.nan])
        ok = False
    return {
        "gain_adc_per_pe": float(popt[1]),
        "pe_probability": float(popt[0]),
        "sigma_pedestal": float(popt[2]),
        "sigma_spe": float(popt[3]),
        "fit_ok": int(ok),
    }


def relative_error(value: float, reference: float) -> float:
    """value / reference - 1."""
    if reference == 0:
        raise ValueError("reference must be non-zero")
    return float(value / reference - 1.0)


# --------------------------------------------------------------------------------------------
# Linearity and gain switching
# --------------------------------------------------------------------------------------------


def switch_fraction(hg_samples, fadc_max: float) -> np.ndarray:
    """Per event: fraction of pixels whose high-gain trace reaches fadc_max (switch to low gain).

    hg_samples: (events, pixels, samples). Returns one value per event.
    """
    peak = np.asarray(hg_samples, dtype=float).max(axis=-1)
    return (peak >= fadc_max).mean(axis=1)


def clipping_mismatch(samples_native, samples_sim, fadc_max: float) -> dict:
    """Clipping checks (G-EXACT): samples above fadc_max, and clipped samples on one side only."""
    n = np.asarray(samples_native, dtype=float)
    s = np.asarray(samples_sim, dtype=float)
    if n.shape != s.shape:
        raise ValueError("samples must have equal shapes")
    above = int(np.sum(n > fadc_max) + np.sum(s > fadc_max))
    mismatch = int(np.sum((n >= fadc_max) != (s >= fadc_max)))
    return {"above_max": above, "clip_mismatch": mismatch}


def lg_hg_ratio(
    pe_hg, charge_lg, charge_hg, hg_clipped, window=HG_LG_OVERLAP_PE
) -> float:
    """Charge ratio LG/HG in the overlap window of the true pe (unclipped HG).

    pe_hg: truth pe per pixel-event; charge_*: charge per pixel-event (same shape). Only entries with
    lo <= pe <= hi and HG not clipped contribute.
    """
    lo, hi = window
    pe = np.asarray(pe_hg, dtype=float)
    keep = (pe >= lo) & (pe <= hi) & (~np.asarray(hg_clipped, dtype=bool))
    if not keep.any():
        raise ValueError("no pixel-events in the overlap window")
    hg = np.asarray(charge_hg, dtype=float)[keep].sum()
    lg = np.asarray(charge_lg, dtype=float)[keep].sum()
    if hg <= 0:
        raise ValueError("non-positive HG charge in the overlap window")
    return float(lg / hg)


def saturation_scale_analytic(n_pe, cells: float) -> np.ndarray:
    """SiPM cell saturation: pe scale exp(-(n - 1) / cells) for n pe in a pixel (SST-CAM-03)."""
    n = np.asarray(n_pe, dtype=float)
    if cells <= 0:
        raise ValueError("cells must be positive")
    return np.exp(-(n - 1.0) / cells)


def saturation_scale_observed(pe_observed, pe_linear) -> np.ndarray:
    """Observed scale: pe_observed / pe_linear per level (both as mean pe per pixel)."""
    obs = np.asarray(pe_observed, dtype=float)
    lin = np.asarray(pe_linear, dtype=float)
    if np.any(lin <= 0):
        raise ValueError("linear pe must be positive")
    return obs / lin


def saturation_deviation(pe_observed, pe_linear, cells: float) -> float:
    """Max |observed scale - exp(-(n-1)/cells)| over levels, n = linear pe per pixel (G-ANA 1e-3)."""
    scale = saturation_scale_observed(pe_observed, pe_linear)
    analytic = saturation_scale_analytic(pe_linear, cells)
    return float(np.max(np.abs(scale - analytic)))


# --------------------------------------------------------------------------------------------
# Pedestal, NSB and AC coupling
# --------------------------------------------------------------------------------------------


def dc_rise_linearity(rise_by_multiplier: dict[float, float]) -> float:
    """Max relative deviation of the baseline rise from linearity in the NSB multiplier k.

    rise(k) must equal k * rise(1) (G-ANA). rise_by_multiplier must contain key 1.0.
    """
    if 1.0 not in rise_by_multiplier:
        raise ValueError("the multiplier 1.0 is needed as reference")
    base = rise_by_multiplier[1.0]
    if base == 0:
        raise ValueError("zero rise at the reference multiplier")
    return float(
        max(
            abs(rise / (k * base) - 1.0)
            for k, rise in rise_by_multiplier.items()
            if k > 0
        )
    )


# --------------------------------------------------------------------------------------------
# Pixel-level response
# --------------------------------------------------------------------------------------------


def pixel_relative_spread(pe_per_pixel) -> float:
    """Relative RMS (std/mean) over pixels of the mean pe per pixel (LST-CAM-05)."""
    pe = np.asarray(pe_per_pixel, dtype=float)
    if pe.size < 2 or pe.mean() <= 0:
        raise ValueError("need at least two pixels with positive mean")
    return float(pe.std(ddof=1) / pe.mean())


def time_mean_difference_ns(times_native, times_sim) -> tuple[float, float]:
    """Mean (candidate - reference) time in ns with event-cluster se (LST-CAM-06 / FC-CAM-05)."""
    return gates.cluster_mean_se(
        np.asarray(times_native, dtype=float) - np.asarray(times_sim, dtype=float)
    )


# --------------------------------------------------------------------------------------------
# Requirement-level observables (B-TEL-1010, B-TEL-1030, B-TEL-1380, B-TEL-1390)
# --------------------------------------------------------------------------------------------


def transfer_function_deviation(n_in, n_out) -> float:
    """Max relative deviation of the response from a straight line through the origin (B-TEL-1390).

    The slope is the least-squares slope through the origin; the requirement is 8 %.
    """
    x = np.asarray(n_in, dtype=float)
    y = np.asarray(n_out, dtype=float)
    if x.size != y.size or x.size < 2 or np.all(x == 0):
        raise ValueError("need two or more input/output pairs with non-zero inputs")
    slope = float(np.sum(x * y) / np.sum(x * x))
    if slope == 0:
        raise ValueError("zero response slope")
    mask = x > 0
    return float(np.max(np.abs(y[mask] / (slope * x[mask]) - 1.0)))


# --------------------------------------------------------------------------------------------
# Paired event bootstrap (standard errors of statistics that have no analytic error)
# --------------------------------------------------------------------------------------------

#: Bootstrap replicas of the camera statistics (fits are slow; 30 gives a usable se).
BOOTSTRAP_REPLICAS = 30


def paired_bootstrap_se(
    statistic, arrays, n_boot: int = BOOTSTRAP_REPLICAS, seed: int = 1
) -> float:
    """Standard error of statistic(*arrays) by resampling events jointly (paired).

    arrays: arrays with the event index first (same length); each replica draws one set of event
    indices and applies it to every array, so the two tools stay paired.
    """
    arrs = [np.asarray(a) for a in arrays]
    n = arrs[0].shape[0]
    if n < 2 or any(a.shape[0] != n for a in arrs):
        raise ValueError(
            "bootstrap needs two or more events with equal first dimensions"
        )
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        try:
            v = float(statistic(*[a[idx] for a in arrs]))
        except ValueError, ZeroDivisionError, RuntimeError:
            continue
        if math.isfinite(v):
            values.append(v)
    if len(values) < 2:
        return float("inf")
    return float(np.std(values, ddof=1))


def gain_ratio_minus_one(charges_native, charges_sim) -> float:
    """Two-Gaussian SPE gain of the native over sim minus one (both fitted to the pooled charges)."""
    gn = two_gaussian_spe_gain(np.asarray(charges_native, dtype=float).ravel())[
        "gain_adc_per_pe"
    ]
    gs = two_gaussian_spe_gain(np.asarray(charges_sim, dtype=float).ravel())[
        "gain_adc_per_pe"
    ]
    return relative_error(gn, gs)


def photostat_ratio_minus_one(
    charges_native, charges_sim, var_ped_native: float, var_ped_sim: float
) -> float:
    """Photostatistics gain of the native over sim minus one (pedestal variances fixed)."""
    cn = np.asarray(charges_native, dtype=float).ravel()
    cs = np.asarray(charges_sim, dtype=float).ravel()
    gn = photostatistics_gain(cn.var(ddof=1), var_ped_native, float(cn.mean()))
    gs = photostatistics_gain(cs.var(ddof=1), var_ped_sim, float(cs.mean()))
    return relative_error(gn, gs)


def transfer_difference_bootstrap(
    pe_native_levels,
    pe_sim_levels,
    photons,
    n_boot: int = BOOTSTRAP_REPLICAS,
    seed: int = 1,
) -> tuple[float, float, float]:
    """B-TEL-1390 transfer-function deviation of each tool and of the difference, with se.

    pe_*_levels: one array of per-event pe sums per level (levels in the order of photons). Events are
    resampled independently per level, paired between the tools. Returns (dev_native, dev_sim,
    se of dev_native - dev_sim).
    """
    levels = len(photons)
    if len(pe_native_levels) != levels or len(pe_sim_levels) != levels:
        raise ValueError("one array per level is needed for both tools")
    mean_n = np.array([np.mean(a) for a in pe_native_levels])
    mean_s = np.array([np.mean(a) for a in pe_sim_levels])
    dev_n = transfer_function_deviation(photons, mean_n)
    dev_s = transfer_function_deviation(photons, mean_s)
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(n_boot):
        bn, bs = [], []
        for a, b in zip(pe_native_levels, pe_sim_levels):
            idx = rng.integers(0, len(a), len(a))
            bn.append(np.mean(np.asarray(a)[idx]))
            bs.append(np.mean(np.asarray(b)[idx]))
        try:
            values.append(
                transfer_function_deviation(photons, bn)
                - transfer_function_deviation(photons, bs)
            )
        except ValueError:
            continue
    se = float(np.std(values, ddof=1)) if len(values) > 1 else float("inf")
    return float(dev_n), float(dev_s), se
