"""Analysis functions for the calibration-device cases (flashers, illuminators, muon rings).

Pure functions: analytic references, goodness-of-fit helpers, the 2-D Gaussian light-front fit,
radial/azimuthal binning for the photon-density comparison with LightEmission, and flux-law and
timing helpers. No obdeect or sim_telarray execution here; the adapters call these.

Conventions: angles in radians inside the functions unless a name says deg; times in ns;
distances in m; intensities per solid angle unless stated.
"""

from __future__ import annotations

import itertools
import math

import numpy as np

C_M_NS = 0.299792458
ALPHA_FS = 1.0 / 137.035999

# --------------------------------------------------------------------------- pulses


def emg_pdf(t, mu, sigma, tau):
    """Exponentially modified Gaussian: Gaussian(mu, sigma) convolved with exp(-t/tau).

    This is the rate of obdeect's ``complex`` pulse (gauss_rms_ns = sigma, decay_ns = tau).
    """
    from scipy import stats

    return stats.exponnorm.pdf(t, tau / sigma, loc=mu, scale=sigma)


def emg_cdf(t, mu, sigma, tau):
    from scipy import stats

    return stats.exponnorm.cdf(t, tau / sigma, loc=mu, scale=sigma)


def _edge_times(sigma, tau, levels=(0.1, 0.9)):
    """Times where the EMG pdf crosses the given fractions of its peak, rising and falling edge."""
    grid_lo, grid_hi = -10.0 * sigma, 10.0 * sigma + 20.0 * tau
    t = np.linspace(grid_lo, grid_hi, 200001)
    pdf = emg_pdf(t, 0.0, sigma, tau)
    peak_index = int(np.argmax(pdf))
    peak = pdf[peak_index]
    rising, falling = pdf[: peak_index + 1], pdf[peak_index:]
    t_rise = [
        float(np.interp(level * peak, rising, t[: peak_index + 1])) for level in levels
    ]
    # falling is decreasing: interpolate on reversed arrays
    t_fall = [
        float(np.interp(level * peak, falling[::-1], t[peak_index:][::-1]))
        for level in levels
    ]
    return t_rise, t_fall


def gauss_exp_from_rise_fall(rise_10_90_ns, fall_90_10_ns):
    """(sigma, tau) of the Gauss-Exponential pulse with the given 10-90 % rise and 90-10 % fall.

    Solves the EMG pdf so that its pulse edges (fractions 0.1 and 0.9 of the peak) reproduce the
    rise and fall times of the model parameter. Model convention (simtools pulse_shapes,
    ``generate_pulse_from_rise_fall_times``): the first Gauss-Exponential value is the 10-90 %
    rise, the second the 90-10 % fall.
    """
    from scipy import optimize

    def residual(p):
        sigma, tau = math.exp(p[0]), math.exp(p[1])
        t_rise, t_fall = _edge_times(sigma, tau)
        return [
            (t_rise[1] - t_rise[0]) / rise_10_90_ns - 1.0,
            (t_fall[0] - t_fall[1]) / fall_90_10_ns - 1.0,
        ]

    start = [
        math.log(max(rise_10_90_ns / 2.563, 1e-3)),
        math.log(max(fall_90_10_ns / 2.197, 1e-3)),
    ]
    result = optimize.least_squares(residual, start, xtol=1e-12, ftol=1e-12)
    if not result.success or max(abs(np.asarray(result.fun))) > 1e-6:
        raise ValueError("Gauss-Exponential edge fit did not converge")
    return math.exp(result.x[0]), math.exp(result.x[1])


def tophat_cdf(t, width_ns, centre_ns=0.0):
    """CDF of a top-hat of full width ``width_ns`` centred on ``centre_ns``."""
    return np.clip(
        (np.asarray(t, dtype=float) - (centre_ns - 0.5 * width_ns)) / width_ns, 0.0, 1.0
    )


def pulse_moments_emg(mu, sigma, tau):
    """Mean and standard deviation of the EMG pulse."""
    return mu + tau, math.sqrt(sigma**2 + tau**2)


def normalised_moment_deviation(
    observed_mean, observed_std, analytic_mean, analytic_std
):
    """(obs - analytic) mean and std, each in units of the analytic standard deviation."""
    return (
        (observed_mean - analytic_mean) / analytic_std,
        (observed_std - analytic_std) / analytic_std,
    )


# ----------------------------------------------------------------------- angles


def filled_cone_u_cdf(u, u0):
    """CDF in u = 1 - cos(theta) of a filled cone (uniform in solid angle) of half angle u0."""
    return np.clip(np.asarray(u, dtype=float) / u0, 0.0, 1.0)


def gauss_theta_max(sigma_rad):
    """Truncation angle of obdeect's Gauss table: min(5 sigma, pi)."""
    return min(5.0 * sigma_rad, math.pi)


def gauss_u_cdf(u, sigma_rad):
    """CDF in u = 1 - cos(theta) of the Gaussian angular intensity exp(-theta^2 / (2 sigma^2)).

    Intensity per solid angle, truncated at 5 sigma (obdeect angular table). Integrated
    numerically on theta with the solid-angle weight sin(theta) dtheta.
    """
    theta_max = gauss_theta_max(sigma_rad)
    theta = np.linspace(0.0, theta_max, 200001)
    weight = np.exp(-0.5 * (theta / sigma_rad) ** 2) * np.sin(theta)
    cumulative = np.concatenate(
        [[0.0], np.cumsum(0.5 * (weight[1:] + weight[:-1]) * np.diff(theta))]
    )
    cumulative /= cumulative[-1]
    u_grid = 1.0 - np.cos(theta)
    return np.interp(np.asarray(u, dtype=float), u_grid, cumulative)


def cos_to_u(cz):
    """u = 1 - cos(theta) from the cosine of the angle to the axis."""
    return 1.0 - np.asarray(cz, dtype=float)


# ------------------------------------------------------- 2-D Gaussian light front


def gauss2d(params, x, y):
    """Amplitude * exp(-((x-x0)^2 + (y-y0)^2) / (2 s^2)) + background."""
    amplitude, x0, y0, sigma, background = params
    return (
        amplitude * np.exp(-0.5 * ((x - x0) ** 2 + (y - y0) ** 2) / sigma**2)
        + background
    )


def gauss2d_fit(x, y, counts, sigma0=None):
    """Least-squares 2-D Gaussian fit to a binned map (Poisson-weighted residuals).

    x, y: bin-centre coordinates (flattened, same length as counts); counts: occupancy per bin.
    Returns sigma (in the units of x and y) with its error from the Jacobian covariance scaled
    by the reduced chi2, the centre, amplitude, background and chi2/ndf.
    """
    from scipy import optimize

    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    counts = np.asarray(counts, dtype=float).ravel()
    if x.size < 8 or x.size != y.size or x.size != counts.size:
        raise ValueError(
            "gauss2d_fit needs at least 8 bins with matching x, y and counts"
        )
    if counts.sum() <= 0:
        raise ValueError("gauss2d_fit needs a non-empty map")
    weights = np.sqrt(np.maximum(counts, 1.0))
    peak = float(counts.max())
    if sigma0 is None:
        sigma0 = float(np.sqrt(np.sum(counts * (x**2 + y**2)) / (2.0 * counts.sum())))
    start = [
        peak,
        float(np.sum(counts * x) / counts.sum()),
        float(np.sum(counts * y) / counts.sum()),
        max(sigma0, 1e-9),
        0.0,
    ]

    def residual(p):
        return (counts - gauss2d(p, x, y)) / weights

    result = optimize.least_squares(residual, start, method="lm", max_nfev=20000)
    ndf = x.size - len(start)
    chi2 = float(np.sum(result.fun**2))
    jac = result.jac
    try:
        cov = np.linalg.inv(jac.T @ jac) * max(chi2 / max(ndf, 1), 1e-12)
        errors = np.sqrt(np.abs(np.diag(cov)))
    except np.linalg.LinAlgError:
        errors = np.full(len(start), float("nan"))
    amplitude, x0, y0, sigma, background = result.x
    return {
        "sigma": float(abs(sigma)),
        "sigma_error": float(errors[3]),
        "x0": float(x0),
        "y0": float(y0),
        "amplitude": float(amplitude),
        "background": float(background),
        "chi2_ndf": chi2 / max(ndf, 1),
        "converged": bool(result.success),
    }


def angle_map(cx, cy, cz, edges):
    """Photon counts per 2-D bin of the direction offsets (cx/cz, cy/cz) [rad, small angles].

    Returns (x_centres, y_centres, counts) with counts[iy, ix]; the bins are the 'pixels' of the
    flat-field image in angle space.
    """
    cz = np.asarray(cz, dtype=float)
    keep = cz > 0
    tx = np.asarray(cx, dtype=float)[keep] / cz[keep]
    ty = np.asarray(cy, dtype=float)[keep] / cz[keep]
    counts, xe, ye = np.histogram2d(tx, ty, bins=[edges, edges])
    xc = 0.5 * (xe[1:] + xe[:-1])
    yc = 0.5 * (ye[1:] + ye[:-1])
    xg, yg = np.meshgrid(xc, yc)
    return xg.T.ravel(), yg.T.ravel(), counts.T.ravel()


def uniformity(values, expected=None):
    """RMS / mean of pixel values; after flat-fielding ``expected`` (per-pixel reference) divide first.

    Returns (rms_over_mean, mean, number of pixels).
    """
    v = np.asarray(values, dtype=float)
    if expected is not None:
        e = np.asarray(expected, dtype=float)
        ok = e > 0
        v = v[ok] / e[ok]
    v = v[np.isfinite(v)]
    mean = float(np.mean(v))
    rms = float(np.sqrt(np.mean((v - mean) ** 2)))
    return rms / mean, mean, int(v.size)


def poisson_uniformity_floor(mean_counts_per_pixel):
    """Expected RMS/mean of a flat map of Poisson counts with the given mean per pixel."""
    return 1.0 / math.sqrt(mean_counts_per_pixel)


# ------------------------------------------- photon density vs LightEmission (CAL-FL-02/03)


def radial_azimuthal_density(x, y, weights, r_edges, n_sectors=8):
    """Photons per unit area in radial rings (and in azimuthal sectors within each ring).

    x, y in metres on the camera plane; weights per photon (1 for unit photons). Returns
    (radial_density, radial_error, azimuthal_density) where azimuthal_density has shape
    (len(r_edges)-1, n_sectors). Errors are Poisson errors of the per-ring counts.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    w = np.asarray(weights, dtype=float) if weights is not None else np.ones_like(x)
    r = np.hypot(x, y)
    phi = np.mod(np.arctan2(y, x), 2 * math.pi)
    r_edges = np.asarray(r_edges, dtype=float)
    area = math.pi * (r_edges[1:] ** 2 - r_edges[:-1] ** 2)
    counts = np.histogram(r, bins=r_edges, weights=w)[0]
    radial = counts / area
    radial_err = np.sqrt(np.histogram(r, bins=r_edges, weights=w**2)[0]) / area
    az = np.zeros((len(r_edges) - 1, n_sectors))
    sector_edges = np.linspace(0.0, 2 * math.pi, n_sectors + 1)
    for i in range(len(r_edges) - 1):
        ring = (r >= r_edges[i]) & (r < r_edges[i + 1])
        sector_counts = np.histogram(phi[ring], bins=sector_edges, weights=w[ring])[0]
        sector_area = area[i] / n_sectors
        az[i] = sector_counts / sector_area
    return radial, radial_err, az


def ratio_equivalence_inputs(candidate, reference, candidate_err, reference_err):
    """Relative difference per bin (candidate/reference - 1) and its standard error per bin.

    Bins with a non-positive reference are dropped (returned as NaN).
    """
    c = np.asarray(candidate, dtype=float)
    r = np.asarray(reference, dtype=float)
    ce = np.asarray(candidate_err, dtype=float)
    re = np.asarray(reference_err, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        diff = np.where(r > 0, c / r - 1.0, np.nan)
        se = np.where(r > 0, np.sqrt((ce / r) ** 2 + (c * re / r**2) ** 2), np.nan)
    return diff, se


def time_vs_radius(r, t, r_edges):
    """Mean photon time per radial bin and its standard error of the mean (NaN for empty bins)."""
    r = np.asarray(r, dtype=float)
    t = np.asarray(t, dtype=float)
    means, errors = [], []
    for lo, hi in itertools.pairwise(r_edges):
        sel = t[(r >= lo) & (r < hi)]
        if sel.size < 2:
            means.append(float("nan"))
            errors.append(float("nan"))
            continue
        means.append(float(sel.mean()))
        errors.append(float(sel.std(ddof=1) / math.sqrt(sel.size)))
    return np.asarray(means), np.asarray(errors)


def quantise_time(t_ns, step_ns=1.0 / 32.0):
    """LightEmission's time grid: values rounded to multiples of step_ns (1/32 ns)."""
    return np.round(np.asarray(t_ns, dtype=float) / step_ns) * step_ns


def path_length_arrival_time(source_m, hit_m):
    """Arrival time offset from the path length source -> hit point, in ns (vacuum)."""
    d = np.linalg.norm(
        np.asarray(hit_m, dtype=float) - np.asarray(source_m, dtype=float), axis=-1
    )
    return d / C_M_NS


# -------------------------------------------------------- photon numbers and flux law


def event_rms_over_mean(event_totals):
    """Event-to-event RMS/mean of the photon totals (ddof 1) and the number of events."""
    totals = np.asarray(event_totals, dtype=float)
    mean = float(totals.mean())
    rms = float(totals.std(ddof=1))
    return rms / mean, mean, int(totals.size)


def hit_fraction_isotropic_sphere(distance_m, radius_m):
    """Fraction of an isotropic point source's photons hitting a sphere, exact in the cone form.

    f = (1 - cos alpha) / 2 with sin alpha = radius / distance (point outside the sphere).
    """
    if distance_m <= radius_m:
        raise ValueError("the source must be outside the sphere")
    sin_alpha = radius_m / distance_m
    return (1.0 - math.sqrt(1.0 - sin_alpha**2)) / 2.0


def flux_law(power, kappa, mu_per_m, distance_m):
    """Phi = K P exp(-mu D) / D^2 (ASTRI illuminator design), per unit area at distance D."""
    return kappa * power * math.exp(-mu_per_m * distance_m) / distance_m**2


def horizontal_extinction_integral(mu_of_s, path_m, n=200001):
    """exp(-integral of mu(s) ds) along a horizontal path of length path_m (trapezoid rule)."""
    s = np.linspace(0.0, path_m, n)
    mu = np.asarray(mu_of_s(s), dtype=float)
    tau = (
        float(np.trapezoid(mu, s))
        if hasattr(np, "trapezoid")
        else float(np.trapz(mu, s))
    )
    return math.exp(-tau)


def poisson_relative_error(hits, total_photons, fraction):
    """Relative standard error of a Monte Carlo hit fraction (binomial)."""
    if hits <= 0:
        return float("inf")
    return math.sqrt((1.0 - fraction) / (fraction * total_photons))


# ------------------------------------------------------------------------ muons


def frank_tamm_yield_per_m(n_minus_one, wl_min_nm, wl_max_nm, beta=1.0):
    """Cherenkov photons per metre of track in [wl_min, wl_max] (Frank-Tamm, constant index).

    dN/dx = 2 pi alpha (1 - 1/(beta^2 n^2)) (1/lambda_1 - 1/lambda_2); lambda in metres.
    Same formula as source_comparison.frank_tamm_per_metre; implemented here for the analytic
    reference, so that the muon case does not depend on the adapter that computes its input.
    """
    n = 1.0 + n_minus_one
    factor = 1.0 - 1.0 / (beta**2 * n**2)
    return (
        2.0
        * math.pi
        * ALPHA_FS
        * factor
        * (1.0 / (wl_min_nm * 1e-9) - 1.0 / (wl_max_nm * 1e-9))
    )


def cherenkov_cos(n_minus_one, beta=1.0):
    """cos of the Cherenkov angle for a constant index."""
    return 1.0 / (beta * (1.0 + n_minus_one))


def ring_arc_intensity(photons_on_ring, ring_radius_m):
    """Photons per unit arc length of a ring of given radius (azimuthal uniformity)."""
    return photons_on_ring / (2.0 * math.pi * ring_radius_m)
