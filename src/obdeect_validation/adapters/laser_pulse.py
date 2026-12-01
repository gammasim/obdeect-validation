"""Pulsed-laser port of the old laser-beam presets: geometry and pulse energy.

The old preset emitted a line of ``photons_per_m * L`` photons along the beam inside the field of
view (FoV) of a telescope (``L``: path length inside the cone). The pulse model emits one point
per pulse with ``E lambda / (h c)`` photons, starting at ``--start-height`` on the beam. To keep the
old setup like-for-like, the pulse starts where the beam enters the FoV, with the same direction
(divergence 0, a parallel beam, as in the sim_telarray reference LightEmission ``ls-beam``) and the
photon number of the old line:

    N = photons_per_m * L,   E = N h c / lambda        (exact SI constants)

Old setups (telescope at the origin of the sky frame, z above the observation level, FoV full
angle 15 deg, telescope pointing zenith 30 deg azimuth 0):

- laser-beam: laser (1000, 0, 0) m, beam zenith 60 deg azimuth 180 deg (upward, tilt 60 deg from
  the zenith, the default ``--max-tilt`` limit), 355 nm, photons_per_m 1000. The obdeect laser is at
  the reference position itself (z = 0, the observation level): obdeect accepts an upward beam from
  there, and the pulse starts at the FoV entry (``start_height_m``).
- scattered light: laser (-1000, 0, 3000) m, beam zenith 108.5 deg azimuth 0 deg (downward, tilt
  71.5 deg from nadir, so ``--max-tilt`` 75), 355 nm, photons_per_m 1000.

What the pulse cannot represent: the photons sit at one point, so the old extent of the primary line
(FoV exit and path length) is carried by the photon number only. Scattering in propagation then
starts at the FoV entry and continues along the rest of the beam; the analytic expectation of the
scattered-light case integrates over the same primaries.
"""

from __future__ import annotations

import math

import numpy as np

PLANCK_J_S = 6.62607015e-34
SPEED_OF_LIGHT_M_S = 299792458.0
FOV_FULL_DEG = 15.0
PHOTONS_PER_M = 1000.0
TELESCOPE_TILT_AXIS_DEG = (30.0, 0.0)  # zenith, azimuth of the telescope pointing


def unit_vector(zenith_deg, azimuth_deg):
    """Unit vector of the direction with zenith (from up) and astronomical azimuth (clockwise from north)."""
    z, a = math.radians(zenith_deg), math.radians(azimuth_deg)
    return np.array(
        [math.sin(z) * math.cos(a), -math.sin(z) * math.sin(a), math.cos(z)]
    )


def fov_crossing(origin, beam, axis, half_angle_deg):
    """Distances (s_enter, s_exit) [m] of origin + s * beam inside the forward cone of apex 0.

    The cone has axis ``axis`` and half opening angle ``half_angle_deg``; inside means
    |p - (p.a) a| <= tan(half) (p.a) with p.a > 0. Solves the quadratic in s exactly.
    Raises ValueError when the beam misses the FoV or an end is not on the forward nappe.
    """
    o, b, a = (np.asarray(v, dtype=float) for v in (origin, beam, axis))
    t2 = math.tan(math.radians(half_angle_deg)) ** 2
    ba, oa, ob = float(b @ a), float(o @ a), float(o @ b)
    qa = 1.0 - (1.0 + t2) * ba * ba
    qb = 2.0 * ob - 2.0 * (1.0 + t2) * oa * ba
    qc = float(o @ o) - (1.0 + t2) * oa * oa
    if qa <= 0.0:
        raise ValueError("beam direction outside the supported (A > 0) geometry")
    disc = qb * qb - 4.0 * qa * qc
    if disc <= 0.0:
        raise ValueError("beam does not cross the field of view")
    root = math.sqrt(disc)
    s_enter, s_exit = sorted(((-qb - root) / (2 * qa), (-qb + root) / (2 * qa)))
    for s in (s_enter, s_exit):
        if s < 0.0 or float((o + s * b) @ a) <= 0.0:
            raise ValueError(
                "FoV crossing is not on the forward nappe of the telescope"
            )
    return s_enter, s_exit


def pulse_for_fov(origin, zenith_deg, azimuth_deg, wavelength_nm=355.0):
    """Old-equivalent pulse of a laser at origin (sky frame, z above observation level).

    Returns a dict: beam (unit vector), s_enter, s_exit, path_length_m, start_height_m (z of the FoV
    entry on the beam), photons (N = 1000 L), pulse_energy_j (E = N h c / lambda), wavelength_nm.
    """
    beam = unit_vector(zenith_deg, azimuth_deg)
    axis = unit_vector(*TELESCOPE_TILT_AXIS_DEG)
    s_enter, s_exit = fov_crossing(origin, beam, axis, 0.5 * FOV_FULL_DEG)
    length = s_exit - s_enter
    photons = PHOTONS_PER_M * length
    energy = photons * PLANCK_J_S * SPEED_OF_LIGHT_M_S / (wavelength_nm * 1e-9)
    start = np.asarray(origin, dtype=float) + s_enter * beam
    return {
        "beam": beam.tolist(),
        "s_enter_m": s_enter,
        "s_exit_m": s_exit,
        "path_length_m": length,
        "entry_point_m": start.tolist(),
        "start_height_m": float(start[2]),
        "photons": photons,
        "pulse_energy_j": energy,
        "wavelength_nm": wavelength_nm,
        "photons_per_m": PHOTONS_PER_M,
    }
