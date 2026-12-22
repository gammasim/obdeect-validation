"""Cross-check of the independent slant-depth implementations on one synthetic atmosphere.

The four implementations are kept separate on purpose (independent references):
  - curvature_chapman.slant_depth_chapman: exact Chapman function of an exponential atmosphere,
  - curvature_chapman.slant_depth_table: Simpson on the log10-linear extinction table,
  - upward_extinction._slant_depth: scipy quad on the same table (upward_common.Transmission),
  - curvature_corsika_geometry.slant_depth_curved: Gauss-Legendre on a density profile.
They must agree on an exponential atmosphere (H = 8 km) with R = CORSIKA radius.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from obdeect_validation.adapters import curvature_chapman as ch
from obdeect_validation.adapters import curvature_corsika_geometry as cg
from obdeect_validation.adapters import physics_constants as pc
from obdeect_validation.adapters import upward_common as uc
from obdeect_validation.adapters import upward_extinction as ue

# Measured maxima over CASES: table vs exact 5e-5 (tau linear in log10 h between 99 nodes),
# Simpson vs quad on the same table 1.3e-7, profile vs exact 3e-15. Tolerances are 2-300x above.
TOL_TABLE_VS_EXACT = 1e-4
TOL_TABLE_VS_TABLE = 1e-6
TOL_PROFILE_VS_EXACT = 1e-9

TOP_M = ch.TOP_M
CASES = [(0.0, 2000.0), (60.0, 2000.0), (80.0, 2000.0), (85.0, 5000.0), (60.0, 15000.0)]


@pytest.fixture(scope="module")
def tables(tmp_path_factory):
    path = tmp_path_factory.mktemp("synthetic") / "table.dat"
    ch.write_table(path)
    heights, tau = ch.read_table(path)
    return path, heights, tau


def _profile():
    h_m = np.arange(0.0, TOP_M + 1.0, 1000.0)
    rho = 1e-3 * np.exp(-(h_m - ch.SITE_M) / ch.SCALE_HEIGHT_M)
    return {"h_m": h_m, "rho": rho, "thick_table": np.zeros_like(h_m)}


@pytest.mark.parametrize(("zenith", "h_t"), CASES)
def test_slant_depth_implementations_agree(tables, zenith, h_t):
    path, heights, tau = tables
    cos_t = math.cos(math.radians(zenith))
    sin_t = math.sin(math.radians(zenith))
    p = (pc.EARTH_RADIUS_CORSIKA_M + h_t) * sin_t
    # slant_depth_chapman is written for h_t = H2 (the site); scale to the density at h_t.
    exact = ch.slant_depth_chapman(h_t, TOP_M, cos_t) * math.exp(
        -(h_t - ch.SITE_M) / ch.SCALE_HEIGHT_M
    )
    table = ch.PiecewiseTable(heights, tau)
    simpson = ch.slant_depth_table(table, h_t, TOP_M, cos_t, intervals=10**6)
    quad = ue._slant_depth(
        uc.Transmission(path), 400.0, p, h_t, TOP_M, pc.EARTH_RADIUS_CORSIKA_M
    )
    assert simpson == pytest.approx(quad, rel=TOL_TABLE_VS_TABLE)
    assert simpson == pytest.approx(exact, rel=TOL_TABLE_VS_EXACT)
    # The profile integral is a mass column; compare the slant/vertical ratio with the exact one.
    profile = _profile()
    ratio_profile = cg.slant_depth_curved(
        profile, h_t, zenith, pc.EARTH_RADIUS_CORSIKA_M, site_altitude_m=h_t
    ) / cg.thick_from_density(profile, h_t)
    vertical = ch.exact_depth(TOP_M) - ch.exact_depth(h_t)
    assert ratio_profile == pytest.approx(exact / vertical, rel=TOL_PROFILE_VS_EXACT)


def test_physics_constants_values():
    assert pc.C_M_PER_NS == pc.C_M_PER_S / 1e9
    assert pc.EARTH_RADIUS_CORSIKA_M == 6371315.0
    assert pc.EARTH_MEAN_RADIUS_M == 6371008.8


def test_interp_log_height_matches_numpy():
    nodes = np.array([1000.0, 10000.0, 100000.0])
    values = np.array([0.0, 1.0, 3.0])
    assert pc.interp_log_height(3000.0, nodes, values) == pytest.approx(
        np.interp(math.log10(3000.0), np.log10(nodes), values), rel=0, abs=0
    )
    assert pc.interp_log_height(1e7, nodes, values) == 3.0
