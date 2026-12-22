"""Physical constants and small shared numerics for the atmosphere/propagation adapters.

Each value is defined once here; adapters import it instead of repeating the literal.
"""

from __future__ import annotations

import numpy as np

# Speed of light in vacuum, exact (SI definition).
C_M_PER_S = 299792458.0
# The same in m/ns (the unit of the stored photon times); exactly C_M_PER_S / 1e9.
C_M_PER_NS = 0.299792458
# CORSIKA CURVED radius (EARTH_RADIUS in the CORSIKA source) = obdeect default earth_radius_m.
# Deliberately different from EARTH_MEAN_RADIUS_M: the cases test against what CORSIKA uses.
EARTH_RADIUS_CORSIKA_M = 6371315.0
# IUGG mean Earth radius (site geometry on the real ellipsoid-averaged sphere).
EARTH_MEAN_RADIUS_M = 6371008.8


def interp_log_height(height_m, nodes_m, values):
    """Piecewise-linear interpolation of `values` against log10(height), flat beyond the nodes.

    `nodes_m` are the table heights in metres (ascending); `height_m` is clipped by np.interp.
    """
    return np.interp(
        np.log10(height_m), np.log10(np.asarray(nodes_m, dtype=float)), values
    )
