"""SITE-ATM-15: geometric to geopotential height conversion against the EGM2008 integration.

The reference is fixtures/egm2008-geopotential-height.csv: the output of
project-notes Sites/GeopotentialHeight/geopot.cc (integral of the EGM2008 gravity from the
ellipsoid, GeographicLib 2.4) for the two site positions (provenance in the file header).

No conversion of the atmospheric profiles exists in obdeect, simtools or the models. Checked here
are the closed forms that are available for it: the normal-gravity form
H = g0(latitude)/g_std R h/(R+h) (site_geometry.geopotential_closed_form, gated G-ANA 5 m at
0-100 km) and the fit inside geopot.cc (recorded; documented to fail above about 10 km).
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common, site_geometry

REFERENCE = common.VALIDATION / "fixtures/egm2008-geopotential-height.csv"


def read_reference(path: Path = REFERENCE) -> dict:
    """site -> (latitude [deg], geometric height [m], EGM2008 geopotential height [m])."""
    lines = [x for x in path.read_text().splitlines() if not x.startswith("#")]
    data: dict = {}
    for row in csv.DictReader(lines):
        entry = data.setdefault(row["site"], (float(row["latitude_deg"]), [], []))
        entry[1].append(float(row["height_m"]))
        entry[2].append(float(row["geopotential_height_m"]))
    return {k: (v[0], np.array(v[1]), np.array(v[2])) for k, v in data.items()}


def analyse(root):
    metrics, details = {}, {"reference": REFERENCE.name}
    for site, (latitude, height, reference) in read_reference().items():
        keep = height <= 100000.0
        height, reference = height[keep], reference[keep]
        normal = site_geometry.geopotential_closed_form(height, latitude) - reference
        fit = site_geometry.geopot_cc_fit(height, latitude) - reference
        prefix = site.lower()
        metrics[f"{prefix}_closed_form_max_abs_difference_m"] = float(
            np.max(np.abs(normal))
        )
        metrics[f"{prefix}_geopot_cc_fit_max_abs_difference_m"] = float(
            np.max(np.abs(fit))
        )
        metrics[f"{prefix}_geometric_minus_geopotential_max_m"] = float(
            np.max(height - reference)
        )
        metrics[f"{prefix}_heights"] = int(height.size)
        metrics[f"{prefix}_top_height_m"] = float(height.max())
        details[site] = {
            "latitude_deg": latitude,
            "closed_form_minus_egm2008_m": dict(
                zip(height[::10].tolist(), normal[::10].round(3).tolist(), strict=True)
            ),
        }
    return metrics, details


if __name__ == "__main__":
    common.results_main(analyse, "SITE-ATM-15: geopotential height conversion")
