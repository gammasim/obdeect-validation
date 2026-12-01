"""The pilot compares arrivals at the telescope-centre plane."""

import numpy as np
from obdeect.stream import Writer

from obdeect_validation.adapters.corsika_reference_summary import _summarize


def _write(path, *, sphere, metadata=None):
    with Writer(str(path), "test") as stream:
        stream.write(
            "run",
            {
                "observation_level_m": 2156.0,
                "n_telescopes": 1,
                "telescope_x_m": [50.0],
                "telescope_y_m": [0.0],
                "telescope_z_m": [35.0],
                "telescope_r_m": [35.0],
                "wavelength_min_nm": 300.0,
                "wavelength_max_nm": 600.0,
                "refraction_applied": 1,
                "curvature_applied": 0,
                "ground_representation": "sphere" if sphere else "plane",
            },
        )
        stream.write("event", {"event_number": 1, **(metadata or {})})
        stream.write("telescope", {"telescope_id": 1, "frame": 1})
        values = {
            "x": [0.0],
            "y": [0.0],
            "cx": [0.0],
            "cy": [0.0],
            "cz": [-1.0],
            "t": [10.0 - 35.0 / 0.299792458 if sphere else 10.0],
            "w": [2.0],
            "wavelength": [400.0],
            "zem": [8000.0],
        }
        if sphere:
            values["z"] = [35.0]
        stream.write_photons(
            1,
            1,
            0,
            {key: np.array(value, dtype=np.float32) for key, value in values.items()},
        )
        stream.write("telescope_end", {"telescope_id": 1})
        stream.write("event_end", {})
        stream.write("run_end", {})


def test_plane_and_sphere_use_common_clock(tmp_path):
    reference = tmp_path / "reference.pst"
    candidate = tmp_path / "candidate.pst"
    metadata = {
        "energy_gev": 1000.0,
        "primary_id": 1,
        "zenith_rad": 0.3,
        "azimuth_rad": 0.0,
    }
    _write(reference, sphere=False, metadata=metadata)
    _write(candidate, sphere=True, metadata=metadata)
    summary = _summarize(reference, candidate)
    assert summary["all_geometry_matches"]
    assert summary["all_event_header_matches"]
    (row,) = summary["per_event_telescope"]
    assert row["density_relative_difference"] == 0.0
    assert abs(row["arrival_difference_ns"]) < 5e-6


def test_missing_event_headers_do_not_match(tmp_path):
    reference = tmp_path / "reference.pst"
    candidate = tmp_path / "candidate.pst"
    _write(reference, sphere=False)
    _write(candidate, sphere=True)
    summary = _summarize(reference, candidate)
    assert not summary["all_event_header_matches"]
