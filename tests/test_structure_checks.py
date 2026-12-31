"""MST structure checks and the HG/LG and scan-area helpers (synthetic data)."""

import numpy as np
import pytest

from obdeect_validation.adapters import camera_event_data as ced
from obdeect_validation.adapters import optics_scan as scan
from obdeect_validation.adapters import simtools_validate_optics as sv
from obdeect_validation.adapters import structure_checks as sc

ROWS = [
    {
        "id": "mast",
        "shape": "cylinder",
        "diameter": 0.2,
        "x1": 1.0,
        "y1": 0.0,
        "z1": 0.0,
        "x2": 1.0,
        "y2": 0.0,
        "z2": 10.0,
    },
    {
        "id": "plate",
        "shape": "convex_polyhedron",
        "diameter": float("nan"),
        "x1": 0.0,
        "y1": 0.0,
        "z1": 1.0,
        "x2": 1.0,
        "y2": 0.0,
        "z2": 1.0,
    },
]


def test_structure_differences_exact_and_shifted():
    obstacles = {
        "mast": {
            "shape": "cylinder",
            "diameter_m": 0.2,
            "start_m": [1.0, 0.0, -0.5],
            "end_m": [1.0, 0.0, 9.5],
        },
        "plate": {
            "shape": "polyhedron",
            "vertices_m": [[0.0, 0.0, 0.5], [1.0, 0.0, 0.5]],
        },
    }
    assert sc.structure_differences(ROWS, obstacles, 0.5) == {
        "unmatched": [],
        "max_error_m": 0.0,
    }
    assert sc.structure_differences(ROWS, obstacles, 0.0)["max_error_m"] == 0.5
    del obstacles["plate"]
    assert sc.structure_differences(ROWS, obstacles, 0.5)["unmatched"] == ["plate"]


def test_rod_lines_are_cylinders_in_cm():
    assert sc.rod_lines(ROWS) == ("100.000,0.000,0.000 100.000,0.000,1000.000 20.000\n")


def test_facet_list_drops_outermost_and_adds_outer_sites():
    dx, dy = sc.LATTICE_CM
    xy = np.array(
        [
            (i * dx, j * dy)
            for i in range(-6, 7)
            for j in range(-4, 5)
            if (i + j) % 2 == 0
        ]
    )
    radius = np.hypot(*xy.T)
    keep, add = sc.facet_list(xy, len(xy) - 2)
    assert not add and len(keep) == len(xy) - 2
    assert radius[keep].max() <= radius.max()
    keep, add = sc.facet_list(xy, len(xy) + 4)
    assert len(keep) == len(xy) and len(add) == 4
    assert min(np.hypot(*p) for p in add) > 0.8 * radius.max()
    assert not {(round(x), round(y)) for x, y in add} & {
        (round(x), round(y)) for x, y in xy
    }


def test_parse_imaging_list(tmp_path):
    path = tmp_path / "photons.lis"
    path.write_text(
        "# Telescope 1 with 100 photons from 1 star(s) falling on an area of 250.00 m^2\n"
        "\n1 2 3.0 4.0 0 0 0 5.5 0\n"
    )
    out = sc.parse_imaging_list(path)
    assert (out["thrown"], out["area_m2"]) == (100, 250.0)
    assert (out["x"][0], out["y"][0], out["t"][0]) == (3.0, 4.0, 5.5)


def test_hg_lg_ratio_identical_tools_and_scaled_low_gain():
    levels = [30.0]
    data = {}
    pe = np.array([[30.0, 500.0], [40.0, 30.0], [35.0, 25.0]])
    for tool in ("native", "sim"):
        data[f"lin30|pe_{tool}"] = pe
        data[f"lin30|q_{tool}"] = 20.0 * pe
        data[f"lin30|lg_{tool}"] = 2.0 * pe
        data[f"lin30|hg_clipped_{tool}"] = np.zeros(pe.shape, dtype=bool)
    data = {k.replace("|", ced.SEP): v for k, v in data.items()}
    out = ced.hg_lg_ratio_metrics(data, levels)
    assert out["hg_lg_ratio_native"] == pytest.approx(10.0)
    assert out["hg_lg_ratio_rel_diff"] == pytest.approx(0.0)
    data[f"lin30{ced.SEP}lg_native"] = 4.0 * pe
    assert ced.hg_lg_ratio_metrics(data, levels)["hg_lg_ratio_rel_diff"] == (
        pytest.approx(-0.5)
    )


def test_area_summary_change_inside_the_angle():
    table = {
        "off_x": [0.0, 1.0, 3.0],
        "off_y": [0.0, 0.0, 0.0],
        "eff_area": [10.0, 9.5, 5.0],
    }
    assert scan.area_summary([table, table], 2.5) == {
        "area_on_axis_m2": 10.0,
        "area_offaxis_change_m2": 0.5,
    }


def test_on_scratch_can_be_switched_off(tmp_path, monkeypatch):
    """The command line of a setup run names its directory: it must stay after the run."""
    monkeypatch.setenv("SCRATCH_DIR", str(tmp_path))
    run = sv._on_scratch(lambda application, options, backend, output: output)
    output = tmp_path / "setup"
    assert run("app", {}, "sim_telarray", output) != output
    assert run("app", {}, "sim_telarray", output, use_scratch=False) == output
