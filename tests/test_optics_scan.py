"""Optics scan adapter: uncertainties, worst-case rule, requirement observables (synthetic data)."""

import math

import astropy.units as u
import numpy as np
import pytest
from astropy.table import QTable

from obdeect_validation.adapters import optics_scan as scan
from obdeect_validation.adapters import simtools_validate_optics as sv


def _table(offsets, psf_cm, eff_area, eff_flen, psf_deg=None):
    """Synthetic backend table in the layout of simtools_validate_optics._table (+ psf_deg)."""
    n = len(offsets)
    return {
        "off_x": [x for x, _ in offsets],
        "off_y": [y for _, y in offsets],
        "psf_cm": list(psf_cm),
        "eff_area": list(eff_area),
        "eff_flen": list(eff_flen),
        "eff_flen_err": [None] * n,
        "psf_deg": list(psf_deg)
        if psf_deg is not None
        else [c / 2000.0 for c in psf_cm],
    }


OFFSETS = [(0.0, 0.0), (1.0, 0.0), (0.0, 2.0)]


def _sim():
    return _table(
        OFFSETS,
        [1.0, 2.0, 4.0],
        [100.0, 90.0, 80.0],
        [None, 1600.0, 1600.0],
        psf_deg=[0.05, 0.1, 0.2],
    )


# ---- offset grid and scan range -------------------------------------------------------------


def test_offset_grid_cardinal_and_diagonal_counts():
    cardinal = scan.offset_grid(1.0, 0.25)
    assert len(cardinal) == 1 + 4 * 4
    assert (0.0, 0.0) in cardinal
    assert (0.25, 0.0) in cardinal and (-0.25, 0.0) in cardinal
    assert (0.0, -1.0) in cardinal
    diag = scan.offset_grid(1.0, 0.25, diagonals=True)
    assert len(diag) == 1 + 8 * 4
    side = 1.0 / math.sqrt(2.0)
    assert any(math.isclose(x, side) and math.isclose(y, side) for x, y in diag)
    # a diagonal offset of angle a has off-axis angle a
    assert any(math.isclose(math.hypot(x, y), 1.0) for x, y in diag if x > 0 and y > 0)


def test_offset_grid_rejects_bad_step():
    with pytest.raises(scan.AdapterError):
        scan.offset_grid(1.0, 0.0)


@pytest.mark.parametrize(
    ("diameter", "expected"),
    # FoV edge + 0.5 deg, rounded up to the 0.25 deg step (7.501 -> 4.2505 -> 4.5)
    [(4.327, 2.75), (7.703, 4.5), (7.501, 4.5), (8.842, 5.0)],
)
def test_scan_max_offset_is_fov_edge_plus_half_degree(diameter, expected):
    assert scan.scan_max_offset(diameter) == pytest.approx(expected)


# ---- relative differences and uncertainties -----------------------------------------------


def test_relative_difference_and_undefined_values():
    assert scan.relative_difference(1.1, 1.0) == pytest.approx(0.1)
    assert scan.relative_difference(None, 1.0) is None
    assert scan.relative_difference(float("nan"), 1.0) is None
    with pytest.raises(scan.AdapterError):
        scan.relative_difference(1.0, 0.0)


def test_seed_statistics_mean_and_standard_error():
    # K = 4 seeds, values 0.01, 0.03, 0.02, 0.04 for one offset
    values = [[0.01], [0.03], [0.02], [0.04]]
    (entry,) = scan.seed_statistics(values)
    assert entry["mean"] == pytest.approx(0.025)
    std = np.std([0.01, 0.03, 0.02, 0.04], ddof=1)
    assert entry["se"] == pytest.approx(std / 2.0)
    assert entry["k"] == 4


def test_seed_statistics_single_seed_has_no_se_and_skips_undefined():
    (entry,) = scan.seed_statistics([[0.01], [None]])
    assert entry["mean"] == pytest.approx(0.01)
    assert entry["se"] is None
    assert scan.seed_statistics([[None]]) == [None]


def test_worst_offset_uses_largest_value_over_margin():
    offsets = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]
    stats = [
        {"mean": 0.030, "se": 0.001, "k": 5},  # ratio 0.030 / 0.04 = 0.75 (margin 0.04)
        {"mean": -0.025, "se": 0.002, "k": 5},  # ratio 0.025 / 0.04 = 0.625
        {"mean": 0.035, "se": 0.004, "k": 5},  # ratio 0.875 -> worst
    ]
    worst = scan.worst_offset(stats, offsets, 0.04)
    assert worst["value"] == pytest.approx(0.035)
    assert worst["se"] == pytest.approx(0.004)
    assert worst["angle_deg"] == pytest.approx(2.0)
    assert worst["n_offsets"] == 3


def test_worst_offset_signed_value_kept_for_negative_worst():
    offsets = [(0.0, 0.0), (1.0, 0.0)]
    stats = [None, {"mean": -0.5, "se": 0.1, "k": 3}]
    worst = scan.worst_offset(stats, offsets, 0.2)
    assert worst["value"] == pytest.approx(-0.5)
    assert worst["n_offsets"] == 1


def test_worst_offset_none_when_nothing_defined():
    assert scan.worst_offset([None], [(0.0, 0.0)], 0.01) is None


def test_per_seed_deltas_area_psf_and_centroid():
    sim = _sim()
    obd = _table(
        OFFSETS,
        [1.02, 2.0, 4.0],
        [99.5, 90.0, 80.8],
        [None, 1600.8, 1600.0],
        psf_deg=[0.05, 0.1, 0.2],
    )
    deltas = scan.per_seed_deltas(sim, obd, reference_flen_cm=1600.0)
    assert deltas["psf_d80"][0] == pytest.approx(0.02)
    assert deltas["psf_r80"][0] == pytest.approx(0.02)  # R80 = D80 / 2 in both backends
    assert deltas["eff_area"][0] == pytest.approx(-0.005)
    assert deltas["eff_area"][2] == pytest.approx(0.01)
    assert deltas["eff_flen"][0] is None  # zero offset has no focal length
    assert deltas["eff_flen"][1] == pytest.approx(0.0005)
    assert deltas["centroid_shift_deg"][0] is None
    # centroid shift: angle atan(f tan(theta)/f_ref); f_obd = 1600.8 at 1 deg, f_ref = 1600
    expected = scan.centroid_angle_deg(1600.8, 1.0, 1600.0) - scan.centroid_angle_deg(
        1600.0, 1.0, 1600.0
    )
    assert deltas["centroid_shift_deg"][1] == pytest.approx(expected)
    assert expected > 0


def test_centroid_angle_equals_offset_when_focal_length_matches():
    assert scan.centroid_angle_deg(1600.0, 2.0, 1600.0) == pytest.approx(2.0)


def test_injection_scales_candidate_only():
    table = _sim()
    out = scan.apply_injection(table, inject_scale=0.98, inject_psf_scale=1.1)
    assert out["eff_area"][1] == pytest.approx(90.0 * 0.98)
    assert out["psf_cm"][2] == pytest.approx(4.0 * 1.1)
    assert out["psf_deg"][2] == pytest.approx(0.2 * 1.1)
    assert table["eff_area"][1] == 90.0  # input unchanged
    assert scan.apply_injection(table, 1.0, 1.0)["eff_area"] == table["eff_area"]


def test_null_reference_gives_zero_difference_for_identical_tables():
    sim = _sim()
    deltas = scan.per_seed_deltas(sim, _sim(), 1600.0)
    for key in ("psf_d80", "eff_area", "centroid_shift_deg"):
        assert all(v in (None, 0.0) or abs(v) < 1e-15 for v in deltas[key])


# ---- requirement observables -----------------------------------------------------------------


def test_requirement_values_theta80_region_and_area_fov():
    offsets = [(0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (1.5, 0.0), (3.0, 0.0)]
    table = _table(
        offsets,
        psf_cm=[1, 1, 1, 1, 1],
        eff_area=[90.0, 89.0, 88.0, 87.0, 10.0],
        eff_flen=[None, 1600.0, 1600.0, 1600.0, 1600.0],
        psf_deg=[0.05, 0.10, 0.12, 0.20, 0.99],
    )
    # FoV radius 2.0 deg: region radius 0.4 * 4.0 = 1.6 deg -> offsets up to 1.5 deg
    out = scan.requirement_values(table, fov_radius_deg=2.0)
    assert out["theta80_deg"] == pytest.approx(0.20)
    assert out["area_min_fov_m2"] == pytest.approx(
        87.0
    )  # offset at 3.0 deg is outside the FoV
    assert out["flen_mean_cm"] == pytest.approx(1600.0)


def test_requirement_deltas_per_seed_relative_to_sim():
    sim = [{"theta80_deg": 0.10, "area_min_fov_m2": 90.0, "flen_mean_cm": 1.0}]
    obd = [{"theta80_deg": 0.11, "area_min_fov_m2": 89.1, "flen_mean_cm": 1.0}]
    out = scan.requirement_deltas(sim, obd)
    assert out["theta80"][0] == pytest.approx(0.1)
    assert out["area_min_fov"][0] == pytest.approx(-0.01)


def test_se_of_scalar_per_seed_values():
    assert scan._se_of([1.0, 3.0, 2.0, 4.0]) == pytest.approx(
        np.std([1, 3, 2, 4], ddof=1) / 2
    )
    assert scan._se_of([1.0]) is None
    assert scan._se_of([1.0, None, 3.0]) == pytest.approx(
        np.std([1, 3], ddof=1) / math.sqrt(2)
    )


def test_interpolate_axis_along_positive_x():
    table = _table(
        [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (0.0, 1.0)],
        psf_cm=[1, 1, 1, 1],
        eff_area=[90.0, 80.0, 70.0, 5.0],
        eff_flen=[None, 1.0, 1.0, 1.0],
        psf_deg=[0.1, 0.2, 0.3, 0.4],
    )
    assert scan.interpolate_axis(table, "eff_area", 1.5) == pytest.approx(75.0)
    with pytest.raises(scan.AdapterError):
        scan.interpolate_axis(table, "eff_area", 3.0)


def test_family_and_fov_inputs():
    assert scan.family_of("LSTN-01") == "LST"
    assert scan.family_of("MSTS-02") == "MST"
    assert scan.family_of("SSTS-01") == "SST"
    with pytest.raises(scan.AdapterError):
        scan.family_of("SCTS-01")


# ---- full analysis on synthetic per-seed tables ------------------------------------------------


def _synthetic_seeds(bias, seeds=4):
    """Per-seed tables: sim fixed, candidate = sim * (1 + bias) with a small seed-dependent spread."""
    offsets = sorted(scan.offset_grid(1.0, 0.5))
    sims, cands = [], []
    rng = np.random.default_rng(1)
    for _ in range(seeds):
        n = len(offsets)
        base_psf = [0.05 + 0.02 * math.hypot(x, y) for x, y in offsets]
        base_area = [95.0 - 2.0 * math.hypot(x, y) for x, y in offsets]
        base_flen = [None if math.hypot(x, y) == 0 else 1644.5 for x, y in offsets]
        jitter = rng.normal(0.0, 0.001, n)
        sim = _table(
            offsets,
            [1000 * p for p in base_psf],
            base_area,
            base_flen,
            psf_deg=base_psf,
        )
        cand = _table(
            offsets,
            [1000 * p * (1 + bias + j) for p, j in zip(base_psf, jitter, strict=True)],
            [a * (1 + bias + j) for a, j in zip(base_area, jitter, strict=True)],
            [
                None if f is None else f * (1 + bias + j)
                for f, j in zip(base_flen, jitter, strict=True)
            ],
            psf_deg=[p * (1 + bias + j) for p, j in zip(base_psf, jitter, strict=True)],
        )
        sims.append(sim)
        cands.append(cand)
    return offsets, sims, cands


def test_analyse_recovers_bias_and_reports_se():
    offsets, sims, cands = _synthetic_seeds(bias=0.01)
    metrics, details = scan._analyse(
        sims,
        cands,
        offsets=offsets,
        family="MST",
        fov_radius=3.85,
        reference_flen=1644.51,
        params={"seeds": len(sims)},
    )
    assert metrics["psf_d80_rel_worst"] == pytest.approx(0.01, abs=0.005)
    assert (
        metrics["psf_d80_rel_worst_se"] is not None
        and metrics["psf_d80_rel_worst_se"] > 0
    )
    assert metrics["eff_area_rel_worst"] == pytest.approx(0.01, abs=0.005)
    assert metrics["eff_flen_rel_worst"] == pytest.approx(0.01, abs=0.005)
    assert metrics["psf_r80_rel_worst"] == pytest.approx(metrics["psf_d80_rel_worst"])
    assert metrics["centroid_shift_deg_worst"] is not None
    assert metrics["area_req_met_sim"] == 1
    assert metrics["theta80_req_met_sim"] == 1
    assert metrics["seeds"] == 4
    assert set(details["worst"]) >= {
        "psf_d80",
        "eff_area",
        "eff_flen",
        "centroid_shift_deg",
    }
    assert (
        details["rows"][0]["psf_d80_se"] is not None
        or details["rows"][0]["psf_d80_mean"] is None
    )


def test_analyse_null_candidate_identical_gives_zero_worst():
    offsets, sims, cands = _synthetic_seeds(bias=0.0)
    metrics, _ = scan._analyse(
        sims,
        cands,
        offsets=offsets,
        family="LST",
        fov_radius=2.16,
        reference_flen=2923.7,
        params={"seeds": len(sims)},
    )
    assert abs(metrics["eff_area_rel_worst"]) < 0.01
    assert metrics["eff_area_rel_worst_se"] is not None


def test_analyse_injection_detected_by_margin():
    offsets, sims, cands = _synthetic_seeds(bias=0.0)
    injected = [scan.apply_injection(c, 0.98, 1.0) for c in cands]
    metrics, _ = scan._analyse(
        sims,
        injected,
        offsets=offsets,
        family="MST",
        fov_radius=3.85,
        reference_flen=1644.51,
        params={"seeds": len(sims)},
    )
    assert metrics["eff_area_rel_worst"] == pytest.approx(-0.02, abs=0.002)
    assert abs(metrics["eff_area_rel_worst"]) / 0.005 > 1


def test_execute_with_fake_runner_writes_seed_outputs(tmp_path):
    """End to end through execute with a runner that writes simtools-like ECSV output."""
    calls = []

    def fake_runner(application, options, backend, directory):
        calls.append((backend, options["simulation_seed"][1]))
        offsets = [
            (x, y)
            for x, y in scan.offset_grid(options["max_offset"], options["offset_step"])
        ]
        factor = 1.02 if backend == "obdeect" else 1.0
        results = directory / "results"
        results.mkdir(parents=True, exist_ok=True)
        table = QTable(
            {
                "off_x": [x for x, _ in offsets] * u.deg,
                "off_y": [y for _, y in offsets] * u.deg,
                "psf_cm": [0.5 * factor * (1 + math.hypot(x, y)) for x, y in offsets]
                * u.cm,
                "psf_deg": [0.02 * factor * (1 + math.hypot(x, y)) for x, y in offsets]
                * u.deg,
                "eff_area": [100.0 - 3 * math.hypot(x, y) for x, y in offsets] * u.m**2,
                "eff_flen": [
                    1644.51 * factor if math.hypot(x, y) > 0 else float("nan")
                    for x, y in offsets
                ]
                * u.cm,
                "eff_flen_err": [
                    0.1 if math.hypot(x, y) > 0 else float("nan") for x, y in offsets
                ]
                * u.cm,
                "centroid_x_err": [0.0] * len(offsets) * u.cm,
                "centroid_y_err": [0.0] * len(offsets) * u.cm,
            }
        )
        table.write(results / "ray_tracing.ecsv", format="ascii.ecsv", overwrite=True)
        return 0

    metrics, _details = scan.execute(
        telescope="MSTN-02",
        site="North",
        fov_diameter_deg=7.703,
        output=tmp_path / "work",
        source_distance_km=10.0,
        seeds=2,
        step_deg=0.5,
        max_offset_deg=1.0,
        runner=fake_runner,
    )
    assert len(calls) == 4  # 2 seeds x (sim_telarray, obdeect)
    assert {b for b, _ in calls} == {"sim_telarray", "obdeect"}
    assert metrics["psf_d80_rel_worst"] == pytest.approx(0.02, abs=1e-6)
    assert metrics["eff_area_rel_worst"] == pytest.approx(0.0, abs=1e-9)
    assert metrics["eff_flen_rel_worst"] == pytest.approx(0.02, abs=1e-6)
    assert metrics["psf_d80_rel_worst_se"] == pytest.approx(0.0, abs=1e-9)
    assert (tmp_path / "work" / "offsets.ecsv").exists()


def test_execute_requires_two_seeds(tmp_path):
    with pytest.raises(scan.AdapterError):
        scan.execute(
            telescope="LSTN-01",
            site="North",
            fov_diameter_deg=4.327,
            output=tmp_path,
            seeds=1,
            runner=lambda *a: 0,
        )


def test_null_variant_changes_only_simulation_seed(tmp_path):
    seen = []

    def runner(application, options, backend, directory):
        seen.append((backend, tuple(options["simulation_seed"]), str(directory)))
        if "sim_telarray-null" in str(directory):
            raise RuntimeError("stop after the null candidate options")
        return 0

    with pytest.raises(RuntimeError):
        scan.execute(
            telescope="LSTN-01",
            site="North",
            fov_diameter_deg=4.327,
            output=tmp_path,
            seeds=2,
            null_reference=True,
            runner=runner,
        )
    (first, second) = seen[0], seen[1]
    assert first[0] == second[0] == "sim_telarray"
    assert first[1][0] == second[1][0] == scan.INSTRUMENT_SEED_BASE
    assert second[1][1] == first[1][1] + scan.NULL_SIMULATION_SHIFT
    assert "sim_telarray-null" in second[2]


def test_simtools_reuse_is_by_import():
    assert sv.run_simtools is scan.sv.run_simtools
