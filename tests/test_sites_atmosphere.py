"""Unit tests of the site atmosphere helpers (synthetic inputs; obdeect where installed)."""

import math
import sys

import numpy as np
import pytest

from obdeect_validation import gates
from obdeect_validation.adapters import site_atmosphere as atm


def _synthetic_table():
    wavelengths = np.arange(300.0, 402.0)
    altitudes = np.array([2250.0, 2500.0, 3000.0, 4000.0, 8000.0, 20000.0, 100000.0])
    # tau increases with altitude (obdeect rejects a decrease); wavelength dependence smooth and positive
    tau = np.outer(
        1.0 + 0.01 * (wavelengths - 300.0) / 100.0,
        np.linspace(0.01, 0.5, altitudes.size),
    )
    return {
        "h2_m": 2150.0,
        "wavelength_nm": wavelengths,
        "altitude_m": altitudes,
        "tau": tau,
    }


def test_rayleigh_standard_scale_and_wavelength_power():
    tau_400 = float(atm.rayleigh_tau_standard(400.0))
    assert 0.3 < tau_400 < 0.4  # about 0.36 at 400 nm (vertical, standard pressure)
    ratio = float(atm.rayleigh_tau_standard(400.0) / atm.rayleigh_tau_standard(800.0))
    assert ratio == pytest.approx(
        16.0, rel=0.1
    )  # lambda^-4 with the small correction terms


def test_patat_pressure_scaling_moves_reference_up_at_lower_site():
    base = atm.patat_at_site(700.0, 700.0)
    assert base == pytest.approx(list(atm.PATAT_MAG_2635))  # equal pressure: no change
    lower = atm.patat_at_site(700.0, 750.0)
    assert all(value > reference for value, reference in zip(lower, atm.PATAT_MAG_2635))


def test_interpolation_matches_grid_values_and_midpoints():
    table = _synthetic_table()
    at_grid = atm.numpy_optical_depth(table, 350.0, table["altitude_m"])
    assert np.allclose(at_grid, table["tau"][50], atol=1e-12)
    # wavelength midway between rows is the mean of the two rows
    mid = atm.numpy_optical_depth(table, 350.5, 3000.0)
    row_a = atm.numpy_optical_depth(table, 350.0, 3000.0)
    row_b = atm.numpy_optical_depth(table, 351.0, 3000.0)
    assert float(mid) == pytest.approx(0.5 * (float(row_a) + float(row_b)))
    assert float(atm.numpy_optical_depth(table, 350.0, 1000.0)) == 0.0  # below H2


def test_ecsv_ragged_grid_keeps_complete_wavelengths(tmp_path):
    lines = [
        "# %ECSV 1.0",
        "# ---",
        "# datatype:",
        "# - {name: wavelength, datatype: float64}",
        "# - {name: altitude, datatype: float64}",
        "# - {name: extinction, datatype: float64}",
        "# meta: !!omap",
        "# - {context: 'H2= 2.150, H1= 2.250 2.350'}",
        "# schema: astropy-2.0",
        "wavelength altitude extinction",
    ]
    rows = [
        (300.0, 2.25, 0.5),
        (300.0, 2.35, 0.9),
        (301.0, 2.25, 0.4),
        (301.0, 2.35, 0.8),
        (302.0, 2.25, 0.3),  # incomplete row, dropped
    ]
    lines += [f"{w} {a} {e}" for w, a, e in rows]
    path = tmp_path / "t.ecsv"
    path.write_text("\n".join(lines) + "\n")
    table = atm.read_ecsv_table(path)
    assert table["dropped_incomplete_wavelengths"] == 1
    assert list(table["wavelength_nm"]) == [300.0, 301.0]
    assert table["h2_m"] == pytest.approx(2150.0)


def test_write_dat_round_trip_and_integer_check(tmp_path):
    table = _synthetic_table()
    path = atm.write_dat(table, tmp_path / "t.dat")
    text = path.read_text().splitlines()
    assert text[0].startswith("# H2= 2.150, H1=")
    assert text[1].split()[0] == "300"
    bad = {**table, "wavelength_nm": table["wavelength_nm"] + 0.5}
    with pytest.raises(ValueError):
        atm.write_dat(bad, tmp_path / "bad.dat")


def test_obdeect_table_agrees_with_numpy_interpolation(tmp_path):
    obdeect = pytest.importorskip("obdeect.propagation")
    table = _synthetic_table()
    path = atm.write_dat(table, tmp_path / "t.dat")
    obd = obdeect.TransmissionTable(str(path), 2150.0)
    heights = np.array([2300.0, 3000.0, 5000.0, 12000.0, 60000.0])
    for wl in (310, 350, 399):
        got = np.asarray(
            obd.optical_depth(np.full(heights.size, wl, dtype=float), heights)
        )
        ref = atm.numpy_optical_depth(table, wl, heights)
        assert np.max(np.abs(got - ref)) < 1e-6


def test_response_difference_pass_and_fail():
    rng = np.random.default_rng(3)
    n = 40000
    base = rng.normal(1.0, 0.02, n)
    # identical responses: difference zero
    same = atm.response_difference(base + 0.05, base, base + 0.05, base)
    assert same["verdict"] == "PASS"
    assert same["difference"] == pytest.approx(0.0, abs=1e-12)
    # obdeect response off by 1 %: outside the 0.002 margin with small se
    off = atm.response_difference(base + 0.05 + 0.01, base, base + 0.05, base)
    assert off["verdict"] == "FAIL"
    assert off["difference"] == pytest.approx(0.01, abs=1e-9)


def test_gates_equivalence_margin_used_by_helper():
    verdict = gates.equivalence(0.0005, 0.0001, atm.RESPONSE_MARGIN_ABS)
    assert verdict["verdict"] == "PASS"


def test_run_variant_pair_runs_both_commands(tmp_path):
    code = "import pathlib,sys; pathlib.Path('out.txt').write_text(sys.argv[1])"
    dirs = atm.run_variant_pair(
        [sys.executable, "-c", code, "A"], [sys.executable, "-c", code, "B"], tmp_path
    )
    assert (dirs[0] / "out.txt").read_text() == "A"
    assert (dirs[1] / "out.txt").read_text() == "B"


def test_aerosol_pair_power_law_and_volcanic_offset(tmp_path):
    table = _synthetic_table()
    path_a, path_b, settings = atm.make_aerosol_pair(
        table, tmp_path, delta_v_mag=0.065, aerosol_tau_550=0.02
    )
    tau_550 = 0.02 + atm.volcanic_tau_550_from_mag(0.065)
    expected_added = tau_550 * (np.array([400.0]) / 550.0) ** -1.39
    assert settings["added_tau_max"] >= float(expected_added[0]) * 0.99
    assert math.isclose(
        atm.volcanic_tau_550_from_mag(0.065) * 2.5 / math.log(10), 0.065, rel_tol=1e-12
    )
    assert path_a.exists() and path_b.exists()
    assert np.allclose(atm.aerosol_optical_depth(np.array([550.0]), 1.0), [1.0])


def test_layer_pair_adds_gray_tau_above_height(tmp_path):
    obdeect = pytest.importorskip("obdeect.propagation")
    table = _synthetic_table()
    path_a, path_b, settings = atm.make_layer_pair(
        table, tmp_path, height_m=5000.0, tau=0.3
    )
    assert settings["layer_tau"] == 0.3
    a = obdeect.TransmissionTable(str(path_a), 2150.0)
    b = obdeect.TransmissionTable(str(path_b), 2150.0)
    heights = np.array([4000.0, 8000.0, 20000.0])  # grid levels of the synthetic table
    wl = np.full(heights.size, 350.0)  # inside the table rows (300-401 nm)
    diff = np.asarray(b.optical_depth(wl, heights)) - np.asarray(
        a.optical_depth(wl, heights)
    )
    assert diff[0] == pytest.approx(0.0, abs=1e-6)
    assert diff[1:] == pytest.approx([0.3, 0.3], abs=1e-6)
