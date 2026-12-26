"""Unit tests of the pure functions of the site, NSB and atmosphere adapters."""

from pathlib import Path

import numpy as np
import pytest

from obdeect_validation.adapters import (
    site_azimuth,
    site_geomag,
    site_geopotential,
    site_nsb_preset,
    site_nsb_rate,
    site_nsb_spectrum,
    site_season,
)


def test_trigger_bias_and_no_trigger():
    bias, error, reference = site_azimuth.trigger_bias(
        {"both": 98, "reference_only": 2, "candidate_only": 1}
    )
    assert (reference, bias) == (100, pytest.approx(-0.01))
    assert error == pytest.approx(np.sqrt(3) / 100)
    with pytest.raises(ValueError, match="no trigger area"):
        site_azimuth.trigger_bias({"both": 0, "reference_only": 0, "candidate_only": 1})


def test_best_epoch_interpolates_between_years():
    rows = [
        {"epoch": 2020.0, "H_uT": 30.0, "V_uT": 23.0, "D_deg": -5.0},
        {"epoch": 2021.0, "H_uT": 31.0, "V_uT": 23.0, "D_deg": -4.0},
    ]
    found = site_geomag.best_epoch(rows, 30.25, 23.0)
    assert found["epoch"] == pytest.approx(2020.25)
    assert found["D_deg"] == pytest.approx(-4.75)
    assert found["distance_uT"] == pytest.approx(0.0, abs=1e-9)


def test_geopotential_reference_covers_both_sites():
    reference = site_geopotential.read_reference(
        Path(__file__).parents[1] / "fixtures" / site_geopotential.REFERENCE.name
    )
    assert set(reference) == {"North", "South"}
    for _, height, geopotential in reference.values():
        assert height.max() >= 100000.0
        assert np.all(geopotential <= height)


def test_mean_variance_and_rate_ratio():
    rng = np.random.default_rng(1)

    def data(sigma_native, sigma_sim):
        out = {"samples": 8}
        for side, sigma in (("native", sigma_native), ("sim", sigma_sim)):
            samples = rng.normal(0.0, sigma, (200, 20, 8))
            out[f"{side}_sum"] = samples.sum(axis=2)
            out[f"{side}_sumsq"] = (samples**2).sum(axis=2)
        return out

    value, error = site_nsb_rate.rate_ratio(data(3.0, 3.0), data(1.0, 1.0))
    assert abs(value) < 5 * error
    assert error < 0.02


def test_one_dimensional_average_and_nsb_file(tmp_path):
    table = tmp_path / "two-d.dat"
    table.write_text("#@RPOL@[ANGLE=] 2\nANGLE= 0 10\n400 0.2 0.4\n")
    weights = tmp_path / "w.ecsv"
    weights.write_text(
        "# %ECSV 1.0\n# ---\n# datatype:\n# - {name: incidence_angle, datatype: float64}\n"
        "# - {name: fraction, datatype: float64}\nincidence_angle fraction\n0.0 1.0\n10.0 3.0\n"
    )
    out = site_nsb_spectrum.one_dimensional(table, weights, tmp_path / "one.dat")
    assert out.read_text().split() == ["400", "0.35"]
    plain = tmp_path / "plain.dat"
    plain.write_text("400 0.5\n")
    assert site_nsb_spectrum.one_dimensional(plain, None, out) == plain


def test_sky_spectrum_rate(tmp_path):
    ecsv = tmp_path / "s.ecsv"
    ecsv.write_text(
        "# %ECSV 1.0\n# ---\n# datatype:\n# - {name: wavelength, datatype: float64}\n"
        "# - {name: flux, datatype: float64}\nwavelength flux\n300.0 2.0\n400.0 2.0\n"
    )
    rate = site_nsb_preset.sky_spectrum(ecsv, tmp_path / "out.dat")
    assert rate == pytest.approx(2.0 * 101 * 1e-4, rel=0.02)


def test_season_response_clusters_by_shower():
    keys = [(100 * s + r, 0) for s in range(1, 6) for r in range(2)]
    winter = {k: 100.0 + k[0] for k in keys}
    summer = {k: 1.02 * v for k, v in winter.items()}
    value, error, showers = site_season.season_response(summer, winter, summer, winter)
    assert (value, showers) == (pytest.approx(0.0, abs=1e-12), 5)
    assert error == pytest.approx(0.0, abs=1e-12)


def test_rayleigh_table_is_monotonic(tmp_path):
    altitude = np.array([0.0, 10000.0, 100000.0])
    pressure = np.array([1000.0, 260.0, 0.0])
    grid = {
        "h2_m": 2000.0,
        "altitude_m": np.array([3000.0, 10000.0, 50000.0]),
        "wavelength_nm": np.array([300.0]),
        "tau": np.zeros((1, 3)),
    }
    table = site_season.rayleigh_table(grid, altitude, pressure)
    assert table["tau"].shape == (800, 3)
    assert np.all(np.diff(table["tau"], axis=1) > 0)
    assert np.all(np.diff(table["tau"], axis=0) < 0)
