"""Unit tests of the NSB helpers (synthetic inputs)."""

import numpy as np
import pytest

from obdeect_validation.adapters import site_nsb as nsb


def test_autoscale_is_one_at_zenith_zero():
    assert float(nsb.autoscale_formula(0.0, 0.84, 0.29)) == pytest.approx(
        1.0, abs=1e-12
    )


def test_autoscale_matches_obdeect_reference_value_at_20_degrees():
    value = float(nsb.autoscale_formula(np.deg2rad(20.0), 0.84, 0.29))
    assert value == pytest.approx(1.033, abs=5e-4)  # obdeect camera test value


def test_autoscale_formula_definition():
    z = np.deg2rad(40.0)
    s = np.sin(z)
    x = (1.0 - 0.96 * s * s) ** -0.5
    expected = ((1 - 0.84) + 0.84 * x) * np.exp(-0.29 * (x - 1))
    assert float(nsb.autoscale_formula(z, 0.84, 0.29)) == pytest.approx(
        expected, rel=1e-12
    )


def test_band_integral_of_flat_spectrum():
    wl = np.array([200.0, 1000.0])
    rate = np.array([1.0, 1.0])  # 1e9 / (nm s sr m2)
    value = nsb.band_integral_photon_rate(wl, rate, band=(300.0, 600.0))
    assert value == pytest.approx(300.0 * 1e9, rel=1e-9)


def test_read_spectrum_parses_two_columns(tmp_path):
    path = tmp_path / "s.ecsv"
    path.write_text(
        "# %ECSV 1.0\n# comment\nwavelength differential_photon_rate spectral_flux_density\n"
        "300.0 0.5 0.1\n400.0 1.5 0.2\n"
    )
    wl, rate = nsb.read_spectrum(path)
    assert list(wl) == [300.0, 400.0]
    assert list(rate) == [0.5, 1.5]
