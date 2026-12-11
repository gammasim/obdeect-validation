"""LST-SHW-04 saturation metrics and the SST-DBG-03 book-keeping (showers): synthetic arrays."""

import numpy as np
import pytest

from obdeect_validation.adapters import chain_optics as co
from obdeect_validation.adapters import shower_chain_params as scp


def camera_event(high_peak, low_level, n_pixels=4, n_samples=50):
    """(2, pixels, samples) adc: pedestal 100 (high) and 50 (low); peaks per pixel."""
    high = np.full((n_pixels, n_samples), 100.0)
    low = np.full((n_pixels, n_samples), 50.0)
    for i, peak in enumerate(high_peak):
        high[i, 10] = peak
    low[:, 10:20] += low_level
    return np.stack([high, low])


def test_saturation_rows_counts_pixels_switching_to_low_gain():
    adc = camera_event([300.0, 4300.0, 4400.0, 200.0], 20.0)
    rows = scp.saturation_rows(adc, fadc_max=4249.0)
    assert rows["n_pixels"] == 4
    assert rows["n_low"] == 2
    assert rows["n_saturated_charge"] == 2
    # low-gain charge: 10 samples at +20 above the 7-sample pedestal, per saturated pixel
    assert rows["charge_saturated"] == pytest.approx(2 * 10 * 20.0)


def test_saturation_rows_none_without_low_gain():
    assert scp.saturation_rows(np.ones((4, 50)), 4249.0) is None
    assert scp.saturation_rows(np.ones((1, 4, 50)), 4249.0) is None


def test_saturation_metrics_fraction_and_charge_between_two_tools():
    keys = ["1", "2"]
    reference = {
        k: {
            "telescope_events": {
                1: {"adc_samples": camera_event([4300.0, 300.0, 300.0, 300.0], 20.0)}
            }
        }
        for k in keys
    }
    candidate = {
        k: {
            "telescope_events": {
                1: {"adc_samples": camera_event([4300.0, 4300.0, 300.0, 300.0], 22.0)}
            }
        }
        for k in keys
    }
    metrics, details = scp.saturation_metrics(reference, candidate, keys, 4249.0)
    assert details["status"] == "computed"
    assert metrics["lg_fraction_diff"] == pytest.approx(0.25)
    assert metrics["lg_fraction_n"] == 2
    # per saturated pixel charge: 10 * 22 (candidate) vs 10 * 20 (reference)
    assert metrics["saturated_charge_rel"] == pytest.approx(0.1)


def test_saturation_metrics_empty_without_low_gain_output():
    keys = ["1"]
    single = {"telescope_events": {1: {"adc_samples": np.ones((4, 50))}}}
    metrics, details = scp.saturation_metrics(
        {"1": single}, {"1": single}, keys, 4249.0
    )
    assert metrics == {}
    assert "no low-gain" in details["status"]


def test_bookkeeping_reports_factor_locations():
    cfg = "telescope_transmission = 0.969\nmirror_degraded_reflection = 0.0\nmirror_class = 2\n"
    factors = {
        "telescope_transmission": {
            "value": "0.969",
            "reference": "r",
            "candidate": "c",
        },
        "mirror_degraded_reflection": {"value": "0.0", "candidate": "c2"},
        "mirror_class": "2",
    }
    report = scp.bookkeeping(cfg, factors)
    assert report["telescope_transmission"]["value"] == "0.969"
    assert report["bypass_optics"] == 2
    assert "applied once" in report["telescope_transmission"]["question"]
    assert co.cfg_value(cfg, "mirror_class") == "2"
