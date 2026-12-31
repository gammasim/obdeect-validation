"""Sample memory of the camera adapters: aligned_events keeps the ADC samples compact.

On synthetic events the aligned arrays equal the inputs, metrics computed from the uint16 samples
equal those from float64 copies, and the tracemalloc peak stays far below float64 copies of all
samples.
"""

import tracemalloc
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation.adapters import camera_chunks as chunks
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_event_data as ced
from obdeect_validation.adapters import camera_stimuli as cs

EVENTS, PIXELS, SAMPLES, GAINS = 2000, 500, 40, 2
TELESCOPE = 1
N_BOOT = 20
PED = slice(0, 7)
SETUP = SimpleNamespace(
    pedestal_samples=PED, window=slice(0, 40), telescope_id=TELESCOPE
)


def _reader_dict(numbers: list[int]) -> dict:
    """obdeect-like EventIO dict: one telescope with uint16 ADC samples per triggered event."""
    rng = np.random.default_rng(3)
    events = []
    for number in numbers:
        samples = rng.integers(95, 140, size=(GAINS, PIXELS, SAMPLES), dtype=np.uint16)
        samples[:, :, 10:20] += 30
        telescope = {
            "header": {"telescope": TELESCOPE},
            "adc_samples": {"samples": samples},
        }
        events.append({"event_id": 100 * number, "telescopes": {TELESCOPE: telescope}})
    return {"events": events}


@pytest.fixture
def synthetic_chain(tmp_path: Path, monkeypatch):
    """Native npz on disk; the sim_telarray side is supplied by patched readers."""
    rng = np.random.default_rng(7)
    numbers = np.arange(1, EVENTS + 1)
    triggered = rng.random(EVENTS) < 0.9
    rows = np.flatnonzero(triggered)
    readout = -np.ones(EVENTS, dtype=int)
    readout[rows] = np.arange(len(rows))
    native = {
        "event": numbers,
        "triggered": triggered,
        "readout_index": readout,
        "samples": rng.integers(
            95, 140, size=(len(rows), GAINS, PIXELS, SAMPLES), dtype=np.uint16
        ),
        "pe_pixel": rng.gamma(2.0, 0.5, size=(EVENTS, PIXELS)),
        "trigger_time": rng.normal(size=EVENTS),
        "time_origin": np.zeros(EVENTS),
    }
    native["samples"][:, :, :, 10:20] += 30
    np.savez(tmp_path / "native.npz", **native)
    # sim_telarray writes most triggered events, plus two events that only sim_telarray has.
    matched = [int(k) for k in numbers[triggered] if rng.random() < 0.95]
    sim_only = [EVENTS + 1, EVENTS + 2]
    sim_numbers = matched + sim_only
    sim_pe = {100 * k: rng.gamma(2.0, 0.5, size=PIXELS) for k in sim_numbers}
    monkeypatch.setattr(cc, "read_eventio", lambda path: _reader_dict(sim_numbers))
    monkeypatch.setattr(cc, "sim_photoelectrons", lambda path, tel: sim_pe)
    return SimpleNamespace(
        chain={"native": tmp_path / "native.npz", "simtel": tmp_path / "sim.simtel"},
        native=native,
        matched=matched,
        sim_only=sim_only,
        sim_pe=sim_pe,
    )


def _as_float(aligned: dict) -> dict:
    """The aligned run with float64 copies of the samples."""
    return {
        key: value.astype(float) if key.endswith("_samples") else value
        for key, value in aligned.items()
    }


def test_aligned_events_equal_the_inputs(synthetic_chain):
    data = synthetic_chain
    aligned = cc.aligned_events(data.chain, TELESCOPE)
    matched = data.matched
    rows = np.array(matched) - 1  # native row of each matched event number
    readout = data.native["readout_index"][rows]
    sim_events = _reader_dict(matched + data.sim_only)["events"][: len(matched)]
    expected = {
        "numbers": np.array(matched),
        "sim_samples": np.array(
            [e["telescopes"][TELESCOPE]["adc_samples"]["samples"] for e in sim_events]
        ),
        "native_samples": data.native["samples"][readout],
        "sim_pe": np.array([data.sim_pe[100 * k] for k in matched]),
        "native_pe": data.native["pe_pixel"][rows],
        "sim_triggered": np.ones(len(matched), dtype=bool),
        "native_triggered": np.ones(len(matched), dtype=bool),
    }
    assert len(matched) > 1000
    for key, value in expected.items():
        np.testing.assert_array_equal(aligned[key], value, err_msg=key)
    assert aligned["native_events"] == EVENTS
    assert aligned["sim_events"] == len(matched) + len(data.sim_only)
    triggered_numbers = data.native["event"][data.native["triggered"]]
    assert aligned["native_only_triggered"] == [
        int(k) for k in triggered_numbers if int(k) not in set(matched)
    ]
    assert aligned["sim_only"] == data.sim_only


def test_metrics_do_not_depend_on_the_sample_type(synthetic_chain):
    aligned = cc.aligned_events(synthetic_chain.chain, TELESCOPE)
    floats = _as_float(aligned)
    np.testing.assert_equal(
        cs.single_pe_metrics(aligned, SETUP, N_BOOT),
        cs.single_pe_metrics(floats, SETUP, N_BOOT),
    )
    np.testing.assert_equal(
        chunks.pedestal_event_data(aligned, PED, "off"),
        chunks.pedestal_event_data(floats, PED, "off"),
    )
    np.testing.assert_equal(
        cc.pedestal_summary(aligned["native_samples"], PED),
        cc.pedestal_summary(floats["native_samples"], PED),
    )


def test_sample_memory_is_far_below_float64_copies(synthetic_chain):
    tracemalloc.start()
    try:
        aligned = cc.aligned_events(synthetic_chain.chain, TELESCOPE)
        cs.single_pe_metrics(aligned, SETUP, N_BOOT)
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    float64_bytes = 8 * (aligned["sim_samples"].size + aligned["native_samples"].size)
    # An implementation with float64 copies holds the samples at least twice (list and array);
    # the peak must be at least 3x below that.
    assert peak * 3 <= 2 * float64_bytes, f"peak {peak / 1e9:.3f} GB"


@pytest.mark.parametrize(
    "inject", [cc.injection_scale_native, cc.injection_pixel_split_native]
)
def test_injected_samples_are_scaled_on_read(synthetic_chain, tmp_path, inject):
    """The injected npz keeps uint16 samples; metrics equal those of float64 scaled copies."""
    data = synthetic_chain
    injected = inject(data.chain["native"], 0.98, tmp_path / "injected.npz")
    with np.load(injected) as npz:
        assert npz["samples"].dtype == np.uint16
    factor = np.full(PIXELS, 0.98)
    if inject is cc.injection_pixel_split_native:
        factor[1::2] = 1.0
    scaled = data.native["samples"].astype(float) * factor[:, None]
    np.testing.assert_array_equal(
        np.asarray(cc.read_camera_npz(injected)["samples"]), scaled
    )
    aligned = cc.aligned_events({**data.chain, "native": injected}, TELESCOPE)
    rows = data.native["readout_index"][np.array(data.matched) - 1]
    floats = {**aligned, "native_samples": scaled[rows]}
    np.testing.assert_equal(
        cs.single_pe_metrics(aligned, SETUP, N_BOOT),
        cs.single_pe_metrics(floats, SETUP, N_BOOT),
    )
    np.testing.assert_equal(
        ced.pulse_fwhm(aligned["native_samples"], PED),
        ced.pulse_fwhm(floats["native_samples"], PED),
    )
