"""Sample memory of the camera adapters: new aligned_events and metrics against the old implementation.

The reference functions below are the pre-change implementations (float64 copies of all samples,
list-then-np.array). On synthetic events the new code must give identical aligned arrays and
identical metrics, and its tracemalloc peak must be at least 3x lower.
"""

import tracemalloc
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pytest

from obdeect_validation.adapters import camera_chunks as chunks
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import camera_stimuli as cs

EVENTS, PIXELS, SAMPLES, GAINS = 2000, 500, 40, 2
TELESCOPE = 1
N_BOOT = 20


def _setup():
    return SimpleNamespace(
        pedestal_samples=slice(0, 7),
        window=slice(0, 40),
        telescope_id=TELESCOPE,
    )


def _reader_dict(seed: int, numbers_sim: list[int]) -> dict:
    """obdeect-like EventIO dict: one telescope with uint16 ADC samples per triggered event."""
    rng = np.random.default_rng(seed)
    events = []
    for number in numbers_sim:
        samples = rng.integers(95, 140, size=(GAINS, PIXELS, SAMPLES), dtype=np.uint16)
        samples[:, :, 10:20] += 30
        events.append(
            {
                "event_id": 100 * number,
                "telescopes": {
                    TELESCOPE: {
                        "header": {"telescope": TELESCOPE},
                        "adc_samples": {"samples": samples},
                    }
                },
            }
        )
    return {"events": events}


@pytest.fixture
def synthetic_chain(tmp_path: Path):
    """Native npz on disk; sim_telarray side supplied through monkeypatched readers."""
    rng = np.random.default_rng(7)
    n = EVENTS
    numbers = np.arange(1, n + 1)
    triggered = rng.random(n) < 0.9
    readout = -np.ones(n, dtype=int)
    rows = np.flatnonzero(triggered)
    readout[rows] = np.arange(len(rows))
    native_samples = rng.integers(
        95, 140, size=(len(rows), GAINS, PIXELS, SAMPLES), dtype=np.uint16
    )
    native_samples[:, :, :, 10:20] += 30
    pe = rng.gamma(2.0, 0.5, size=(n, PIXELS))
    native_path = tmp_path / "native.npz"
    np.savez(
        native_path,
        event=numbers,
        triggered=triggered,
        readout_index=readout,
        samples=native_samples,
        pe_pixel=pe,
        trigger_time=rng.normal(size=n),
        time_origin=np.zeros(n),
    )
    # sim_telarray writes most triggered events, plus two events that only sim_telarray has.
    sim_numbers = [int(k) for k in numbers[triggered] if rng.random() < 0.95]
    sim_only = [n + 1, n + 2]
    sim_all = sorted(sim_numbers + sim_only)
    sim_pe = {100 * k: rng.gamma(2.0, 0.5, size=PIXELS) for k in sim_all}
    chain = {"native": native_path, "simtel": tmp_path / "sim.simtel"}
    return chain, sim_all, sim_pe


# --------------------------------------------------------------------------------------------
# Reference: the implementation before the change
# --------------------------------------------------------------------------------------------


def _old_telescope_events(data, telescope_id):
    out = {}
    for event in data["events"]:
        tel = event["telescopes"].get(telescope_id)
        if not tel or tel.get("adc_samples") is None:
            continue
        out[int(event["event_id"])] = (
            tel["header"],
            np.asarray(tel["adc_samples"]["samples"], dtype=float),
        )
    return out


def _old_read_native(path):
    with np.load(path) as data:
        return {key: data[key] for key in data.files}


def _old_aligned_events(chain, telescope_id):
    native = _old_read_native(chain["native"])
    sim_samples = _old_telescope_events(cc.read_eventio(chain["simtel"]), telescope_id)
    sim_pe = cc.sim_photoelectrons(chain["simtel"], telescope_id)
    native_row = {int(number): i for i, number in enumerate(native["event"])}
    numbers, s_samp, n_samp, s_pe, n_pe, s_trig, n_trig = [], [], [], [], [], [], []
    sim_numbers = {cc.sim_event_number(event_id) for event_id in sim_samples}
    for event_id in sorted(sim_samples):
        number = cc.sim_event_number(event_id)
        row = native_row.get(number)
        if row is None or native["readout_index"][row] < 0 or event_id not in sim_pe:
            continue
        numbers.append(number)
        s_samp.append(sim_samples[event_id][1])
        n_samp.append(native["samples"][native["readout_index"][row]].astype(float))
        s_pe.append(sim_pe[event_id].astype(float))
        n_pe.append(native["pe_pixel"][row].astype(float))
        s_trig.append(True)
        n_trig.append(bool(native["triggered"][row]))
    native_only = [
        int(number)
        for i, number in enumerate(native["event"])
        if int(number) not in sim_numbers and bool(native["triggered"][i])
    ]
    sim_only = sorted(sim_numbers - {int(n) for n in native["event"]})
    return {
        "numbers": np.array(numbers, dtype=int),
        "sim_samples": np.array(s_samp),
        "native_samples": np.array(n_samp),
        "sim_pe": np.array(s_pe),
        "native_pe": np.array(n_pe),
        "sim_triggered": np.array(s_trig, dtype=bool),
        "native_triggered": np.array(n_trig, dtype=bool),
        "native_events": len(native["event"]),
        "sim_events": len(sim_samples),
        "native_only_triggered": native_only,
        "sim_only": sim_only,
    }


def _old_gain_charge(samples, gain, pedestal, window):
    samples = np.asarray(samples, dtype=float)
    trace = samples[:, gain]
    width = len(range(*window.indices(trace.shape[-1])))
    ped = trace[..., pedestal].mean(axis=-1)
    return trace[..., window].sum(axis=-1) - width * ped


def _old_pedestal_summary(samples, pedestal, label="pedestal"):
    arr = np.asarray(samples, dtype=float)
    high = arr[:, 0][..., pedestal]
    per_event = high.mean(axis=(1, 2))
    rms = np.array([high[:, p, :].std(ddof=1) for p in range(high.shape[1])])
    return {
        "mean_adc": float(high.mean()),
        "rms_adc_median": float(np.median(rms)),
        "per_event_mean_adc": per_event,
    }


def _old_pedestal_event_data(aligned, pedestal, tag):
    out = {}
    for side, key in (("sim", "sim_samples"), ("native", "native_samples")):
        arr = np.asarray(aligned[key], dtype=float)
        high = arr[:, 0][..., pedestal]
        out[f"{tag}{chunks.SEP}{side}_mean"] = high.mean(axis=(1, 2))
        out[f"{tag}{chunks.SEP}{side}_sum"] = high.sum(axis=2)
        out[f"{tag}{chunks.SEP}{side}_sumsq"] = (high**2).sum(axis=2)
        samples = high.shape[2]
    out[f"{tag}{chunks.SEP}ped_samples"] = np.array(samples)
    out[f"{tag}{chunks.SEP}event_count_delta"] = np.array(
        len(aligned["native_only_triggered"]) + len(aligned["sim_only"])
    )
    return out


# --------------------------------------------------------------------------------------------
# Comparison helpers
# --------------------------------------------------------------------------------------------


def _assert_same(a, b, path="metrics"):
    assert set(a) == set(b), path
    for key in a:
        x, y = a[key], b[key]
        if isinstance(x, dict):
            _assert_same(x, y, f"{path}.{key}")
        elif isinstance(x, np.ndarray) or isinstance(y, np.ndarray):
            np.testing.assert_array_equal(
                np.asarray(x), np.asarray(y), err_msg=f"{path}.{key}"
            )
        elif isinstance(x, (list, tuple)):
            assert list(x) == list(y), f"{path}.{key}"
        else:
            assert x == y, f"{path}.{key}: {x!r} != {y!r}"


def _peak(fn):
    tracemalloc.start()
    try:
        result = fn()
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return result, peak


# --------------------------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------------------------


def _old_pipeline(chain, sim_all, sim_pe):
    """Old aligned_events and old metric helpers (float copies), with the reader patched."""
    with (
        mock.patch.object(cc, "read_eventio", lambda p: _reader_dict(3, sim_all)),
        mock.patch.object(cc, "sim_photoelectrons", lambda p, t: sim_pe),
        mock.patch.object(cs, "gain_charge", _old_gain_charge),
        mock.patch.object(cc, "pedestal_summary", _old_pedestal_summary),
    ):
        aligned = _old_aligned_events(chain, TELESCOPE)
        return aligned, cs.single_pe_metrics(aligned, _setup(), N_BOOT)


def _new_pipeline(chain, sim_all, sim_pe):
    with (
        mock.patch.object(cc, "read_eventio", lambda p: _reader_dict(3, sim_all)),
        mock.patch.object(cc, "sim_photoelectrons", lambda p, t: sim_pe),
    ):
        aligned = cc.aligned_events(chain, TELESCOPE)
        return aligned, cs.single_pe_metrics(aligned, _setup(), N_BOOT)


def test_aligned_and_single_pe_metrics_identical_to_old(synthetic_chain):
    chain, sim_all, sim_pe = synthetic_chain
    old_aligned, old_metrics = _old_pipeline(chain, sim_all, sim_pe)
    new_aligned, new_metrics = _new_pipeline(chain, sim_all, sim_pe)
    assert len(new_aligned["numbers"]) > 1000
    for key in ("numbers", "sim_pe", "native_pe", "sim_triggered", "native_triggered"):
        np.testing.assert_array_equal(new_aligned[key], old_aligned[key], err_msg=key)
    for key in ("sim_samples", "native_samples"):
        np.testing.assert_array_equal(
            np.asarray(new_aligned[key], dtype=float),
            np.asarray(old_aligned[key], dtype=float),
            err_msg=key,
        )
    for key in ("native_events", "sim_events", "native_only_triggered", "sim_only"):
        assert new_aligned[key] == old_aligned[key], key
    _assert_same(new_metrics, old_metrics)


def test_pedestal_data_identical_to_old(synthetic_chain):
    chain, sim_all, sim_pe = synthetic_chain
    old_aligned, _ = _old_pipeline(chain, sim_all, sim_pe)
    new_aligned, _ = _new_pipeline(chain, sim_all, sim_pe)
    pedestal = slice(0, 7)
    old = _old_pedestal_event_data(old_aligned, pedestal, "off")
    new = chunks.pedestal_event_data(new_aligned, pedestal, "off")
    assert set(old) == set(new)
    for key in old:
        np.testing.assert_array_equal(new[key], old[key], err_msg=key)
    summary_old = _old_pedestal_summary(old_aligned["native_samples"], pedestal)
    summary_new = cc.pedestal_summary(new_aligned["native_samples"], pedestal)
    _assert_same(summary_new, summary_old)


def test_sample_memory_at_least_3x_lower(synthetic_chain):
    chain, sim_all, sim_pe = synthetic_chain
    _, old_peak = _peak(lambda: _old_pipeline(chain, sim_all, sim_pe))
    _, new_peak = _peak(lambda: _new_pipeline(chain, sim_all, sim_pe))
    print(
        f"\nsynthetic {EVENTS} events x {PIXELS} pixels x {SAMPLES} samples x {GAINS} gains: "
        f"tracemalloc peak old {old_peak / 1e9:.3f} GB, new {new_peak / 1e9:.3f} GB, "
        f"ratio {old_peak / new_peak:.2f}"
    )
    assert new_peak * 3 <= old_peak
