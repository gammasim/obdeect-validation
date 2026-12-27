"""Variant hooks of the bias-curve run (no simulator: native and sim_telarray runs are stubbed)."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import trigger_bias_run as run

MODEL = {"trigger": {"threshold": 0.0}, "pixels": {"nsb_rate": [1.0, 2.0]}}


def _stub(monkeypatch, tmp_path):
    seen = {"native_thresholds": [], "sim_offsets": []}

    def native_run(setup, model_path, pst, out, workers):
        seen["native_thresholds"].append(
            json.loads(model_path.read_text())["trigger"]["threshold"]
        )
        return out

    def sim_count(setup, iact, root, tag, threshold, level, key, seed_offset=0):
        seen["sim_offsets"].append(seed_offset)
        return 7 + (seed_offset > 0)

    monkeypatch.setattr(run, "native_run", native_run)
    monkeypatch.setattr(run, "sim_count", sim_count)
    monkeypatch.setattr(
        cc, "read_camera_npz", lambda path: {"triggered": np.array([1, 1, 0])}
    )
    return seen


def _setup(**kw):
    return SimpleNamespace(**{"null_reference": False, "inject_scale": 1.0, **kw})


def test_gate_run_uses_native_camera_at_the_threshold(monkeypatch, tmp_path):
    seen = _stub(monkeypatch, tmp_path)
    counts = run.run_point(_setup(), None, None, MODEL, tmp_path, "t", 200.0, 1.0, "k")
    assert counts == (2, 7)
    assert seen["native_thresholds"] == [200.0]


def test_injection_scales_only_the_native_threshold(monkeypatch, tmp_path):
    seen = _stub(monkeypatch, tmp_path)
    run.run_point(
        _setup(inject_scale=0.9), None, None, MODEL, tmp_path, "t", 200.0, 1.0, "k"
    )
    assert seen["native_thresholds"] == [180.0]
    assert seen["sim_offsets"] == [0]


def test_null_replaces_native_by_second_simtel_seed(monkeypatch, tmp_path):
    seen = _stub(monkeypatch, tmp_path)
    counts = run.run_point(
        _setup(null_reference=True), None, None, MODEL, tmp_path, "t", 200.0, 1.0, "k"
    )
    assert counts == (8, 7)
    assert seen["native_thresholds"] == []
    assert seen["sim_offsets"] == [run.NULL_SEED_OFFSET, 0]


def test_scaled_model_keeps_the_nsb_autoscale_at_level_one_only():
    model = {
        "trigger": {},
        "pixels": {"nsb_rate": [0.2]},
        "electronics": {"nsb_autoscale_airmass": [0.84, 0.29]},
    }
    one = run.scaled_model(model, 1.0, 1.0)
    five = run.scaled_model(model, 1.0, 5.0)
    assert one["electronics"]["nsb_autoscale_airmass"] == [0.84, 0.29]
    assert "nsb_autoscale_airmass" not in five["electronics"]
    assert five["pixels"]["nsb_rate"] == pytest.approx([1.0])


def test_injected_digital_threshold_is_a_whole_count_away_from_the_original():
    assert run.injected_threshold("digital_sum", 35.0, 1.05) == 37.0
    assert run.injected_threshold("digital_sum", 35.0, 0.99) == 34.0
    assert run.injected_threshold("digital_sum", 35.0, 1.0) == 35.0
    assert run.injected_threshold("analog_sum", 35.0, 1.05) == pytest.approx(36.75)


def _fake_obdeect(monkeypatch, stdout="", stderr="", error=None):
    """Replace the subprocess call of the preflight; returns the recorded calls."""
    calls = []

    def fake_run(argv, **kwargs):
        calls.append((argv, kwargs))
        if error is not None:
            raise error
        return SimpleNamespace(stdout=stdout, stderr=stderr)

    monkeypatch.setattr(run.subprocess, "run", fake_run)
    return calls


def test_preflight_accepts_new_obdeect(monkeypatch):
    calls = _fake_obdeect(monkeypatch, "usage: obdeect camera run [--trigger-only]\n")
    run.preflight_obdeect()
    ((argv, kwargs),) = calls
    assert argv == ["obdeect", "camera", "run", "--help"]
    # captured output, no shell, no check
    assert kwargs["capture_output"] is True and kwargs["check"] is False
    assert not kwargs.get("shell")


@pytest.mark.parametrize(
    "output",
    [
        {"stdout": "usage: obdeect camera run [-h] --output OUT --workers N\n"},
        {"stderr": "error: invalid choice: 'run'\n"},
    ],
    ids=["no flag", "no subcommand"],
)
def test_preflight_rejects_old_obdeect(monkeypatch, tmp_path, output):
    _fake_obdeect(monkeypatch, **output)
    message = (
        "obdeect too old: camera run has no --trigger-only (needs obdeect >= ff09bed); "
        "rebuild the image"
    )
    with pytest.raises(RuntimeError) as excinfo:
        run.preflight_obdeect()
    assert str(excinfo.value) == message
    # analyse stops before any run
    called = []
    monkeypatch.setattr(run.cc, "setup_from_args", called.append)
    with pytest.raises(RuntimeError, match="rebuild the image"):
        run.analyse(tmp_path, args=None)
    assert called == []


def test_preflight_reports_missing_binary(monkeypatch):
    _fake_obdeect(monkeypatch, error=FileNotFoundError("obdeect"))
    with pytest.raises(RuntimeError, match="cannot run 'obdeect'"):
        run.preflight_obdeect()
