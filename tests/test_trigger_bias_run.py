"""Variant hooks of the bias-curve run (no simulator: native and sim_telarray runs are stubbed)."""

import json
from types import SimpleNamespace

import numpy as np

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
