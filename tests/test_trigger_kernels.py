"""Unit tests of the sim_telarray trigger reference (adapters/trigger_kernels.py) and of the obdeect kernel driver."""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest

from obdeect_validation.adapters import trigger_kernels as tk


def test_digital_sum_truncates_prescale_toward_zero():
    # sim_signal.c: (dsum_t)(x * num) / den, C integer division truncates toward zero.
    params = tk.DigitalSumParams(pedsub=False, shape=[1], prescale=(42, 256))
    counts = np.array([[-200, 200, 3]], dtype=float)
    out = tk.digital_sum_samples(counts, 0.0, params, 0.25)
    assert out.tolist() == [
        [-32, 32, 0]
    ]  # -200*42/256 = -32.8 -> -32; 200*42/256 = 32.8 -> 32


def test_digital_sum_shaping_and_constant_extension():
    # Shape [1,1,-1,-1] with constant extension at the trace edges (sim_signal.c ~line 2700).
    params = tk.DigitalSumParams(pedsub=False, shape=[1, 1, -1, -1], prescale=(1, 1))
    counts = np.array([[0, 10, 0, 0, 0, 0]], dtype=float)
    out = tk.digital_sum_samples(counts, 0.0, params, 0.25)
    # shaped[j] = z[j] + z[j-1] - z[j-2] - z[j-3], index clamped at the start only (ks = 0)
    assert out[0].tolist() == [0, 10, 10, -10, -10, 0]


def test_digital_sum_zero_clip_and_presum_clamp():
    params = tk.DigitalSumParams(
        pedsub=False,
        shape=[1],
        zero_clip=1,
        clipping=85,
        presum_shift=1,
        presum_max=127,
        threshold=50,
    )
    samples = np.array([[0, 200, 40], [0, 0, 0], [0, 0, 0]], dtype=np.int64)
    fired, k = tk.digital_sum_group(samples, [0], params, presum_from=[[1, 2]])
    # patch = sample + sources, clamped to [0, 127], shifted by 1: sample 1 -> 127 >> 1 = 63 > 50
    assert fired and k == 1


def test_digital_sum_threshold_is_strict():
    params = tk.DigitalSumParams(pedsub=False, shape=[1], threshold=10)
    samples = np.array([[10, 10, 10]], dtype=np.int64)
    assert tk.digital_sum_group(samples, [0], params) == (False, -1)
    samples = np.array([[10, 11, 10]], dtype=np.int64)
    assert tk.digital_sum_group(samples, [0], params) == (True, 1)


def test_discriminator_time_over_threshold_and_sigsum():
    dt = 0.1
    p = tk.DiscriminatorParams(threshold=10.0, time_over_threshold=2.0, time_step=dt)
    sig = np.zeros(100)
    sig[10:19] = 20.0  # 0.9 ns over threshold: below the 2 ns minimum -> no fire
    assert not tk.discriminator_pixel(sig, p).any()
    sig = np.zeros(100)
    sig[10:30] = 20.0  # 2.0 ns over threshold: fires at the 20th step
    bits = tk.discriminator_pixel(sig, p)
    assert bits[29] == 1 and bits[9] == 0


def test_discriminator_strict_gate_and_hysteresis():
    dt = 1.0
    sig = np.array([0, 20, 20, 0, 20, 20, 0, 0, 0, 0], dtype=float)
    relaxed = tk.DiscriminatorParams(threshold=10.0, gate_length=3.0, time_step=dt)
    strict = tk.DiscriminatorParams(
        threshold=10.0, gate_length=3.0, gate_strict=True, time_step=dt
    )
    assert tk.discriminator_pixel(sig, relaxed).tolist() == [
        0,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
        0,
        0,
    ]
    # Strict: the second episode starts inside the open gate and does not extend it.
    assert tk.discriminator_pixel(sig, strict).tolist() == [
        0,
        1,
        1,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
    ]
    hyst = tk.DiscriminatorParams(threshold=10.0, hysteresis=5.0, time_step=dt)
    dip = np.array(
        [20, 8, 20, 0], dtype=float
    )  # 8 is below 10 but above 10 - 5 during the episode
    assert tk.discriminator_pixel(dip, hyst).tolist() == [1, 1, 1, 0]


def test_majority_logic_multiplicity():
    bits = np.zeros((3, 10), dtype=np.uint8)
    bits[0, 4:6] = 1
    bits[1, 5:7] = 1
    assert tk.majority_group_logic(bits, [0, 1, 2], 2, 0.0, 1.0) == (True, 5)
    assert tk.majority_group_logic(bits, [0, 1, 2], 3, 0.0, 1.0) == (False, -1)


def test_analog_sum_clipping_and_strict_threshold():
    sig = np.zeros((2, 6))
    sig[0, 2] = 30.0
    sig[1, 2] = 30.0
    assert tk.analog_sum_group(sig, [0, 1], 50.0, clipping=20.0) == (
        False,
        -1,
    )  # 20 + 20 = 40
    assert tk.analog_sum_group(sig, [0, 1], 50.0) == (True, 2)  # 60 > 50 (no clipping)


def test_kernel_driver_agrees_with_reference(tmp_path: Path):
    if shutil.which("clang++") is None:
        pytest.skip("clang++ not available")
    binary = tk.build_driver(tmp_path)
    sig = np.zeros((2, 40))
    sig[0, 10:13] = 300.0
    sig[1, 10:13] = 300.0  # one pixel alone gives 42 < 55; two pixels give 84 > 55
    params = tk.DigitalSumParams(
        pedsub=False,
        shape=[1, 1, -1, -1],
        presum_shift=1,
        presum_max=127,
        clipping=85,
        zero_clip=1,
        prescale=(42, 256),
        threshold=55,
    )
    case = tk.KernelCase(
        kind="digital_sum",
        signal=sig,
        dt=4.0,
        sampling_rate_ghz=0.25,
        dsum=params,
        groups=[{"multiplicity": 1, "pixels": [0, 1], "presum_from": None}],
    )
    out = tk.run_kernel(binary, case)
    fired, k = tk.digital_sum_group(
        tk.digital_sum_samples(sig, 0.0, params, 0.25), [0, 1], params
    )
    assert out["triggered"] == int(fired)
    assert fired and out["time"] == k * 4.0


def test_inject_flip_inverts_only_the_first_result(monkeypatch):
    monkeypatch.setattr(
        tk, "_run_kernel", lambda binary, case: {"triggered": 1, "time": 3.0}
    )
    monkeypatch.setitem(tk._INJECT, "flip_pending", True)
    assert tk.run_kernel(None, None)["triggered"] == 0
    assert tk.run_kernel(None, None)["triggered"] == 1
