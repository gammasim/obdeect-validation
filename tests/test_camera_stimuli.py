"""Unit tests of the camera S3 stimulus adapter on synthetic aligned events (no simulator run)."""

from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation.adapters import camera_stimuli as cs

EVENTS, GAINS, PIXELS, SAMPLES = 60, 2, 30, 40
PED = slice(0, 7)
WIN = slice(0, 40)


def _setup(**extra):
    return SimpleNamespace(
        pedestal_samples=PED,
        window=WIN,
        telescope_id=1,
        inject_scale=1.0,
        null_reference=False,
        **extra,
    )


def _samples(rng, offset=0.0, amp=0.0, gains=GAINS):
    """(events, gains, pixels, samples): pedestal 100 ADC + noise, optional flat pulse of amp ADC/sample."""
    s = rng.normal(100.0 + offset, 3.0, size=(EVENTS, gains, PIXELS, SAMPLES))
    s[..., 10:20] += amp
    return s


def test_gain_charge_removes_pedestal():
    s = np.full((5, 1, 3, 40), 100.0)
    s[..., 10:20] += 10.0
    q = cs.gain_charge(s, 0, PED, WIN)
    assert q.shape == (5, 3)
    assert np.allclose(q, 100.0)  # 10 samples of +10 ADC above the pedestal


def test_parse_levels():
    assert cs.parse_levels("1, 10,100") == [1.0, 10.0, 100.0]
    assert cs.parse_levels("3") == [3.0]


def test_single_pe_metrics_identical_tools_give_zero_bias():
    rng = np.random.default_rng(1)
    s = _samples(rng, amp=5.0)
    pe = rng.poisson(0.1, size=(EVENTS, PIXELS)).astype(float)
    aligned = {
        "native_samples": s,
        "sim_samples": s.copy(),
        "native_pe": pe,
        "sim_pe": pe.copy(),
    }
    m = cs.single_pe_metrics(aligned, _setup())
    assert m["spe_charge_bias"] == pytest.approx(0.0, abs=1e-12)
    assert m["spe_spectrum_reject"] == 0
    assert m["spe_pe_per_pixel_native"] == pytest.approx(pe.mean())


def test_single_pe_metrics_detect_gain_shift():
    rng = np.random.default_rng(2)
    s = _samples(rng, amp=5.0)
    aligned = {
        "native_samples": s * 1.0,
        "sim_samples": s * 1.05,
        "native_pe": np.zeros((EVENTS, PIXELS)),
        "sim_pe": np.zeros((EVENTS, PIXELS)),
    }
    m = cs.single_pe_metrics(aligned, _setup())
    assert m["spe_charge_bias"] == pytest.approx(-0.05 / 1.05, rel=0.02)
    assert m["spe_charge_bias_n"] == EVENTS


def _chain_for(level_amp, rng):
    s = _samples(rng, amp=level_amp)
    pe = np.full((EVENTS, PIXELS), level_amp, dtype=float)
    return {
        "native_samples": s,
        "sim_samples": s.copy(),
        "native_pe": pe,
        "sim_pe": pe.copy(),
        "native_only_triggered": [],
        "sim_only": [],
    }


def _fake_timing(monkeypatch):
    def fake(chain, setup):
        return {
            "trigger_time_diff_ns": 0.0,
            "trigger_time_diff_ns_se": 0.01,
            "trigger_time_diff_ns_n": 10,
        }

    monkeypatch.setattr(cs.timing, "timing_metrics", fake)


def test_linearity_metrics_identical_and_clipping(monkeypatch):
    _fake_timing(monkeypatch)
    rng = np.random.default_rng(3)
    chains = {1.0: _chain_for(5.0, rng), 100.0: _chain_for(50.0, rng)}
    monkeypatch.setattr(cs.cc, "aligned_events", lambda chain, tel: chain)
    photons = {1.0: 4, 100.0: 400}
    m = cs.linearity_metrics(_setup(), chains, photons, fadc_max=4095.0, cells=0.0)
    assert m["lin1_charge_bias"] == pytest.approx(0.0, abs=1e-12)
    assert m["lin100_clip_mismatch"] == 0
    assert m["lin_charge_bias_worst"] == pytest.approx(0.0, abs=1e-12)
    assert m["lin1_switch_fraction_diff"] == pytest.approx(0.0, abs=1e-12)


def test_linearity_switch_fraction_counts_pixels_at_max(monkeypatch):
    _fake_timing(monkeypatch)
    rng = np.random.default_rng(4)
    chain = _chain_for(5.0, rng)
    chain["native_samples"][:, 0, :10, 20] = 5000.0  # 1/3 of the pixels switch
    chain["sim_samples"][:, 0, :10, 20] = 5000.0
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    m = cs.linearity_metrics(
        _setup(), {1.0: chain}, {1.0: 4}, fadc_max=4095.0, cells=0.0
    )
    assert m["lin1_switch_fraction_native"] == pytest.approx(10 / 30)
    assert m["lin1_clip_mismatch"] == 0
    assert m["lin1_above_max"] == 2 * EVENTS * 10  # two sides, all samples above max


def test_linearity_saturation_scale_zero_for_analytic(monkeypatch):
    _fake_timing(monkeypatch)
    rng = np.random.default_rng(5)
    cells = 14400.0
    levels = [10.0, 100.0, 1000.0]
    photons = {10.0: 10, 100.0: 100, 1000.0: 1000}
    chains = {}
    for lv in levels:
        ch = _chain_for(1.0, rng)
        n_lin = lv  # linear expectation of pe per pixel
        obs = n_lin * np.exp(-(n_lin - 1.0) / cells)
        ch["native_pe"] = np.full((EVENTS, PIXELS), obs)
        ch["sim_pe"] = ch["native_pe"].copy()
        chains[lv] = ch
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    m = cs.linearity_metrics(_setup(), chains, photons, fadc_max=None, cells=cells)
    assert "sat_scale_dev_native" in m
    assert m["sat_scale_dev_native"] < 1e-3


def _pedestal_chain(shift, rng):
    s = _samples(rng, offset=shift)
    return {
        "native_samples": s,
        "sim_samples": s.copy(),
        "native_pe": np.zeros((EVENTS, PIXELS)),
        "sim_pe": np.zeros((EVENTS, PIXELS)),
        "native_only_triggered": [],
        "sim_only": [],
    }


def test_pedestal_nsb_metrics_ac_residual_zero_without_shift(monkeypatch):
    rng = np.random.default_rng(6)
    chains = {
        "off": _pedestal_chain(0.0, rng),
        "nsb1": _pedestal_chain(0.0, rng),
        "nsb3": _pedestal_chain(0.0, rng),
    }
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    m = cs.pedestal_nsb_metrics(_setup(), chains)
    assert abs(m["ac_residual_native_nsb1_adc"]) < 0.5
    assert m["ac_residual_native_nsb3_adc_se"] > 0
    assert "pedestal_nsb1_mean_diff_adc" in m
    assert "pedestal_off_rms_ratio_minus_one" in m


def test_pedestal_nsb_dc_rise_linearity(monkeypatch):
    rng = np.random.default_rng(7)
    # Baseline rise proportional to k (DC coupling): 5 ADC per unit of k (noise ~0.03 ADC)
    chains = {
        "off": _pedestal_chain(0.0, rng),
        "nsb1": _pedestal_chain(5.0, rng),
        "nsb3": _pedestal_chain(15.0, rng),
    }
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    m = cs.pedestal_nsb_metrics(_setup(), chains)
    assert m["dc_rise_linearity_native"] < 0.02


def test_pedestal_nsb_requires_off_reference(monkeypatch):
    rng = np.random.default_rng(8)
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    with pytest.raises(ValueError):
        cs.pedestal_nsb_metrics(_setup(), {"nsb1": _pedestal_chain(0.0, rng)})


def test_pixel_flat_metrics_identical_tools_give_zero_difference():
    rng = np.random.default_rng(20)
    s = _samples(rng, amp=5.0)
    gain_pix = rng.uniform(
        0.9, 1.1, PIXELS
    )  # per-pixel gain spread, same for both tools
    s = s * gain_pix[None, None, :, None]
    aligned = {
        "native_samples": s,
        "sim_samples": s.copy(),
        "native_pe": np.zeros((EVENTS, PIXELS)),
        "sim_pe": np.zeros((EVENTS, PIXELS)),
    }
    m = cs.pixel_flat_metrics(aligned, _setup(), n_boot=10)
    assert m["pixel_spread_rel_diff"] == pytest.approx(0.0, abs=1e-12)
    assert m["pixel_spread_native"] > 0
    assert m["pixel_spread_rel_diff_se"] == pytest.approx(0.0, abs=1e-12)


def test_single_pe_metrics_contains_bootstrap_gain_difference():
    rng = np.random.default_rng(21)
    s = _samples(rng, amp=5.0)
    aligned = {
        "native_samples": s,
        "sim_samples": s.copy(),
        "native_pe": np.zeros((EVENTS, PIXELS)),
        "sim_pe": np.zeros((EVENTS, PIXELS)),
    }
    m = cs.single_pe_metrics(aligned, _setup(), n_boot=3)
    assert m["spe_gain_rel_diff"] == pytest.approx(0.0, abs=1e-9)
    assert "spe_photostat_rel_diff_se" in m
    assert m["spe_bootstrap_replicas"] == 3


def test_pedestal_afterpulse_tail_fraction_recorded(monkeypatch):
    rng = np.random.default_rng(22)
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    off = _pedestal_chain(0.0, rng)
    nsb = _pedestal_chain(0.0, rng)
    nsb["native_pe"] = np.zeros((EVENTS, PIXELS))
    nsb["native_pe"][:, :3] = 5.0
    nsb["sim_pe"] = nsb["native_pe"].copy()
    m = cs.pedestal_nsb_metrics(_setup(), {"off": off, "nsb1": nsb})
    assert m["ap_tail_rel"] == pytest.approx(0.0, abs=1e-12)
    assert m["ap_tail_native_fraction"] == pytest.approx(3 / PIXELS)


def test_remove_inputs_deletes_streams_unless_kept(tmp_path, monkeypatch):
    from obdeect_validation.adapters import camera_stimuli

    pst, iact = tmp_path / "lin1.pst", tmp_path / "lin1.iact"
    for path in (pst, iact):
        path.write_bytes(b"x")
    monkeypatch.setenv("KEEP_INTERMEDIATE", "1")
    camera_stimuli.remove_inputs(pst, iact)
    assert pst.exists() and iact.exists()
    monkeypatch.delenv("KEEP_INTERMEDIATE")
    camera_stimuli.remove_inputs(pst, iact)
    assert not pst.exists() and not iact.exists()
