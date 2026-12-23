"""Unit tests of the camera S3 stimulus adapter on synthetic aligned events (no simulator run)."""

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from obdeect_validation.adapters import camera_stimuli as cs

EVENTS, GAINS, PIXELS, SAMPLES = 60, 2, 30, 40
PED = slice(0, 7)
WIN = slice(0, 40)


LIN_MARGINS = {"charge": 0.01, "resolution": 0.03, "switch": 0.02}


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
    assert m["spe_spectrum_holm_min_p"] > 0.001  # not rejected by Holm at alpha 0.001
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
    """Ten matched trigger times without offset (the level's timing pairs, camera_event_data)."""

    def fake_pairs(chain, setup):
        return np.arange(10.0), np.arange(10.0)

    monkeypatch.setattr(cs, "level_timing_pairs", fake_pairs)


def test_linearity_metrics_identical_and_clipping(monkeypatch):
    _fake_timing(monkeypatch)
    rng = np.random.default_rng(3)
    chains = {1.0: _chain_for(5.0, rng), 100.0: _chain_for(50.0, rng)}
    monkeypatch.setattr(cs.cc, "aligned_events", lambda chain, tel: chain)
    photons = {1.0: 4, 100.0: 400}
    m = cs.linearity_metrics(
        _setup(), chains, photons, fadc_max=4095.0, cells=0.0, margins=LIN_MARGINS
    )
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
        _setup(),
        {1.0: chain},
        {1.0: 4},
        fadc_max=4095.0,
        cells=0.0,
        margins=LIN_MARGINS,
    )
    assert m["lin1_switch_fraction_native"] == pytest.approx(10 / 30)
    assert m["lin1_clip_mismatch"] == 0
    assert m["lin1_above_max"] == 2 * EVENTS * 10  # two sides, all samples above max


def test_linearity_worst_point_needs_its_margin(monkeypatch):
    _fake_timing(monkeypatch)
    rng = np.random.default_rng(5)
    chains = {1.0: _chain_for(5.0, rng)}
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    with pytest.raises(ValueError, match="margin 'charge' missing"):
        cs.linearity_metrics(
            _setup(), chains, {1.0: 4}, fadc_max=None, cells=0.0, margins={}
        )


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
    m = cs.linearity_metrics(
        _setup(), chains, photons, fadc_max=None, cells=cells, margins=LIN_MARGINS
    )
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


def test_pedestal_nsb_tail_fraction_ge4pe_recorded(monkeypatch):
    rng = np.random.default_rng(22)
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    off = _pedestal_chain(0.0, rng)
    nsb = _pedestal_chain(0.0, rng)
    nsb["native_pe"] = np.zeros((EVENTS, PIXELS))
    nsb["native_pe"][:, :3] = 5.0
    nsb["sim_pe"] = nsb["native_pe"].copy()
    m = cs.pedestal_nsb_metrics(_setup(), {"off": off, "nsb1": nsb})
    assert m["nsb_tail_ge4pe_rel"] == pytest.approx(0.0, abs=1e-12)
    assert m["nsb_tail_ge4pe_native_fraction"] == pytest.approx(3 / PIXELS)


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


def test_gain_charge_rejects_empty_read_out_with_a_clear_error():
    # no event triggered: aligned samples are an empty 1-d array (was an IndexError)
    with pytest.raises(ValueError, match="no read-out events"):
        cs.gain_charge(np.array([]), 0, PED, WIN)


def test_single_pe_metrics_without_aligned_events_is_a_blocked_run():
    aligned = {
        "native_samples": np.array([]),
        "sim_samples": np.array([]),
        "native_pe": np.array([]),
        "sim_pe": np.array([]),
        "native_events": 10,
        "sim_events": 0,
        "native_only_triggered": [],
        "sim_only": [],
    }
    with pytest.raises(RuntimeError, match="no event triggered in both simulators"):
        cs.single_pe_metrics(aligned, _setup(), n_boot=2)


def _native_argv(monkeypatch, tmp_path, level):
    """argv that native_run would run for an NSB level (obdeect command is captured, not run)."""
    model = tmp_path / "model.json"
    model.write_text(
        json.dumps({"electronics": {"nsb_autoscale_airmass": [0.84, 0.29]}})
    )
    calls = []
    monkeypatch.setattr(
        cs.common, "command", lambda argv, log, **kw: calls.append(list(argv))
    )
    setup = SimpleNamespace(seed=1, telescope_id=1, zenith_deg=20.0)
    cs.native_run(setup, model, tmp_path / "p.pst", tmp_path / "n.npz", level)
    return calls[0], model


def test_native_run_nsb_level_passes_autoscale_times_level(monkeypatch, tmp_path):
    # obdeect rejects --nsb-scale with --zenith-deg; an explicit scale replaces the auto-scale.
    argv, model = _native_argv(monkeypatch, tmp_path, 5.0)
    assert "--zenith-deg" not in argv
    assert "--nsb" in argv
    scale = float(argv[argv.index("--nsb-scale") + 1])
    assert scale == pytest.approx(5.0 * cs.nsb_autoscale(model, 20.0), rel=1e-5)
    assert scale != pytest.approx(5.0)


@pytest.mark.parametrize(("level", "nsb"), [(0.0, False), (1.0, True)])
def test_native_run_without_explicit_scale_keeps_zenith(
    monkeypatch, tmp_path, level, nsb
):
    argv, _ = _native_argv(monkeypatch, tmp_path, level)
    assert "--zenith-deg" in argv and "--nsb-scale" not in argv
    assert ("--nsb" in argv) is nsb


def test_simtel_as_native_empty_null_is_an_untriggered_sample(monkeypatch, tmp_path):
    # Low-light point: sim_telarray logs no trigger, so the null sample is empty, not an error.
    native = tmp_path / "native.npz"
    np.savez(
        native,
        event=np.arange(4),
        triggered=np.zeros(4, dtype=bool),
        readout_index=-np.ones(4, dtype=int),
        samples=np.zeros((0, 40)),
        pe_pixel=np.zeros((4, 3)),
        trigger_time=np.full(4, np.nan),
        time_origin=np.zeros(4),
    )
    log = tmp_path / "sim_telarray.log"
    log.write_text("Tel. triggered: 0\n")
    monkeypatch.setattr(cs.cc, "read_eventio", lambda path: [])
    monkeypatch.setattr(cs.cc, "telescope_events", lambda eio, telescope_id: {})
    monkeypatch.setattr(cs.cc, "sim_photoelectrons", lambda path, telescope_id: {})
    out = cs.cc.simtel_as_native(
        native, tmp_path / "sim.simtel", log, 1, tmp_path / "null.npz"
    )
    with np.load(out) as data:
        assert not data["triggered"].any()
        assert data["samples"].shape == (0, 40)


def test_fake_trigger_time_is_the_mean_of_the_logged_times(tmp_path):
    log = tmp_path / "sim_telarray.log"
    log.write_text(
        "Trigger on median time = 35.5 ns of 482 p.e.\nother line\n"
        "Trigger on median time = 34.5 ns of 10 p.e.\n"
    )
    assert cs.fake_trigger_time(log) == 35.0
    log.write_text("no forced trigger here\n")
    assert cs.fake_trigger_time(log) is None


def test_single_pe_metrics_raise_when_a_gain_fit_does_not_converge(monkeypatch):
    rng = np.random.default_rng(3)
    s = _samples(rng, amp=5.0)
    aligned = {
        "native_samples": s,
        "sim_samples": s.copy(),
        "native_pe": np.zeros((EVENTS, PIXELS)),
        "sim_pe": np.zeros((EVENTS, PIXELS)),
    }
    monkeypatch.setattr(
        cs.cm,
        "two_gaussian_spe_gain",
        lambda q: {"gain_adc_per_pe": 1.0, "fit_ok": 0},
    )
    with pytest.raises(RuntimeError, match="did not converge"):
        cs.single_pe_metrics(aligned, _setup())


def _empty_chain():
    return {
        "native_samples": np.zeros((0, 1, PIXELS, SAMPLES)),
        "sim_samples": np.zeros((0, 1, PIXELS, SAMPLES)),
    }


def test_pedestal_summary_zero_events_names_the_level():
    with pytest.raises(ValueError, match="pedestal level nsb3 sim: no events"):
        cs.cc.pedestal_summary(
            np.zeros((0, 2, PIXELS, SAMPLES)), PED, "pedestal level nsb3 sim"
        )


def test_pedestal_nsb_metrics_zero_aligned_events_names_level_and_counts(monkeypatch):
    rng = np.random.default_rng(30)
    chains = {"off": _pedestal_chain(0.0, rng), "nsb30": _empty_chain()}
    monkeypatch.setattr(cs.cc, "aligned_events", lambda c, t: c)
    with pytest.raises(ValueError, match="pedestal level nsb30.*native 0, sim 0"):
        cs.pedestal_nsb_metrics(_setup(), chains)


def test_pedestal_nsb_main_forces_the_trigger_for_off_and_nsb_levels(
    monkeypatch, tmp_path
):
    calls = []

    def fake_run_level(
        setup, work, tag, photons, events, nsb_scale, forced_trigger=False
    ):
        calls.append((tag, forced_trigger))
        return {"tag": tag}

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cs, "run_level", fake_run_level)
    monkeypatch.setattr(cs.cc, "collect_details", lambda setup, extra=None: {})
    monkeypatch.setattr(
        cs.cc,
        "setup_from_args",
        lambda args: SimpleNamespace(
            photons=1, events=5, telescope_id=1, pedestal_samples=PED, window=WIN
        ),
    )
    monkeypatch.setattr(cs.cc, "aligned_events", lambda chain, tel: chain)
    monkeypatch.setattr(
        cs.ced,
        "pedestal_nsb_arrays",
        lambda aligned_by_tag, pedestal: {"n_chains": np.array(len(aligned_by_tag))},
    )
    monkeypatch.setattr(
        cs.ced,
        "pedestal_nsb_metrics_from_data",
        lambda data: {"n_chains": int(data["n_chains"])},
    )
    rc = cs.main(
        [
            "--mode",
            "pedestal-nsb",
            "--levels",
            "0,1,3",
            "--telescope",
            "MSTS-02",
            "--site",
            "South",
            "--config",
            "cfg/model/8.0.0/CTAO.cfg",
            "--focal-length",
            "16",
            "--events",
            "5",
            "--pedestal-samples",
            "0:4",
            "--window",
            "0:24",
            "--candidate-binary",
            "/opt/mode3/sim_telarray",
            "--model-version",
            "8.0.0",
            "--photons",
            "1",
        ]
    )
    assert rc == 0
    assert calls == [
        ("ped-off", True),
        ("ped-nsb1", True),
        ("ped-nsb3", True),
    ]
    written = json.loads((tmp_path / "metrics.json").read_text())
    assert written["candidate_pipeline_complete"] == 1


def test_pedestal_nsb_main_reports_no_enabled_pixels_as_blocked(monkeypatch, tmp_path):
    def fake_run_level(
        setup, work, tag, photons, events, nsb_scale, forced_trigger=False
    ):
        if tag == "ped-nsb30":
            raise cs.cc.NoEnabledPixels(
                "reference (sim_telarray) reports no enabled pixels: No pixels enabled "
                "for trigger in telescope 1."
            )
        return {"tag": tag}

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cs, "run_level", fake_run_level)
    monkeypatch.setattr(cs.cc, "collect_details", lambda setup, extra=None: {})
    monkeypatch.setattr(
        cs.cc,
        "setup_from_args",
        lambda args: SimpleNamespace(
            photons=1, events=5, telescope_id=1, pedestal_samples=PED, window=WIN
        ),
    )
    assert (
        cs.main(
            [
                "--mode",
                "pedestal-nsb",
                "--levels",
                "30",
                "--telescope",
                "MSTS-02",
                "--site",
                "South",
                "--config",
                "cfg/model/8.0.0/CTAO.cfg",
                "--focal-length",
                "16",
                "--events",
                "5",
                "--pedestal-samples",
                "0:4",
                "--window",
                "0:24",
                "--candidate-binary",
                "/opt/mode3/sim_telarray",
                "--model-version",
                "8.0.0",
                "--photons",
                "1",
            ]
        )
        == 0
    )
    details = json.loads((tmp_path / "details.json").read_text())
    assert details["verdict"] == "BLOCKED"
    assert "No pixels enabled for trigger" in details["blocked"]
    metrics = json.loads((tmp_path / "metrics.json").read_text())
    assert metrics == {"candidate_pipeline_complete": 0}


def test_check_enabled_pixels_raises_on_the_sim_telarray_message(tmp_path):
    log = tmp_path / "sim_telarray.log"
    log.write_text(
        "ok line\nNo pixels enabled for trigger in telescope 1. Check the nightsky "
        "backgrounds and current limits.\nSetup not complete.\n"
    )
    with pytest.raises(cs.cc.NoEnabledPixels, match="reference"):
        cs.cc.check_enabled_pixels(log, "reference (sim_telarray)")
    cs.cc.check_enabled_pixels(tmp_path / "missing.log", "candidate")
    clean = tmp_path / "clean.log"
    clean.write_text("all pixels enabled\n")
    cs.cc.check_enabled_pixels(clean, "candidate")


def test_linearity_main_forces_the_trigger_for_every_level(monkeypatch, tmp_path):
    # Low levels may fall below the trigger threshold (msts02 level 1: no event triggers on either
    # side); the linearity run must read out every event like the single-pe and pedestal runs.
    calls = []

    def fake_run_level(
        setup, work, tag, photons, events, nsb_scale, forced_trigger=False
    ):
        calls.append((tag, forced_trigger))
        return {"tag": tag}

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cs, "run_level", fake_run_level)
    monkeypatch.setattr(cs.cc, "collect_details", lambda setup, extra=None: {})
    monkeypatch.setattr(
        cs.cc,
        "setup_from_args",
        lambda args: SimpleNamespace(
            photons=1, events=5, telescope_id=1, pedestal_samples=PED, window=WIN
        ),
    )
    monkeypatch.setattr(cs, "linearity_event_data", lambda setup, chains, fadc: {})
    monkeypatch.setattr(
        cs.ced, "linearity_metrics_from_data", lambda data, params: {"n": 0}
    )
    rc = cs.main(
        [
            "--mode",
            "linearity",
            "--levels",
            "1,10",
            "--telescope",
            "MSTS-02",
            "--site",
            "South",
            "--config",
            "cfg/model/8.0.0/CTAO.cfg",
            "--focal-length",
            "16",
            "--events",
            "5",
            "--pedestal-samples",
            "0:4",
            "--window",
            "0:24",
            "--candidate-binary",
            "/opt/mode3/sim_telarray",
            "--model-version",
            "8.0.0",
            "--photons-per-pe",
            "4",
        ]
    )
    assert rc == 0
    assert calls == [("lin1", True), ("lin10", True)]


def test_simtel_run_reports_the_photoelectron_limit_as_a_blocked_level(
    monkeypatch, tmp_path
):
    # sim_telarray drops every event of a level above its compiled MAX_PHOTOELECTRONS (2.5e6) and
    # still writes an empty output: the level must name that limit, not fail later on empty arrays.
    def fake_command(argv, log, cwd=None):
        Path(log).write_text(
            "Event 1: particle type 1\n"
            "Too many photoelectrons: more than 2499999\n"
            "Telescope 1 (#0) is ignored in run 1 event 100 with 0.000000 TeV energy.\n"
        )
        (log.parent / "sim.simtel").write_bytes(b"")

    monkeypatch.setattr(cs.cc, "simtel_argv", lambda *a, **k: ["sim"])
    monkeypatch.setattr(cs.common, "command", fake_command)
    with pytest.raises(RuntimeError, match="MAX_PHOTOELECTRONS"):
        cs.simtel_run(
            SimpleNamespace(), tmp_path / "x.iact", tmp_path / "lin3000-sim", 0.0, 1
        )
