"""One ECSV reader, one npz camera reader, and the checked candidate/reference stimulus."""

import numpy as np
import pytest

from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common, import_checks


def _setup(tmp_path, **changes):
    values = {
        "telescope": "MSTN-02",
        "model_version": "7.0.0",
        "site": "North",
        "config": tmp_path / "CTAO.cfg",
        "telescope_id": 1,
        "focal_length_m": 16.0,
        "events": 5,
        "photons": 1,
        "pulse_mean_ns": 30.0,
        "leds_fraction": 0.9,
        "seed": 1,
        "zenith_deg": 20.0,
        "pedestal_samples": slice(0, 7),
        "window": slice(0, 40),
        "models_root": tmp_path,
        "candidate_binary": "sim_telarray",
    }
    values.update(changes)
    return cc.Setup(**values)


@pytest.fixture
def argvs(tmp_path, monkeypatch):
    monkeypatch.setattr(cc, "atmosphere_file", lambda config: "atm.dat")
    setup = _setup(tmp_path)

    def build(nsb=False, **changes):
        changed = _setup(tmp_path, **changes)
        return (
            setup,
            cc.native_argv(
                changed,
                tmp_path / "m.json",
                tmp_path / "p.pst",
                tmp_path / "o.npz",
                nsb,
            ),
            cc.simtel_argv(setup, tmp_path / "x.iact", tmp_path, 1.0 if nsb else 0.0),
        )

    return build


def test_matching_stimulus_passes_and_is_returned(argvs):
    setup, native, simtel = argvs(nsb=True)
    assert cc.require_same_stimulus(setup, native, simtel) == cc.stimulus_settings(
        setup
    )
    assert cc.collect_details(setup)["stimulus"] == cc.stimulus_settings(setup)


@pytest.mark.parametrize(
    ("changes", "expected"),
    [
        ({"zenith_deg": 40.0}, "zenith_deg: native"),
        ({"telescope_id": 2}, "telescope_id: native"),
    ],
)
def test_one_sided_change_is_rejected(argvs, changes, expected):
    setup, native, simtel = argvs(**changes)
    with pytest.raises(ValueError, match=expected):
        cc.require_same_stimulus(setup, native, simtel)


def test_nsb_on_one_side_only_is_rejected(argvs):
    setup, native, _ = argvs(nsb=True)
    _, _, simtel_off = argvs(nsb=False)
    with pytest.raises(ValueError, match="NSB"):
        cc.require_same_stimulus(setup, native, simtel_off)


def test_read_camera_npz_round_trip(tmp_path):
    path = tmp_path / "a.npz"
    np.savez(path, event=np.arange(3), triggered=np.array([True, False, True]))
    data = cc.read_camera_npz(path)
    assert list(data["event"]) == [0, 1, 2]
    assert not hasattr(cc, "read_native")


def test_single_ecsv_reader_serves_all_callers(tmp_path):
    path = tmp_path / "t.ecsv"
    path.write_text(
        "# %ECSV 1.0\n# ---\n# datatype:\n# - {name: a, datatype: float64}\n"
        "# - {name: b, datatype: float64}\n# meta: !!omap\n# - {note: 'H2= 1.5, H1= 2'}\n"
        "# schema: astropy-2.0\na b\n1 2\n3 4\n"
    )
    columns, meta = common.read_ecsv(path)
    assert list(columns["b"]) == [2.0, 4.0]
    assert "H2= 1.5" in meta
    assert list(import_checks.read_ecsv(path)["a"]) == [1.0, 3.0]
