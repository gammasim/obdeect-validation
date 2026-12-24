"""--photons of the CAL-FL map mode: honoured when given, case photon count unchanged when absent."""

import argparse
import math

import pytest

from obdeect_validation.adapters import cal_flasher as cf
from obdeect_validation.adapters import source_camera as sc


class _Stop(Exception):
    pass


def _parse(argv):
    parser = argparse.ArgumentParser()
    cf._add_arguments(parser)
    return parser.parse_args(argv)


def _map_commands(monkeypatch, tmp_path, argv):
    """argv of the native and the reference run of the map mode (no simulation is started)."""
    calls = []

    def fake_command(command, log, **_kwargs):
        calls.append(list(command))
        if len(calls) == 2:
            raise _Stop

    monkeypatch.setattr(cf.common, "command", fake_command)
    monkeypatch.setattr(sc, "_reference_argv", lambda argv, root: list(argv))
    with pytest.raises(_Stop):
        cf._mode_map(tmp_path, _parse(argv))
    return calls


def _without_output(argv):
    """argv without the output option ("-o", path) that the map mode appends."""
    return argv[: argv.index("-o")]


def _value_after(argv, flag):
    return argv[argv.index(flag) + 1]


def test_ssfs_map_honours_photons(monkeypatch, tmp_path):
    native, reference = _map_commands(
        monkeypatch, tmp_path, ["map", "SSFS-design", "--photons", "5400000"]
    )
    default_native, default_reference = _map_commands(
        monkeypatch, tmp_path, ["map", "SSFS-design"]
    )
    assert _value_after(native, "--photons") == "5400000"
    assert _value_after(reference, "--photons") == "5400000"
    # Only the photon count differs from the default command.
    assert _value_after(default_native, "--photons") == "1e5"
    assert _value_after(default_reference, "--photons") == "1e5"
    assert [a for a in native if a != "5400000"] == [
        a for a in default_native if a != "1e5"
    ]


def test_ssfs_map_default_unchanged(monkeypatch, tmp_path):
    native, reference = _map_commands(monkeypatch, tmp_path, ["map", "SSFS-design"])
    spec = sc.CASES["flasher-secondary"]
    assert _without_output(native) == spec["native"]
    assert _without_output(reference) == spec["reference"]


def test_dish_map_default_unchanged(monkeypatch, tmp_path):
    native, reference = _map_commands(monkeypatch, tmp_path, ["map", "LSFN-design"])
    spec = sc.CASES["flasher-dish"]
    assert _without_output(native) == spec["native"]
    assert _without_output(reference) == spec["reference"]


def test_dish_map_honours_photons_in_both_runs(monkeypatch, tmp_path):
    native, reference = _map_commands(
        monkeypatch, tmp_path, ["map", "LSFN-design", "--photons", "1000000"]
    )
    assert _value_after(native, "--photons") == "1000000"
    # ff-1m takes its photon count from --photons too: the case has none, so it is appended.
    assert _value_after(reference, "--photons") == "1000000"
    assert _without_output(reference) == [
        *sc.CASES["flasher-dish"]["reference"],
        "--photons",
        "1000000",
    ]


def test_with_photons_replaces_or_appends():
    assert cf._with_photons(["a", "--photons", "1e5", "--events", "1"], 7) == [
        "a",
        "--photons",
        "7",
        "--events",
        "1",
    ]
    assert cf._with_photons(["ff-1m", "--events", "20"], 7) == [
        "ff-1m",
        "--events",
        "20",
        "--photons",
        "7",
    ]


def test_photons_default_absent_is_none_for_map_and_case_default_otherwise(
    monkeypatch,
):
    assert _parse(["map", "SSFS-design"]).photons is None
    assert _parse(["map", "SSFS-design", "--photons", "5400000"]).photons == 5400000

    seen = {}
    monkeypatch.setitem(
        cf.MODES,
        "emission",
        lambda root, args: seen.setdefault("photons", args.photons),
    )
    cf.analyse(None, _parse(["emission"]))
    assert seen["photons"] == cf.EVENT_PHOTONS


def test_lambertian_is_a_cosine_table_up_to_the_model_width(tmp_path):
    params = {"angular": "Lambertian", "angular_width_deg": 5.5}
    option, info = cf.angular_spec(params, directory=tmp_path)
    table = tmp_path / "lambertian-5.5deg.dat"
    assert option == f"table:{table}"
    assert info == ("lambertian", 5.5)
    rows = [tuple(map(float, line.split())) for line in table.read_text().splitlines()]
    assert rows[0] == (0.0, 1.0)
    assert rows[-1][0] == 5.5
    assert rows[-1][1] == pytest.approx(math.cos(math.radians(5.5)))
