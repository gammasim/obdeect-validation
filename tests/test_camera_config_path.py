"""Camera file of a telescope: the name comes from the generated sim_telarray configuration."""

from pathlib import Path

import pytest

from obdeect_validation.adapters import camera_common as cc

PIXELS = "".join(
    f"Pixel {i} {i} {x} {y} 0.0 0.0 0.0 0.0 1.0\n"
    for i, (x, y) in enumerate([(0.0, 0.0), (10.0, 0.0), (0.0, 10.0)])
)


def _write_config(directory: Path, telescope: str, camera_name: str) -> Path:
    """Array configuration (CTAO.cfg) with one telescope file, as simtools-generate-array-config writes."""
    directory.mkdir(parents=True, exist_ok=True)
    config = directory / "CTAO.cfg"
    config.write_text(
        "#if TELESCOPE == 0\n   echo array\n#elif TELESCOPE == 1\n"
        f"# include <CTAO-{telescope}.cfg>\n#endif\n",
        encoding="utf-8",
    )
    (directory / f"CTAO-{telescope}.cfg").write_text(
        "% telescope\nadjust_gain = 1.0\n"
        f"camera_config_file = {camera_name}\n"
        "metaparam telescope add camera_config_file\n",
        encoding="utf-8",
    )
    (directory / camera_name).write_text(PIXELS, encoding="utf-8")
    return config


@pytest.mark.parametrize(
    ("telescope", "camera_name"),
    [
        # design names (simtools 7.0.0) and the telescope name
        ("MSTN-02", "camera-MSTx-NectarCam.dat"),
        ("MSTS-02", "camera-MSTx-FlashCam.dat"),
        ("LSTS-01", "camera-LSTS-design.dat"),
        ("LSTN-01", "camera-LSTN-01.dat"),
    ],
)
def test_camera_config_path_follows_generated_name(tmp_path, telescope, camera_name):
    config = _write_config(tmp_path, telescope, camera_name)
    assert cc.camera_config_path(config, telescope) == tmp_path / camera_name


@pytest.mark.parametrize(
    "camera_name", ["camera-MSTx-NectarCam.dat", "camera-MSTN-02.dat"]
)
def test_setup_camera_file_and_led_positions_use_generated_name(tmp_path, camera_name):
    config = _write_config(tmp_path, "MSTN-02", camera_name)
    setup = cc.Setup(
        telescope="MSTN-02",
        model_version="7.0.0",
        site="North",
        config=config,
        telescope_id=1,
        focal_length_m=16.0,
        events=1,
        photons=1,
        pulse_mean_ns=30.0,
        leds_fraction=0.9,
        seed=1,
        zenith_deg=20.0,
        pedestal_samples=slice(0, 7),
        window=slice(0, 40),
        models_root=tmp_path,
        candidate_binary="sim_telarray",
    )
    assert setup.camera_file == tmp_path / camera_name
    n_pixels, _ = cc.uniform_led_file(setup.camera_file, tmp_path / "leds.dat", 0.9)
    assert n_pixels == 3


def test_camera_config_path_rejects_missing_camera_file(tmp_path):
    config = _write_config(tmp_path, "MSTN-02", "camera-MSTx-NectarCam.dat")
    (tmp_path / "camera-MSTx-NectarCam.dat").unlink()
    with pytest.raises(RuntimeError, match="camera file named by"):
        cc.camera_config_path(config, "MSTN-02")


def test_camera_config_path_rejects_other_telescope(tmp_path):
    config = _write_config(tmp_path, "MSTN-02", "camera-MSTx-NectarCam.dat")
    with pytest.raises(RuntimeError, match="does not include"):
        cc.camera_config_path(config, "MSTS-02")


@pytest.mark.parametrize(
    ("site_table", "expected"),
    [
        (
            "atmospheric_transmission-2.0.0-OBS-North.dat",
            "atmospheric_transmission-2.0.0-OBS-North.dat",
        ),
        (
            "atmospheric_transmission-1.0.0-OBS-South.dat",
            "atmospheric_transmission-1.0.0-OBS-South.dat",
        ),
    ],
)
def test_atmosphere_file_follows_generated_configuration(
    tmp_path, site_table, expected
):
    config = _write_config(tmp_path, "LSTS-01", "camera-LSTS-design.dat")
    config.write_text(
        config.read_text(encoding="utf-8")
        + f"   atmospheric_transmission = {site_table}\n",
        encoding="utf-8",
    )
    (tmp_path / site_table).write_text("# table\n", encoding="utf-8")
    assert cc.atmosphere_file(config) == expected


def test_atmosphere_file_rejects_missing_table(tmp_path):
    config = _write_config(tmp_path, "LSTS-01", "camera-LSTS-design.dat")
    config.write_text(
        config.read_text(encoding="utf-8")
        + "   atmospheric_transmission = atmospheric_transmission-2.0.0-OBS-South.dat\n",
        encoding="utf-8",
    )
    with pytest.raises(RuntimeError, match="atmospheric table not found"):
        cc.atmosphere_file(config)
