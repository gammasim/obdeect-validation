"""The public full suite includes the substantive camera comparisons."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_full_suite_includes_all_camera_validation_cases():
    camera = json.loads((ROOT / "suites/camera.json").read_text())["cases"]
    full = json.loads((ROOT / "suites/full.json").read_text())["cases"]
    assert len(camera) >= 17
    assert set(camera) <= set(full)
    assert all("smoke" not in case for case in camera)
    assert "../cases/camera/shower-lsts-release.json" in camera


def test_non_sct_telescope_variants_have_camera_and_optics_comparisons():
    expected = {"LSTN-01", "LSTS-01", "MSTN-02", "MSTS-02", "SSTS-01"}
    suites = ROOT / "suites"
    full = set(json.loads((suites / "full.json").read_text())["cases"])
    camera = set(json.loads((suites / "camera.json").read_text())["cases"])
    release = set(json.loads((suites / "camera-release.json").read_text())["cases"])
    optics = json.loads((suites / "optics.json").read_text())["cases"]

    assert camera == release
    camera_telescopes = set()
    for path in camera:
        case = json.loads((suites / path).read_text())
        for command in case["commands"]:
            args = command["argv"]
            if "obdeect_validation.adapters.camera_flasher" in args:
                camera_telescopes.add(args[args.index("--telescope") + 1])
    assert expected <= camera_telescopes

    optics_telescopes = set()
    for path in optics:
        case = json.loads((suites / path).read_text())
        for command in case["commands"]:
            args = command["argv"]
            if "obdeect_validation.adapters.simtools_validate_optics" not in args:
                continue
            assert path in full
            fixture = args[args.index("--config") + 1].removeprefix("{validation}/")
            config = json.loads((ROOT / fixture).read_text())["simtools_config"][
                "configuration"
            ]
            optics_telescopes.add(config["telescope"])
    assert expected <= optics_telescopes
