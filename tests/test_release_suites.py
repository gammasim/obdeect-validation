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
