"""The release shower comparison must generate its own input."""

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_release_shower_case_generates_input_before_comparison():
    case = json.loads((ROOT / "cases/camera/shower-lsts-release.json").read_text())
    assert not any("gen3000" in item for item in case.get("inputs", []))
    commands = case["commands"]
    generator = next(
        i
        for i, command in enumerate(commands)
        if "obdeect_validation.adapters.camera_shower_input" in command["argv"]
    )
    comparison = next(
        i
        for i, command in enumerate(commands)
        if "obdeect_validation.adapters.camera_shower" in command["argv"]
    )
    assert generator < comparison
    assert "--corsika-sha256" not in commands[comparison]["argv"]


def test_generated_case_captures_provenance(tmp_path):
    from obdeect_validation.adapters.camera_shower import generated_input_provenance

    input_file = tmp_path / "showers.iact"
    input_file.write_bytes(b"shower")
    (tmp_path / "provenance.json").write_text(json.dumps({"shower_sha256": "expected"}))
    assert generated_input_provenance(input_file, "expected") == {
        "shower_sha256": "expected"
    }
    with pytest.raises(ValueError, match="sha256"):
        generated_input_provenance(input_file, "different")
