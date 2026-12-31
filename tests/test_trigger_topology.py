"""Unit tests of the trigger topology comparison (adapters/trigger_topology.py)."""

from __future__ import annotations

import pytest

from obdeect_validation.adapters import trigger_topology as topo


def _group(kind, multiplicity, pixels):
    return {
        "kind": kind,
        "multiplicity": multiplicity,
        "members": [{"pixel": p, "required": False, "presum": []} for p in pixels],
    }


def _side(groups, enabled=(0, 1, 2)):
    return {"groups": groups, "pixels": 3, "enabled": {p: True for p in enabled}}


def test_identical_groups_match():
    config = _side([_group("MajorityTrigger", "2", [0, 1])])
    obdeect = _side([_group("majority", 2, [0, 1])])
    metrics = topo.compare(config, obdeect)
    assert metrics["topology_unmatched_groups"] == 0
    # pixel 2 is enabled but in no group on either side
    assert metrics["topology_uncovered_enabled_pixels"] == 2


def test_a_different_multiplicity_is_unmatched():
    config = _side([_group("MajorityTrigger", "2", [0, 1])])
    obdeect = _side([_group("majority", 1, [0, 1])])
    assert topo.compare(config, obdeect)["topology_unmatched_groups"] == 2


def test_a_different_trigger_kind_is_unmatched():
    config = _side([_group("AnalogSumTrigger", "1", [0, 1])])
    obdeect = _side([_group("majority", 1, [0, 1])])
    assert topo.compare(config, obdeect)["topology_unmatched_groups"] == 2


def test_variant_null_matches_and_injection_is_detected():
    config = _side([_group("majority", 2, [0, 1]), _group("majority", 2, [1, 2])])
    obdeect = _side([_group("majority", 2, [0, 1]), _group("majority", 2, [1, 2])])
    null = topo.variant_side(config, obdeect, True, False)
    assert topo.compare(config, null)["topology_unmatched_groups"] == 0
    injected = topo.variant_side(config, obdeect, False, True)
    assert topo.compare(config, injected)["topology_unmatched_groups"] == 1
    same = topo.variant_side(config, obdeect, False, False)
    assert topo.compare(config, same)["topology_unmatched_groups"] == 0


def test_star_multiplicity_is_trigger_pixels(tmp_path):
    config = tmp_path / "tel.cfg"
    config.write_text("trigger_pixels = 3\n")
    default = topo.default_multiplicity(config)
    parsed = topo.parse_camera_triggers("AnalogSumTrigger * of 1 2 3\n", default)
    assert parsed["groups"][0]["multiplicity"] == "3"
    with pytest.raises(ValueError, match="without trigger_pixels"):
        topo.parse_camera_triggers("AnalogSumTrigger * of 1 2 3\n")
