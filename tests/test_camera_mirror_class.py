"""Camera-frame mirror class of a telescope: the design parameter mapped to 1 (single) or 2 (dual)."""

import pytest

from obdeect_validation.adapters import camera_common


@pytest.mark.parametrize(("value", "expected"), [(0, 1), (1, 1), (2, 2)])
def test_mirror_class_maps_to_single_or_dual(value, expected):
    # 0 (segmented primary) is a single mirror, as in simtools' exporter.
    assert (
        camera_common.camera_mirror_class({"mirror_class": {"value": value}})
        == expected
    )


def test_mirror_class_needs_the_parameter_and_a_known_value():
    with pytest.raises(RuntimeError, match="needed for the camera frame"):
        camera_common.camera_mirror_class({})
    with pytest.raises(RuntimeError, match="must be 0, 1 or 2"):
        camera_common.camera_mirror_class({"mirror_class": {"value": 3}})
