import json
from pathlib import Path

import pytest

from obdeect_validation.adapters import common
from obdeect_validation.adapters import optics_obscurers as adapter

OFFSETS = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0)]


def runs(values_per_seed):
    """Per seed: rho dicts keyed by offset, from {offset: value} for rho_baffle and rho_structure."""
    return [
        {"rho_baffle": dict(b), "rho_structure": dict(s)} for b, s in values_per_seed
    ]


def test_variant_overrides_set_baffle_to_no_baffle_and_transmission_to_identity():
    overrides = adapter.variant_overrides("SCTS-design")
    assert overrides["base"] is None
    assert (
        overrides["no_baffle"]["SCTS-design"]["secondary_mirror_baffle"]["value"]
        == [0.0] * 5
    )
    transmission = overrides["no_structure"]["SCTS-design"]["telescope_transmission"][
        "value"
    ]
    assert transmission == [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]


def test_ratios_divide_base_by_each_variant_per_offset():
    areas = {
        "base": {(0.0, 0.0): 40.0, (0.0, 1.0): 30.0},
        "no_baffle": {(0.0, 0.0): 50.0, (0.0, 1.0): 35.0},
        "no_structure": {(0.0, 0.0): 80.0, (0.0, 1.0): 60.0},
    }
    ratios = adapter._ratios(areas)
    assert ratios["rho_baffle"] == pytest.approx({(0.0, 0.0): 0.8, (0.0, 1.0): 30 / 35})
    assert ratios["rho_structure"] == pytest.approx({(0.0, 0.0): 0.5, (0.0, 1.0): 0.5})


def test_mean_std_uses_sample_standard_deviation():
    mean, std = common.mean_std([1.0, 2.0, 3.0])
    assert mean == pytest.approx(2.0)
    assert std == pytest.approx(1.0)
    assert common.mean_std([5.0]) == (5.0, 0.0)


def test_loss_gate_is_the_relative_loss_difference_per_offset():
    # sim: rho 0.98 (loss 2 %) on every seed; obdeect: rho 0.97 (loss 3 %): relative loss difference 0.5
    sim = runs([({o: 0.98 for o in OFFSETS}, {o: 0.9 for o in OFFSETS})] * 3)
    obd = runs([({o: 0.97 for o in OFFSETS}, {o: 0.9 for o in OFFSETS})] * 3)
    rows = adapter.compare_rows({"sim_telarray": sim, "obdeect": obd}, OFFSETS)
    gate = rows[0]["rho_baffle"]
    assert gate["value"] == pytest.approx(0.5)
    assert gate["se"] == pytest.approx(0.0)
    assert gate["dof"] == 2
    # the structure ratio is identical on both backends: zero relative loss difference
    assert rows[0]["rho_structure"]["value"] == pytest.approx(0.0)
    # the ratio itself would hide this loss behind the 2 % absolute margin; the loss does not
    assert "exceeded" not in gate and "threshold" not in gate


def test_loss_gate_spread_gives_the_seed_standard_error():
    sim = runs([({o: 0.98 for o in OFFSETS}, {o: 0.9 for o in OFFSETS})] * 3)
    values = (0.96, 0.97, 0.98)
    obd = runs([({o: v for o in OFFSETS}, {o: 0.9 for o in OFFSETS}) for v in values])
    gate = adapter.compare_rows({"sim_telarray": sim, "obdeect": obd}, OFFSETS)[0][
        "rho_baffle"
    ]
    losses = [(1 - v) / 0.02 - 1 for v in values]
    assert gate["value"] == pytest.approx(sum(losses) / 3)
    assert gate["se"] > 0


def test_loss_gate_refuses_an_offset_without_sim_telarray_loss():
    sim = runs([({o: 1.0 for o in OFFSETS}, {o: 0.9 for o in OFFSETS})] * 3)
    obd = runs([({o: 0.97 for o in OFFSETS}, {o: 0.9 for o in OFFSETS})] * 3)
    with pytest.raises(adapter.StudyError, match="no loss"):
        adapter.compare_rows({"sim_telarray": sim, "obdeect": obd}, OFFSETS)


def test_config_rejects_missing_sections_and_backend_in_options(tmp_path: Path):
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"simtools_config": {}, "analytic": {}}))
    with pytest.raises(adapter.StudyError, match="exactly"):
        adapter._config(bad)

    base = {
        "simtools_config": {
            "application": "simtools-validate-optics",
            "configuration": {"ray_tracing_backend": "obdeect"},
        },
        "analytic": {"model_version": "7.0.0", "photons": 10, "seed": 1},
        "compare": {"seeds": [1, 2, 3], "offsets_deg": [[0, 0]]},
    }
    path = tmp_path / "cfg.json"
    path.write_text(json.dumps(base))
    with pytest.raises(adapter.StudyError, match="omit ray_tracing_backend"):
        adapter._config(path)


def test_config_needs_three_seeds(tmp_path: Path):
    value = {
        "simtools_config": {
            "application": "simtools-validate-optics",
            "configuration": {"site": "South"},
        },
        "analytic": {"model_version": "7.0.0", "photons": 10, "seed": 1},
        "compare": {"seeds": [1, 2], "offsets_deg": [[0, 0]]},
    }
    path = tmp_path / "cfg.json"
    path.write_text(json.dumps(value))
    with pytest.raises(adapter.StudyError, match="at least 3 seeds"):
        adapter._config(path)


def test_towards_is_unit_vector_on_axis_and_tilted():
    x, y, z = adapter._towards((0.0, 0.0))
    assert (x, y, z) == pytest.approx((0.0, 0.0, 1.0))
    x, y, z = adapter._towards((1.0, 0.0))
    assert x * x + y * y + z * z == pytest.approx(1.0)
    assert x > 0


def config_value(compare_extra):
    return {
        "simtools_config": {
            "application": "simtools-validate-optics",
            "configuration": {
                "site": "North",
                "telescope": "MSTN-01",
                "model_version": "8.0.0",
            },
        },
        "analytic": {"model_version": "8.0.0", "photons": 10, "seed": 1},
        "compare": {"seeds": [1, 2, 3], "offsets_deg": [[0, 0]], **compare_extra},
    }


@pytest.mark.parametrize(
    ("extra", "match"),
    [
        ({}, "compare.obscurers"),
        ({"obscurers": []}, "compare.obscurers"),
        ({"obscurers": ["mast"]}, "compare.obscurers"),
        ({"obscurers": ["structure", "structure"]}, "compare.obscurers"),
        ({"obscurers": ["structure", []]}, "compare.obscurers"),
        ({"obscurers": ["structure", 1]}, "compare.obscurers"),
        ({"obscurers": ["structure"], "structure_table": "yes"}, "structure_table"),
        ({"obscurers": ["structure"], "quantity": "ratio"}, "compare.quantity"),
    ],
)
def test_config_checks_obscurers_structure_table_and_quantity(
    tmp_path: Path, extra, match
):
    path = tmp_path / "cfg.json"
    path.write_text(json.dumps(config_value(extra)))
    with pytest.raises(adapter.StudyError, match=match):
        adapter._config(path)


def test_config_accepts_the_mst_structure_fixture():
    root = Path(__file__).resolve().parents[1] / "fixtures" / "optics-inputs"
    for name in ("mstn01", "msts01"):
        value = adapter._config(root / f"optics-structure-shadowing-{name}.json")
        assert value["compare"]["obscurers"] == ["structure"]
        assert value["compare"]["quantity"] == "ratio_diff"
    assert adapter._config(root / "optics-obscurer-shadowing.json")["compare"][
        "obscurers"
    ] == [
        "baffle",
        "structure",
    ]


def test_variant_overrides_with_structure_table_remove_the_structure_and_the_transmission():
    overrides = adapter.variant_overrides(
        "MSTN-01", ["structure"], structure_table=True
    )
    assert list(overrides) == ["base", "no_structure"]
    removed = overrides["no_structure"]["MSTN-01"]
    assert removed["telescope_structure"] == {"value": "none"}
    assert removed["telescope_transmission"]["value"] == [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    without = adapter.variant_overrides("SCTS-design")["no_structure"]["SCTS-design"]
    assert "telescope_structure" not in without


def test_ratios_cover_only_the_variants_run():
    areas = {"base": {(0.0, 0.0): 45.0}, "no_structure": {(0.0, 0.0): 50.0}}
    assert adapter._ratios(areas) == {"rho_structure": pytest.approx({(0.0, 0.0): 0.9})}


def test_ratio_gate_is_the_paired_ratio_difference():
    sim = [{"rho_structure": {o: 0.90 for o in OFFSETS}}] * 3
    obd = [{"rho_structure": {o: v for o in OFFSETS}} for v in (0.91, 0.92, 0.93)]
    rows = adapter.compare_rows(
        {"sim_telarray": sim, "obdeect": obd}, OFFSETS, "ratio_diff"
    )
    gate = rows[0]["rho_structure"]
    assert gate["value"] == pytest.approx(0.02)
    assert gate["se"] == pytest.approx(0.01 / 3**0.5)
    assert gate["dof"] == 2
    assert set(rows[0]) == {"off_x_deg", "off_y_deg", "angle_deg", "rho_structure"}


def test_execute_compare_structure_only_writes_ratio_diff_metrics(
    tmp_path: Path, monkeypatch
):
    calls = []

    def fake_run(options, overrides, backend, output):
        calls.append((backend, options["instrument_seed"], output.name, overrides))
        area = 50.0
        if overrides is None:
            area = 45.0 if backend == "sim_telarray" else 45.5
        return {o: area for o in OFFSETS}

    monkeypatch.setattr(adapter, "_run_simtools", fake_run)
    monkeypatch.setattr(
        adapter, "_compile", lambda *args: FakeModel(True, ["camera", "dish"])
    )
    config = config_value(
        {"obscurers": ["structure"], "structure_table": True, "quantity": "ratio_diff"}
    )
    config["compare"]["offsets_deg"] = [list(o) for o in OFFSETS]
    metrics = adapter.execute_compare(config, tmp_path, 0.02)
    assert len(calls) == 2 * 3 * 2
    assert {c[2] for c in calls} == {"base", "no_structure"}
    assert metrics["n_offsets"] == len(OFFSETS)
    assert metrics["structure_ratio_diff_worst"] == pytest.approx(0.01)
    assert metrics["structure_ratio_diff_dof"] == 2
    assert not any(key.startswith("baffle") for key in metrics)
    assert metrics["structure_elements"] == 1


class FakeModel:
    def __init__(self, has_structure, groups):
        self.has_structure = has_structure
        self.document = {"optics": {"obscurers": [{"group": g} for g in groups]}}


def test_structure_elements_counts_only_structure_groups():
    model = FakeModel(True, ["camera", "secondary", "camera_support", "dish_structure"])
    assert adapter.structure_elements(model) == 2
    assert adapter.structure_elements(FakeModel(False, ["camera", "secondary"])) == 0


def test_check_grid_refuses_missing_and_extra_offsets(tmp_path: Path):
    grid = [(0.0, 0.0), (4.0, 0.0)]
    adapter._check_grid({(0.0, 0.0): 1.0, (4.0, 0.0): 1.0}, grid, tmp_path)
    with pytest.raises(adapter.StudyError, match=r"missing \[\(4.0, 0.0\)\]"):
        adapter._check_grid({(0.0, 0.0): 1.0}, grid, tmp_path)
    with pytest.raises(adapter.StudyError, match=r"extra \[\(1.0, 0.0\)\]"):
        adapter._check_grid(
            {(0.0, 0.0): 1.0, (4.0, 0.0): 1.0, (1.0, 0.0): 1.0}, grid, tmp_path
        )


def test_execute_compare_stops_when_a_run_lacks_a_configured_offset(
    tmp_path: Path, monkeypatch
):
    monkeypatch.setattr(adapter, "_run_simtools", lambda *args: {(0.0, 0.0): 1.0})
    monkeypatch.setattr(adapter, "_compile", lambda *args: FakeModel(False, []))
    config = config_value({"obscurers": ["structure"], "quantity": "ratio_diff"})
    config["compare"]["offsets_deg"] = [[0, 0], [4, 0]]
    with pytest.raises(adapter.StudyError, match="differ from compare.offsets_deg"):
        adapter.execute_compare(config, tmp_path, 0.02)
