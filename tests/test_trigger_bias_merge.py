"""Merging chunks of the trigger bias-curve run."""

import json

import pytest

from obdeect_validation.adapters import trigger_bias_curve as bc
from obdeect_validation.adapters import trigger_bias_merge as merge


def table(native, reference, exposure=0.01):
    return {
        "thresholds": [5.0, 6.0],
        "exposure_s": exposure,
        "nsb": {"1": {"native": native, "reference": reference}},
    }


def test_merge_adds_counts_and_exposure():
    merged = merge.merge_tables(
        [table([10, 2], [11, 1]), table([20, 4], [19, 3], 0.02)]
    )
    assert merged["nsb"]["1"] == {"native": [30, 6], "reference": [30, 4]}
    assert merged["exposure_s"] == pytest.approx(0.03)


def test_merged_analysis_equals_single_run_of_summed_counts():
    chunks = [table([100, 20], [110, 18]), table([120, 25], [95, 22])]
    summed = table([220, 45], [205, 40], 0.02)
    assert (
        bc.analyse_table(
            merge.merge_tables(chunks), margin=0.1, min_rate=100.0, proton_file=None
        )["metrics"]
        == bc.analyse_table(summed, margin=0.1, min_rate=100.0, proton_file=None)[
            "metrics"
        ]
    )


@pytest.mark.parametrize(
    "other",
    [
        {**table([1, 1], [1, 1]), "thresholds": [5.0, 7.0]},
        {
            **table([1, 1], [1, 1]),
            "nsb": {"5": {"native": [1, 1], "reference": [1, 1]}},
        },
    ],
)
def test_merge_rejects_different_setup(other):
    with pytest.raises(ValueError):
        merge.merge_tables([table([1, 1], [1, 1]), other])


def test_merge_rejects_empty_list():
    with pytest.raises(ValueError):
        merge.merge_tables([])


def test_main_writes_metrics(tmp_path, monkeypatch):
    dirs = []
    for index, counts in enumerate(([100, 20], [120, 25])):
        directory = tmp_path / f"c{index}"
        directory.mkdir()
        (directory / "details.json").write_text(
            json.dumps(
                {
                    "events": 10000,
                    "trigger_kind": "majority",
                    "points": [],
                    "table": table(counts, counts),
                }
            )
        )
        dirs.append(str(directory))
    monkeypatch.chdir(tmp_path)
    assert (
        merge.main(["--chunks", *dirs, "--rate-margin", "0.1", "--min-rate-hz", "100"])
        == 0
    )
    details = json.loads((tmp_path / "details.json").read_text())
    assert details["events"] == 20000
    assert details["chunk_events"] == [10000, 10000]
    assert "bias_worst_ratio_minus_1_x1" in json.loads(
        (tmp_path / "metrics.json").read_text()
    )


@pytest.mark.parametrize("seed, offset", [(1, 0), (1003, 1002)])
def test_sim_telarray_seed_follows_the_run_seed(monkeypatch, tmp_path, seed, offset):
    """The default seed keeps the validation value; chunk seeds give different sim_telarray seeds."""
    from types import SimpleNamespace

    from obdeect_validation.adapters import camera_common as cc
    from obdeect_validation.adapters import trigger_bias_run as run

    seen = {}

    def fake(setup, iact, out_dir, nsb_level, seed):
        seen["seed"] = seed
        return ["sim_telarray", "input.iact"]

    monkeypatch.setattr(cc, "simtel_argv", fake)
    run.sim_argv(
        SimpleNamespace(seed=seed),
        tmp_path,
        tmp_path,
        1.0,
        8.0,
        "discriminator_threshold",
    )
    assert seen["seed"] == cc.SIMTEL_RANDOM_SEED + offset
