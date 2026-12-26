"""Synthetic tests of the S5 chain adapter helpers (no sim_telarray): showers package."""

import json
from pathlib import Path

import numpy as np
import pytest

from obdeect_validation import gates
from obdeect_validation.adapters import shower_chain_params as scp
from obdeect_validation.adapters import shower_images as si


def test_pixel_mean_times_averages_per_pixel_and_marks_empty_pixels():
    entry = {"pixel_id": np.array([0, 0, 2]), "time": np.array([10.0, 14.0, 7.0])}
    times = scp.pixel_mean_times(entry, 4)
    assert times[0] == 12.0
    assert times[2] == 7.0
    assert np.isnan(times[1]) and np.isnan(times[3])


def test_multiplicity_counts_triggered_telescopes():
    events = {"100": {"telescope_events": {1: {}}}, "200": {"telescope_events": {}}}
    assert scp.multiplicity(events, ["100", "200", "300"]) == [1, 0, 0]


def test_offset_ratio_bins_ratio_and_empty_bins():
    offsets = [0.2, 0.3, 1.2]
    pairs = [(100.0, 105.0), (50.0, 50.0), (10.0, 20.0)]
    bins = scp.offset_ratio_bins(offsets, pairs)
    first = bins[0]
    assert first["n"] == 2
    assert np.isclose(first["pe_ratio_cand_over_ref"], 155.0 / 150.0)
    assert bins[1]["n"] == 0  # 0.5-1.0 deg empty
    assert np.isclose(bins[2]["pe_ratio_cand_over_ref"], 2.0)


def _synthetic_rows(n, scale, seed):
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(n):
        size = rng.lognormal(6.0, 0.4)
        rows.append(
            {
                "size": size,
                "width": rng.normal(0.05, 0.005),
                "length": rng.normal(0.12, 0.01),
                "distance": rng.uniform(0.2, 1.5),
                "skewness": rng.normal(0.0, 0.1),
                "time_gradient": rng.normal(3.0, 0.5),
            }
        )
    return rows


def test_hillas_metrics_gate_quantities_and_distribution_verdict():
    ref = _synthetic_rows(300, 1.0, 1)
    cand = [{**row, "size": row["size"] * 1.02} for row in ref]
    metrics, details = scp.hillas_metrics(ref, cand)
    assert np.isclose(metrics["hillas_size_rel"], 2 * 0.02 / 2.02, atol=1e-9)
    assert metrics["hillas_size_rel_se"] < 1e-9
    assert metrics["hillas_size_n"] == 300
    # Holm minimum p above alpha (0.001): no parameter is rejected by the distribution test.
    assert metrics["hillas_dist_holm_min_p"] > 0.001
    assert "_dist" in details["hillas_distribution"]


def test_hillas_metrics_flags_shape_change():
    ref = _synthetic_rows(300, 1.0, 2)
    cand = [{**row, "length": row["length"] * 1.2} for row in ref]
    metrics, details = scp.hillas_metrics(ref, cand)
    assert "length" in details["hillas_distribution"]["_dist"]["rejected"]
    assert metrics["hillas_length_rel"] > 0.15


def test_image_pairs_on_synthetic_camera_events():
    x = np.repeat(np.linspace(-1.0, 1.0, 20), 20)
    y = np.tile(np.linspace(-1.0, 1.0, 20), 20)
    geometry = {0: (x, y)}
    rng = np.random.default_rng(5)
    reference, candidate = {}, {}
    for key in range(12):
        amp = 400.0
        pe = amp * np.exp(-0.5 * (((x - 0.2) / 0.15) ** 2 + ((y + 0.1) / 0.07) ** 2))
        pe_c = np.round(pe * 1.01)
        ids = np.repeat(np.arange(x.size), np.round(pe).astype(int))
        ids_c = np.repeat(np.arange(x.size), pe_c.astype(int))
        t = rng.normal(10.0, 0.1, ids.size)
        t_c = rng.normal(10.0, 0.1, ids_c.size)
        reference[str(key)] = {
            "photoelectrons": {
                0: {"photoelectrons": pe, "pixel_id": ids, "time": t, "n_pe": pe.sum()}
            }
        }
        candidate[str(key)] = {
            "photoelectrons": {
                0: {
                    "photoelectrons": pe_c,
                    "pixel_id": ids_c,
                    "time": t_c,
                    "n_pe": pe_c.sum(),
                }
            }
        }
    rows_ref, rows_cand, offsets, pairs = scp.image_pairs(
        reference, candidate, geometry, *si.thresholds_for("LST")
    )
    assert len(rows_ref) == 12 and len(rows_cand) == 12
    assert len(offsets) == 12
    ratio = np.mean([c / r for r, c in pairs])
    assert np.isclose(ratio, 1.01, rtol=5e-3)


def _zero_centred_gradient_rows(n, seed, offset=0.0):
    """Hillas rows whose time gradient is zero-centred noise with values close to zero."""
    rng = np.random.default_rng(seed)
    ref = _synthetic_rows(n, 1.0, seed)
    gradients = rng.normal(0.0, 1.2, n)
    gradients[: n // 10] = rng.normal(0.0, 1e-4, n // 10)  # near-zero reference values
    cand_gradients = gradients + offset + rng.normal(0.0, 0.02, n)
    rows_ref = [{**row, "time_gradient": float(g)} for row, g in zip(ref, gradients)]
    rows_cand = [
        {**row, "time_gradient": float(g)} for row, g in zip(ref, cand_gradients)
    ]
    return rows_ref, rows_cand


def test_time_gradient_is_absolute_without_heavy_tail_blow_up():
    ref, cand = _zero_centred_gradient_rows(400, seed=7, offset=0.05)
    metrics, _ = scp.hillas_metrics(ref, cand)
    assert "hillas_time_gradient_rel" not in metrics
    assert "hillas_time_gradient_rel_se" not in metrics
    assert metrics["hillas_time_gradient_n"] == 400
    assert np.isfinite(metrics["hillas_time_gradient_diff"])
    assert metrics["hillas_time_gradient_diff"] == pytest.approx(0.05, abs=0.01)
    assert 0.0 < metrics["hillas_time_gradient_diff_se"] < 0.02


def test_time_gradient_verdict_follows_absolute_difference():
    margin = _case_margin("cases/mst/hillas-8.0.0.json", "hillas_time_gradient_diff")
    ref, cand_small = _zero_centred_gradient_rows(400, seed=8, offset=0.02)
    metrics, _ = scp.hillas_metrics(ref, cand_small)
    verdict = gates.equivalence(
        metrics["hillas_time_gradient_diff"],
        metrics["hillas_time_gradient_diff_se"],
        margin,
    )
    assert verdict["verdict"] == "PASS"

    _, cand_large = _zero_centred_gradient_rows(400, seed=8, offset=0.5)
    metrics, _ = scp.hillas_metrics(ref, cand_large)
    verdict = gates.equivalence(
        metrics["hillas_time_gradient_diff"],
        metrics["hillas_time_gradient_diff_se"],
        margin,
    )
    assert verdict["verdict"] == "FAIL"


def _case_margin(path, metric):
    """Equivalence margin of one metric in a case JSON (repository-relative path)."""
    root = Path(__file__).resolve().parents[1]
    case = json.loads((root / path).read_text())
    for check in case.get("template", case)["metrics"]:
        if check.get("metric") == metric:
            return check["equivalence"]["margin"]
    raise AssertionError(f"{metric} not in {path}")


@pytest.mark.parametrize(
    "path",
    [
        "cases/lst/hillas-8.0.0.json",
        "cases/mst/hillas-8.0.0.json",
        "cases/sst/hillas-8.0.0.json",
    ],
)
def test_hillas_cases_gate_time_gradient_absolutely(path):
    root = Path(__file__).resolve().parents[1]
    case = json.loads((root / path).read_text())
    metrics = {
        check.get("metric"): check for check in case.get("template", case)["metrics"]
    }
    assert "hillas_time_gradient_rel" not in metrics
    check = metrics["hillas_time_gradient_diff"]
    assert check["equivalence"]["se_metric"] == "hillas_time_gradient_diff_se"
    assert check["equivalence"]["margin"] > 0
    assert "provisional" in check["basis"].lower()


def test_hillas_metrics_of_a_single_shower_write_null_errors():
    row = dict.fromkeys(si.HILLAS_PARAMETERS, 1.0) | {"shower": 7}
    metrics, _ = scp.hillas_metrics([row, row], [row, row])
    assert metrics["hillas_size_rel_se"] is None
    json.dumps(metrics, allow_nan=False)
