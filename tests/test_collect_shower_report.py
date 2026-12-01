"""Report incomplete scientific metrics without losing their verdicts."""

from scripts.collect_shower_report import _absolute, _percent


def test_unqualified_metric_without_interval():
    metric = {"verdict": "unqualified"}
    assert _percent(metric) == "unqualified"
    assert _absolute(metric, "ns") == "unqualified"
