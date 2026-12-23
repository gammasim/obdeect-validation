"""run_all.py: submit parsing, job polling with a fake condor, classification and merge (no HTCondor)."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "run_all", ROOT / "containers" / "htcondor" / "run_all.py"
)
run_all = importlib.util.module_from_spec(spec)
sys.modules["run_all"] = run_all  # needed by the dataclass in run_all.py
spec.loader.exec_module(run_all)


class FakeClock:
    def __init__(self) -> None:
        self.now = 0.0
        self.sleeps: list[float] = []

    def __call__(self) -> float:
        return self.now

    def sleep(self, seconds: float) -> None:
        self.sleeps.append(seconds)
        self.now += seconds


def scripted(answers):
    """A query that returns the given answers in order, then repeats the last one."""
    items = list(answers)

    def query(clusters):
        return items.pop(0) if len(items) > 1 else items[0]

    return query


def make_state(tmp_path: Path, cases=("a.case", "b.case")) -> Path:
    suite = tmp_path / "suite.json"
    suite.write_text(
        json.dumps(
            {
                "id": "demo",
                "cases": [
                    {
                        "id": c,
                        "commands": [{"name": "x", "argv": ["true"]}],
                        "metrics": [],
                    }
                    for c in cases
                ],
            }
        )
    )
    out = tmp_path / "out"
    out.mkdir()
    state = {
        "suite": str(suite),
        "variants": ["gate"],
        "clusters": [7],
        "jobs": [
            {"cluster": 7, "proc": i, "case": c, "variant": ""}
            for i, c in enumerate(cases)
        ],
    }
    (out / "submitted.json").write_text(json.dumps(state))
    return out


def write_result(
    out: Path, variant: str, case: str, durations: list[float], status: str = "PASS"
) -> None:
    run = out / variant / case
    run.mkdir(parents=True)
    entry = {
        "id": case,
        "name": case,
        "status": status,
        "steps": [
            {
                "name": "x",
                "status": status,
                "duration_seconds": d,
                "stdout_log": f"{case}/01-x.stdout.log",
                "stderr_log": f"{case}/01-x.stderr.log",
            }
            for d in durations
        ],
    }
    (run / "summary.json").write_text(
        json.dumps({"suite": "demo", "status": status, "cases": [entry]})
    )


def test_parse_submit_reads_cluster_and_rejects_no_cluster() -> None:
    assert run_all.parse_submit("2 job(s) submitted to cluster 4242.\n") == [4242]
    try:
        run_all.parse_submit("nothing")
    except RuntimeError:
        return
    raise AssertionError("expected RuntimeError")


def test_read_jobs_maps_queue_statements_to_procs(tmp_path: Path) -> None:
    sub = tmp_path / "cases.sub"
    sub.write_text(
        "universe = vanilla\n"
        "executable = /x\n"
        "case = a.case\n"
        "variant = \n"
        "mem = 8GB\n"
        "queue\n"
        "\n"
        "case = b.case\n"
        "variant = null\n"
        "mem = 8GB\n"
        "queue\n"
    )
    assert run_all.read_jobs(sub) == [("a.case", ""), ("b.case", "null")]


def test_parse_af_reads_status_and_reason() -> None:
    text = "7\t0\t5\tDisk full\n7\t1\t2\t\n"
    assert run_all._parse_af(text) == {(7, 0): (5, "Disk full"), (7, 1): (2, "")}


def test_done_jobs_merge_and_missing_result_is_error(tmp_path: Path) -> None:
    out = make_state(tmp_path)
    write_result(out, "gate", "a.case", [100.0, 50.0])
    clock = FakeClock()
    rows, report_ok = run_all.wait_and_collect(
        out,
        deadline_minutes=60,
        poll_seconds=30,
        start=0.0,
        query=scripted([{(7, 0): (2, ""), (7, 1): (1, "")}, {}]),
        history=lambda cluster: {},
        clock=clock,
        sleep=clock.sleep,
        log=lambda msg: None,
        report_runner=lambda argv: 0,
    )
    assert report_ok
    a, b = rows
    assert (a.case, a.verdict, a.wall_seconds, a.missing) == (
        "a.case",
        "PASS",
        150.0,
        False,
    )
    assert b.verdict == "ERROR" and b.missing
    assert b.note.startswith("missing: left the queue")
    merged = json.loads((out / "run" / "summary.json").read_text())
    assert {c["id"]: c["status"] for c in merged["cases"]} == {
        "a.case": "PASS",
        "b.case": "BLOCKED",
    }
    assert (out / "verdicts.csv").is_file()


def test_deadline_stops_polling_and_running_jobs_are_errors(tmp_path: Path) -> None:
    out = make_state(tmp_path)
    clock = FakeClock()
    running = {(7, 0): (2, ""), (7, 1): (1, "")}
    rows, _ = run_all.wait_and_collect(
        out,
        deadline_minutes=2,
        poll_seconds=30,
        start=0.0,
        query=lambda clusters: running,
        history=lambda cluster: {},
        clock=clock,
        sleep=clock.sleep,
        log=lambda msg: None,
        report_runner=lambda argv: 0,
    )
    assert clock.now == 120.0  # no sleep past the deadline
    assert sum(clock.sleeps) == 120.0
    assert [r.note for r in rows] == ["running at deadline", "idle at deadline"]
    assert all(r.verdict == "ERROR" for r in rows)


def test_held_and_removed_jobs_are_reported(tmp_path: Path) -> None:
    out = make_state(tmp_path)
    clock = FakeClock()
    rows, _ = run_all.wait_and_collect(
        out,
        deadline_minutes=1,
        poll_seconds=30,
        start=0.0,
        query=scripted([{(7, 0): (5, "Disk full")}]),
        history=lambda cluster: {(7, 1): (3, "Removed by periodic_remove")},
        clock=clock,
        sleep=clock.sleep,
        log=lambda msg: None,
        report_runner=lambda argv: 0,
    )
    notes = {r.case: r.note for r in rows}
    assert notes["a.case"] == "held: Disk full"
    assert notes["b.case"] == "removed: Removed by periodic_remove"


def test_failed_condor_q_is_retried_not_read_as_done(tmp_path: Path) -> None:
    out = make_state(tmp_path)
    clock = FakeClock()
    answers = [None, {(7, 0): (2, "")}, {}]
    rows, _ = run_all.wait_and_collect(
        out,
        deadline_minutes=60,
        poll_seconds=30,
        start=0.0,
        query=scripted(answers),
        history=lambda cluster: {},
        clock=clock,
        sleep=clock.sleep,
        log=lambda msg: None,
        report_runner=lambda argv: 0,
    )
    assert len(clock.sleeps) == 2  # the failed query did not end the wait
    assert all(r.note.startswith("missing") for r in rows)


def test_condor_q_never_answering_is_reported_as_unknown(tmp_path: Path) -> None:
    out = make_state(tmp_path, cases=("a.case",))
    clock = FakeClock()
    rows, _ = run_all.wait_and_collect(
        out,
        deadline_minutes=1,
        poll_seconds=30,
        start=0.0,
        query=lambda clusters: None,
        history=lambda cluster: {},
        clock=clock,
        sleep=clock.sleep,
        log=lambda msg: None,
        report_runner=lambda argv: 0,
    )
    assert rows[0].note == "queue status unknown (condor_q failed)"


def test_run_submits_waits_and_collects(tmp_path: Path, monkeypatch) -> None:
    suite = tmp_path / "suite.json"
    suite.write_text(
        json.dumps(
            {
                "id": "demo",
                "cases": [
                    {
                        "id": "a.case",
                        "commands": [{"name": "x", "argv": ["true"]}],
                        "metrics": [],
                    }
                ],
            }
        )
    )
    out = tmp_path / "out"
    calls: list[list[str]] = []

    def fake_run(argv, **kwargs):
        calls.append(list(argv))
        if argv[0] == "condor_submit":
            # the job finishes and writes its result while the cluster is submitted
            write_result(out, "gate", "a.case", [10.0])
            return subprocess.CompletedProcess(
                argv, 0, stdout="1 job(s) submitted to cluster 7.\n", stderr=""
            )
        # make_case_jobs.py: write cases.sub with one job
        sub = out / "cases.sub"
        out.mkdir(exist_ok=True)
        sub.write_text("case = a.case\nvariant = \nmem = 8GB\nqueue\n")
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr(run_all.subprocess, "run", fake_run)
    monkeypatch.setattr(run_all, "condor_q", lambda clusters: {})
    monkeypatch.setattr(run_all, "run_report", lambda argv: 0)
    rc = run_all.main(
        [
            "run",
            "--suite",
            str(suite),
            "--sif",
            str(tmp_path / "x.sif"),
            "--models",
            str(tmp_path),
            "--output",
            str(out),
            "--deadline-minutes",
            "1",
        ]
    )
    assert rc == 0
    assert any(c[0] == "condor_submit" for c in calls)
    state = json.loads((out / "submitted.json").read_text())
    assert state["clusters"] == [7]
    assert state["jobs"] == [{"cluster": 7, "proc": 0, "case": "a.case", "variant": ""}]


def test_format_table_has_header_and_rows() -> None:
    rows = [
        run_all.Row("gate", "a.case", "PASS", 150.0, ""),
        run_all.Row("gate", "b.case", "ERROR", None, "missing", missing=True),
    ]
    text = run_all.format_table(rows)
    lines = text.splitlines()
    assert lines[0].split()[:4] == ["variant", "case", "wall_s", "verdict"]
    assert "150" in lines[2] and "ERROR" in lines[3]
