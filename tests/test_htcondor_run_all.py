"""run_all.py with a fake condor (no HTCondor): parsing, polling, classification, merge, and the
two-phase flow of chunked cases (chunk jobs, then merge jobs)."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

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


def write_suite(tmp_path: Path, cases) -> Path:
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
    return suite


def collect(out: Path, query, deadline_minutes: float = 60, history=None):
    """wait_and_collect with a fake clock; returns (clock, rows, report written)."""
    clock = FakeClock()
    rows, report_ok = run_all.wait_and_collect(
        out,
        deadline_minutes=deadline_minutes,
        poll_seconds=30,
        start=0.0,
        query=query,
        history=history or (lambda cluster: {}),
        clock=clock,
        sleep=clock.sleep,
        log=lambda msg: None,
        report_runner=lambda argv: 0,
    )
    return clock, rows, report_ok


def make_state(tmp_path: Path, cases=("a.case", "b.case")) -> Path:
    suite = write_suite(tmp_path, cases)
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


def test_parsing_submit_output_queue_statements_and_af(tmp_path: Path) -> None:
    assert run_all.parse_submit("2 job(s) submitted to cluster 4242.\n") == [4242]
    with pytest.raises(RuntimeError):
        run_all.parse_submit("nothing")
    sub = tmp_path / "cases.sub"
    sub.write_text(
        "universe = vanilla\nexecutable = /x\n"
        "case = a.case\nvariant = \nmem = 8GB\nqueue\n\n"
        "case = b.case\nvariant = null\nmem = 8GB\nqueue\n"
    )
    assert run_all.read_jobs(sub) == [("a.case", ""), ("b.case", "null")]
    text = "7\t0\t5\tDisk full\n7\t1\t2\t\n"
    assert run_all._parse_af(text) == {(7, 0): (5, "Disk full"), (7, 1): (2, "")}


def test_done_jobs_merge_and_missing_result_is_error(tmp_path: Path) -> None:
    out = make_state(tmp_path)
    write_result(out, "gate", "a.case", [100.0, 50.0])
    _, rows, report_ok = collect(
        out, scripted([{(7, 0): (2, ""), (7, 1): (1, "")}, {}])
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
    running = {(7, 0): (2, ""), (7, 1): (1, "")}
    clock, rows, _ = collect(out, lambda clusters: running, deadline_minutes=2)
    assert clock.now == 120.0  # no sleep past the deadline
    assert sum(clock.sleeps) == 120.0
    assert [r.note for r in rows] == ["running at deadline", "idle at deadline"]
    assert all(r.verdict == "ERROR" for r in rows)


def test_held_and_removed_jobs_are_reported(tmp_path: Path) -> None:
    out = make_state(tmp_path)
    _, rows, _ = collect(
        out,
        scripted([{(7, 0): (5, "Disk full")}]),
        deadline_minutes=1,
        history=lambda cluster: {(7, 1): (3, "Removed by periodic_remove")},
    )
    notes = {r.case: r.note for r in rows}
    assert notes["a.case"] == "held: Disk full"
    assert notes["b.case"] == "removed: Removed by periodic_remove"


def test_failed_condor_q_is_retried_not_read_as_done(tmp_path: Path) -> None:
    out = make_state(tmp_path)
    answers = [None, {(7, 0): (2, "")}, {}]
    clock, rows, _ = collect(out, scripted(answers))
    assert len(clock.sleeps) == 2  # the failed query did not end the wait
    assert all(r.note.startswith("missing") for r in rows)


def test_condor_q_never_answering_is_reported_as_unknown(tmp_path: Path) -> None:
    out = make_state(tmp_path, cases=("a.case",))
    _, rows, _ = collect(out, lambda clusters: None, deadline_minutes=1)
    assert rows[0].note == "queue status unknown (condor_q failed)"


def test_run_submits_waits_and_collects(tmp_path: Path, monkeypatch) -> None:
    suite = write_suite(tmp_path, ["a.case"])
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


CHUNKS = ("orig-c0", "orig-c1")
MERGE_SUB = (
    "universe = vanilla\n"
    "executable = /x\n"
    "\n"
    "case = orig\n"
    "variant = \n"
    "mem = 8GB\n"
    "queue\n"
    "\n"
)


def make_two_phase(tmp_path: Path, merge_sub: bool = True) -> Path:
    suite = write_suite(tmp_path, ["orig"])
    out = tmp_path / "out"
    (out / "cases").mkdir(parents=True)
    merge_case = {
        "id": "orig",
        "commands": [
            {
                "name": "chunk-merge",
                "argv": ["{python}", "-m", "m", "--chunks"]
                + [f"/chunks/{c}/{c}" for c in CHUNKS],
            }
        ],
        "metrics": [],
    }
    (out / "cases" / "orig.json").write_text(json.dumps(merge_case))
    if merge_sub:
        (out / "merge.sub").write_text(MERGE_SUB)
    state = {
        "suite": str(suite),
        "variants": ["gate"],
        "phase": "chunks",
        "chunk_clusters": [7],
        "merge_clusters": [],
        "clusters": [7],
        "jobs": [
            {"cluster": 7, "proc": i, "case": c, "variant": ""}
            for i, c in enumerate(CHUNKS)
        ],
        "skipped": [],
    }
    (out / "submitted.json").write_text(json.dumps(state))
    return out


def fake_condor(monkeypatch, out: Path, calls: list[list[str]], merge_result=True):
    """condor_submit answers with cluster 8 and (for the merge) writes the merged result."""

    def fake_run(argv, **kwargs):
        calls.append(list(argv))
        assert argv[0] == "condor_submit", argv
        if merge_result:
            write_result(out, "gate", "orig", [5.0])
        return subprocess.CompletedProcess(
            argv, 0, stdout="1 job(s) submitted to cluster 8.\n", stderr=""
        )

    monkeypatch.setattr(run_all.subprocess, "run", fake_run)


def submitted(out: Path) -> dict:
    return json.loads((out / "submitted.json").read_text())


def test_chunks_done_then_merge_submitted(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path)
    for chunk in CHUNKS:
        write_result(out, "gate", chunk, [10.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    _, rows, report_ok = collect(out, query=lambda clusters: {})
    assert report_ok
    # only the merge subset of merge.sub is submitted, after the chunk phase
    assert len(calls) == 1
    subset = out / "merge-submitted.sub"
    assert calls[0] == ["condor_submit", str(subset)]
    assert run_all.read_jobs(subset) == [("orig", "")]
    state = submitted(out)
    assert state["phase"] == "merge"
    assert state["chunk_clusters"] == [7]
    assert state["merge_clusters"] == [8]
    assert state["clusters"] == [7, 8]
    assert {"cluster": 8, "proc": 0, "case": "orig", "variant": ""} in state["jobs"]
    assert [(r.case, r.verdict, r.missing) for r in rows] == [("orig", "PASS", False)]


@pytest.mark.parametrize(
    "statuses, deadline, running, reason",
    [
        (["PASS", "ERROR"], 60, {}, "orig-c1: ERROR"),
        # exits 0 but wrote candidate_pipeline_complete 0: BLOCKED
        (["BLOCKED", "PASS"], 60, {}, "orig-c0: BLOCKED"),
        (["PASS"], 2, {(7, 0): (2, ""), (7, 1): (1, "")}, "orig-c1: no result"),
    ],
)
def test_unusable_chunk_skips_merge_and_reports_error(
    tmp_path: Path, monkeypatch, statuses, deadline, running, reason
) -> None:
    out = make_two_phase(tmp_path)
    for chunk, status in zip(CHUNKS, statuses):
        write_result(out, "gate", chunk, [10.0], status=status)
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls, merge_result=False)
    _, rows, _ = collect(out, query=lambda clusters: running, deadline_minutes=deadline)
    assert calls == []  # no merge job submitted
    (row,) = rows
    assert (row.case, row.verdict, row.missing) == ("orig", "ERROR", True)
    note = f"chunk jobs not usable, merge not submitted: {reason}"
    assert row.note == note
    state = submitted(out)
    assert state["merge_clusters"] == []
    assert state["skipped"] == [{"case": "orig", "variant": "", "note": note}]


def test_no_merge_sub_is_single_phase(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path, merge_sub=False)
    for chunk in CHUNKS:
        write_result(out, "gate", chunk, [10.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    _, rows, _ = collect(out, query=lambda clusters: {})
    assert calls == []  # nothing else is submitted
    state = submitted(out)
    assert state["phase"] == "merge"
    assert state["merge_clusters"] == [] and state["clusters"] == [7]
    assert rows[0].verdict == "ERROR" and rows[0].missing  # no merged result
    assert rows[0].note == "no job submitted and no result"


def test_split_sub_keeps_header_and_queue_blocks() -> None:
    header, blocks = run_all.split_sub(MERGE_SUB)
    assert header == ["universe = vanilla", "executable = /x", ""]
    assert [(c, v) for c, v, _ in blocks] == [("orig", "")]
    assert blocks[0][2][-1] == "queue"


def test_wait_submits_the_deferred_merge_once(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path)
    write_result(out, "gate", "orig-c0", [10.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    running = {(7, 1): (2, "")}
    collect(out, query=lambda clusters: running, deadline_minutes=1)
    assert calls == []
    write_result(out, "gate", "orig-c1", [30.0])
    _, rows, _ = collect(out, query=lambda clusters: {})
    assert len(calls) == 1
    (row,) = rows
    assert (row.verdict, row.wall_seconds) == ("PASS", 35.0)  # slowest chunk + merge
    assert row.note == "2 chunks: slowest 30 s + merge 5 s"
    collect(out, query=lambda clusters: {})
    assert len(calls) == 1  # not submitted again
    state = submitted(out)
    assert state["merge_clusters"] == [8] and state["skipped"] == []


def test_merge_deferred_by_the_deadline_only(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path)
    for chunk in CHUNKS:
        write_result(out, "gate", chunk, [10.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    _, rows, _ = collect(out, query=lambda clusters: {}, deadline_minutes=0)
    assert calls == []
    assert rows[0].note == "deadline reached before the merge job was submitted"
    _, rows, _ = collect(out, query=lambda clusters: {})
    assert len(calls) == 1 and rows[0].verdict == "PASS"


def test_truncated_summary_gives_error_row_and_report(tmp_path: Path) -> None:
    out = make_two_phase(tmp_path, merge_sub=False)
    (out / "gate" / "orig").mkdir(parents=True)
    (out / "gate" / "orig" / "summary.json").write_text('{"cases": [')
    _, rows, report_ok = collect(out, query=lambda clusters: {})
    assert report_ok and rows[0].verdict == "ERROR"
    assert (out / "verdicts.csv").is_file()


def test_camera_chunk_without_data_is_not_merged(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path)
    merge_case = json.loads((out / "cases" / "orig.json").read_text())
    merge_case["commands"][0]["argv"][3] = "obdeect_validation.adapters.camera_chunks"
    (out / "cases" / "orig.json").write_text(json.dumps(merge_case))
    write_result(out, "gate", "orig-c0", [10.0])
    write_result(out, "gate", "orig-c1", [30.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    _, rows, _ = collect(out, query=lambda clusters: {})
    assert calls == []
    assert rows[0].note == (
        "chunk jobs not usable, merge not submitted: "
        "orig-c0: chunk_data.npz missing; orig-c1: chunk_data.npz missing"
    )
    for chunk in ("orig-c0", "orig-c1"):
        # the runner writes it in the case directory, below the job's output directory
        (out / "gate" / chunk / chunk).mkdir()
        (out / "gate" / chunk / chunk / "chunk_data.npz").write_bytes(b"")
    collect(out, query=lambda clusters: {})
    assert len(calls) == 1
