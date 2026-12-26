"""run_all.py two-phase flow: chunk jobs, then merge jobs of chunked cases (mocked condor, no HTCondor)."""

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

from test_htcondor_run_all import FakeClock, write_result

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
    suite = tmp_path / "suite.json"
    suite.write_text(
        json.dumps(
            {
                "id": "demo",
                "cases": [
                    {
                        "id": "orig",
                        "commands": [{"name": "x", "argv": ["true"]}],
                        "metrics": [],
                    }
                ],
            }
        )
    )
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


def collect(out: Path, query, deadline_minutes: float = 60):
    clock = FakeClock()
    return run_all.wait_and_collect(
        out,
        deadline_minutes=deadline_minutes,
        poll_seconds=30,
        start=0.0,
        query=query,
        history=lambda cluster: {},
        clock=clock,
        sleep=clock.sleep,
        log=lambda msg: None,
        report_runner=lambda argv: 0,
    )


def test_chunks_done_then_merge_submitted(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path)
    for chunk in CHUNKS:
        write_result(out, "gate", chunk, [10.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    rows, report_ok = collect(out, query=lambda clusters: {})
    assert report_ok
    # only the merge subset of merge.sub is submitted, after the chunk phase
    assert len(calls) == 1
    subset = out / "merge-submitted.sub"
    assert calls[0] == ["condor_submit", str(subset)]
    assert run_all.read_jobs(subset) == [("orig", "")]
    state = json.loads((out / "submitted.json").read_text())
    assert state["phase"] == "merge"
    assert state["chunk_clusters"] == [7]
    assert state["merge_clusters"] == [8]
    assert state["clusters"] == [7, 8]
    assert {"cluster": 8, "proc": 0, "case": "orig", "variant": ""} in state["jobs"]
    assert [(r.case, r.verdict, r.missing) for r in rows] == [("orig", "PASS", False)]


def test_chunk_failure_skips_merge_and_reports_error(
    tmp_path: Path, monkeypatch
) -> None:
    out = make_two_phase(tmp_path)
    write_result(out, "gate", "orig-c0", [10.0])
    write_result(out, "gate", "orig-c1", [10.0], status="ERROR")
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls, merge_result=False)
    rows, _ = collect(out, query=lambda clusters: {})
    assert calls == []  # no merge job submitted
    (row,) = rows
    assert (row.case, row.verdict, row.missing) == ("orig", "ERROR", True)
    assert row.note == "chunk jobs not usable, merge not submitted: orig-c1: ERROR"
    state = json.loads((out / "submitted.json").read_text())
    assert state["merge_clusters"] == []
    assert state["skipped"] == [
        {
            "case": "orig",
            "variant": "",
            "note": "chunk jobs not usable, merge not submitted: orig-c1: ERROR",
        }
    ]


def test_chunk_still_queued_at_deadline_skips_merge(
    tmp_path: Path, monkeypatch
) -> None:
    out = make_two_phase(tmp_path)
    write_result(out, "gate", "orig-c0", [10.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls, merge_result=False)
    running = {(7, 0): (2, ""), (7, 1): (1, "")}
    rows, _ = collect(out, query=lambda clusters: running, deadline_minutes=2)
    assert calls == []
    assert rows[0].verdict == "ERROR"
    assert (
        rows[0].note == "chunk jobs not usable, merge not submitted: orig-c1: no result"
    )


def test_no_merge_sub_is_single_phase(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path, merge_sub=False)
    for chunk in CHUNKS:
        write_result(out, "gate", chunk, [10.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    rows, _ = collect(out, query=lambda clusters: {})
    assert calls == []  # nothing else is submitted
    state = json.loads((out / "submitted.json").read_text())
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
    rows, _ = collect(out, query=lambda clusters: {})
    assert len(calls) == 1
    (row,) = rows
    assert (row.verdict, row.wall_seconds) == ("PASS", 35.0)  # slowest chunk + merge
    assert row.note == "2 chunks: slowest 30 s + merge 5 s"
    collect(out, query=lambda clusters: {})
    assert len(calls) == 1  # not submitted again
    state = json.loads((out / "submitted.json").read_text())
    assert state["merge_clusters"] == [8] and state["skipped"] == []


def test_merge_deferred_by_the_deadline_only(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path)
    for chunk in CHUNKS:
        write_result(out, "gate", chunk, [10.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    rows, _ = collect(out, query=lambda clusters: {}, deadline_minutes=0)
    assert calls == []
    assert rows[0].note == "deadline reached before the merge job was submitted"
    rows, _ = collect(out, query=lambda clusters: {})
    assert len(calls) == 1 and rows[0].verdict == "PASS"


def test_truncated_summary_gives_error_row_and_report(tmp_path: Path) -> None:
    out = make_two_phase(tmp_path, merge_sub=False)
    (out / "gate" / "orig").mkdir(parents=True)
    (out / "gate" / "orig" / "summary.json").write_text('{"cases": [')
    rows, report_ok = collect(out, query=lambda clusters: {})
    assert report_ok and rows[0].verdict == "ERROR"
    assert (out / "verdicts.csv").is_file()


def test_blocked_chunk_is_not_merged(tmp_path: Path, monkeypatch) -> None:
    # A chunk that exits 0 but wrote candidate_pipeline_complete 0 is BLOCKED: no merge job.
    out = make_two_phase(tmp_path)
    write_result(out, "gate", "orig-c0", [10.0], status="BLOCKED")
    write_result(out, "gate", "orig-c1", [30.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    rows, _ = collect(out, query=lambda clusters: {})
    assert calls == []
    assert rows[0].verdict == "ERROR" and rows[0].missing
    assert rows[0].note == (
        "chunk jobs not usable, merge not submitted: orig-c0: BLOCKED"
    )


def test_camera_chunk_without_data_is_not_merged(tmp_path: Path, monkeypatch) -> None:
    out = make_two_phase(tmp_path)
    merge_case = json.loads((out / "cases" / "orig.json").read_text())
    merge_case["commands"][0]["argv"][3] = "obdeect_validation.adapters.camera_chunks"
    (out / "cases" / "orig.json").write_text(json.dumps(merge_case))
    write_result(out, "gate", "orig-c0", [10.0])
    write_result(out, "gate", "orig-c1", [30.0])
    calls: list[list[str]] = []
    fake_condor(monkeypatch, out, calls)
    rows, _ = collect(out, query=lambda clusters: {})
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
