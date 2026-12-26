#!/usr/bin/env python3
"""One command for a suite on HTCondor: submit the per-case jobs, wait, merge and report.

Usage: python3 containers/htcondor/run_all.py run --suite suites/X.json --sif S.sif --models M
           --output DIR [--variants null injection] [--reference DIR] [--corsika-data DIR]
           [--max-hours 5] [--deadline-minutes 60] [--poll-seconds 30]
       python3 containers/htcondor/run_all.py wait DIR [--deadline-minutes 60] [--poll-seconds 30]

run: make_case_jobs.py writes DIR/cases.sub (cases without a verdict only; chunk jobs of chunked cases)
and, for chunked cases, DIR/merge.sub. Phase 1: condor_submit submits cases.sub and the chunk jobs are
waited for. Phase 2 (only if merge.sub exists): a merge job is submitted only if all its chunk jobs left a usable
result (a verdict, not ERROR or BLOCKED; the per-event data of camera chunks); otherwise its case gets
ERROR ("chunk jobs not usable, merge not submitted: ..." with the reason of each chunk). The submitted
merge jobs are waited for.
Merge jobs not submitted (chunks missing or deadline passed) are considered again by every wait.
DIR/submitted.json records the phase, the chunk and merge cluster ids and every job. The deadline
(--deadline-minutes) is measured from the start of run and covers both phases.
wait: resumes from DIR/submitted.json in either phase and waits for the jobs (jobs are not removed).
Every case of the suite then gets a row: its one-case verdict and wall time (chunked cases: slowest
chunk plus merge), or ERROR with the reason
(missing result, held, removed, still queued at the deadline). The one-case results of each variant
are merged (scripts/merge_runs.py) into DIR/run, DIR/null-run, DIR/injection-run, and
scripts/collect_report.py --elements writes DIR/report. Rows are also written to DIR/verdicts.csv.
Exit status: 0 if every case has a result and the report was written, 1 otherwise.
Do not run again into the same DIR while its jobs are still queued: the generator would submit them twice.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import merge_runs
import timing_table

from obdeect_validation.runner import _overall, _safe_id, load_suite

DEFAULT_DEADLINE_MINUTES = 60.0
DEFAULT_POLL_SECONDS = 30.0
MERGED = {"gate": "run", "null": "null-run", "injection": "injection-run"}
# HTCondor JobStatus values
JOB_STATES = {
    1: "idle",
    2: "running",
    3: "removed",
    4: "completed",
    5: "held",
    6: "transferring output",
    7: "suspended",
}
HELD, REMOVED = 5, 3
STATE_FILE = "submitted.json"
ROWS_FILE = "verdicts.csv"
MERGE_SUB = "merge.sub"  # written by make_case_jobs.py: merge jobs of chunked cases
MERGE_SUBMIT_SUB = "merge-submitted.sub"  # the subset of merge.sub that was submitted
OK_STATUSES = ("PASS", "FAIL", "UNDERPOWERED", "RECORDED")  # a chunk job with a verdict

Snapshot = dict[
    tuple[int, int], tuple[int, str]
]  # (cluster, proc) -> (JobStatus, reason)


@dataclass(frozen=True)
class Row:
    variant: str
    case: str
    verdict: str
    wall_seconds: float | None
    note: str
    missing: bool = False  # no one-case result: counted as ERROR


def parse_submit(output: str) -> list[int]:
    """Cluster ids from condor_submit output ("N job(s) submitted to cluster C.")."""
    clusters = [int(c) for c in re.findall(r"submitted to cluster (\d+)", output)]
    if not clusters:
        raise RuntimeError(f"condor_submit printed no cluster id: {output!r}")
    return clusters


def read_jobs(sub: Path) -> list[tuple[str, str]]:
    """(case id, variant or "") of each queue statement of a cases.sub; job i is proc i."""
    jobs: list[tuple[str, str]] = []
    case: str | None = None
    variant = ""
    for line in sub.read_text(encoding="utf-8").splitlines():
        key, _, value = line.partition("=")
        key, value = key.strip(), value.strip()
        if key == "case":
            case = value
        elif key == "variant":
            variant = value
        elif line.strip() == "queue" and case is not None:
            jobs.append((case, variant))
    return jobs


def _parse_af(text: str) -> Snapshot:
    """Parse condor_q/condor_history -af:t output: ClusterId, ProcId, JobStatus, reason (tab separated)."""
    snapshot: Snapshot = {}
    for line in text.splitlines():
        fields = line.split("\t")
        if len(fields) < 3:
            continue
        try:
            key = (int(fields[0]), int(fields[1]))
            status = int(fields[2])
        except ValueError:
            continue
        snapshot[key] = (status, fields[3] if len(fields) > 3 else "")
    return snapshot


def condor_q(clusters: list[int]) -> Snapshot | None:
    """Jobs of the clusters still in the queue; None if condor_q fails."""
    constraint = " || ".join(f"ClusterId == {c}" for c in clusters)
    try:
        done = subprocess.run(
            [
                "condor_q",
                "-constraint",
                constraint,
                "-af:t",
                "ClusterId",
                "ProcId",
                "JobStatus",
                "HoldReason",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
    except OSError:
        return None
    return _parse_af(done.stdout) if done.returncode == 0 else None


def condor_history(cluster: int) -> Snapshot | None:
    """Jobs of a cluster that left the queue (JobStatus and RemoveReason); None if the query fails."""
    try:
        done = subprocess.run(
            [
                "condor_history",
                "-constraint",
                f"ClusterId == {cluster}",
                "-af:t",
                "ClusterId",
                "ProcId",
                "JobStatus",
                "RemoveReason",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
    except OSError:
        return None
    return _parse_af(done.stdout) if done.returncode == 0 else None


def wait_for_jobs(
    clusters: list[int],
    deadline_at: float,
    poll_seconds: float,
    query: Callable[[list[int]], Snapshot | None],
    clock: Callable[[], float],
    sleep: Callable[[float], None],
    log: Callable[[str], None],
) -> Snapshot | None:
    """Poll until no job of the clusters is queued (returns {}), or until the deadline.

    Returns the last successful snapshot (non-empty at the deadline), or None if no query succeeded.
    A failed query is retried: an empty answer is only trusted when condor_q succeeded.
    """
    if not clusters:
        return {}
    last: Snapshot | None = None
    while True:
        snapshot = query(clusters)
        if snapshot is not None:
            last = snapshot
            if not snapshot:
                return snapshot
        remaining = deadline_at - clock()
        if remaining <= 0:
            return last
        count = "?" if last is None else str(len(last))
        log(f"{count} job(s) still queued; {remaining / 60:.1f} min to the deadline")
        sleep(min(poll_seconds, remaining))


def _missing_note(
    key: tuple[int, int],
    snapshot: Snapshot | None,
    history: Callable[[int], Snapshot | None],
    cache: dict[int, Snapshot | None],
) -> str:
    if snapshot is None:
        return "queue status unknown (condor_q failed)"
    if key in snapshot:
        status, reason = snapshot[key]
        if status == HELD:
            return f"held: {reason}"
        return f"{JOB_STATES.get(status, status)} at deadline"
    cluster = key[0]
    if cluster not in cache:
        cache[cluster] = history(cluster)
    left = cache[cluster]
    if left is None:
        return "left the queue without a result (condor_history failed)"
    if key in left and left[key][0] == REMOVED:
        return f"removed: {left[key][1]}"
    return "missing: left the queue without a result"


def case_timing(
    out: Path, variant: str, case_id: str, entry: dict
) -> tuple[float | None, str]:
    """Wall time and note of a case with a result.

    A chunked case ran its chunk jobs in parallel, then the merge: the slowest chunk plus the merge
    (queue time excluded). The time is unknown (None) if a chunk has no step durations.
    """
    own = timing_table.wall_seconds(entry)
    chunk_ids = required_chunks(out, case_id)
    if not chunk_ids:
        return own, ""
    walls = []
    for chunk_id in chunk_ids:
        chunk = timing_table.load_case_entry(out / variant / _safe_id(chunk_id))
        wall = None if chunk is None else timing_table.wall_seconds(chunk)
        if wall is None:
            return None, f"no timing of chunk {chunk_id}"
        walls.append(wall)
    if own is None:
        return None, "no timing of the merge"
    slowest = max(walls)
    note = f"{len(walls)} chunks: slowest {slowest:.0f} s + merge {own:.0f} s"
    return round(slowest + own, 1), note


def classify(
    out: Path,
    state: dict,
    snapshot: Snapshot | None,
    history: Callable[[int], Snapshot | None],
) -> list[Row]:
    """One row per case and requested variant: the one-case verdict, or ERROR with the reason."""
    job_keys = {
        (j["case"], j["variant"]): (j["cluster"], j["proc"]) for j in state["jobs"]
    }
    skipped = {(s["case"], s["variant"]): s["note"] for s in state.get("skipped", [])}
    suite_cases = load_suite(Path(state["suite"]))["cases"]
    cache: dict[int, Snapshot | None] = {}
    rows: list[Row] = []
    for variant in state["variants"]:
        for case in suite_cases:
            if variant != "gate" and not (case.get("variants") or {}).get(variant):
                continue  # the case defines no such variant (as in make_case_jobs)
            run_dir = out / variant / _safe_id(case["id"])
            entry = timing_table.load_case_entry(run_dir)
            if entry is not None:
                wall, note = case_timing(out, variant, case["id"], entry)
                rows.append(
                    Row(variant, case["id"], str(entry.get("status", "")), wall, note)
                )
                continue
            # make_case_jobs writes an empty variant for the gate variant
            job_variant = "" if variant == "gate" else variant
            key = job_keys.get((case["id"], job_variant))
            if (case["id"], job_variant) in skipped:
                note = skipped[(case["id"], job_variant)]
            elif key is None:
                note = "no job submitted and no result"
            else:
                note = _missing_note(key, snapshot, history, cache)
            rows.append(Row(variant, case["id"], "ERROR", None, note, missing=True))
    return rows


def collect_reports(
    out: Path,
    state: dict,
    report_runner: Callable[[list[str]], int] | None = None,
) -> bool:
    """Merge the one-case results of each variant and run collect_report.py --elements. True on success."""
    container = out / "container.json"
    variants = state["variants"]
    for variant in variants:
        (out / variant).mkdir(parents=True, exist_ok=True)
        merge_runs.merge(
            out / variant,
            out / MERGED[variant],
            Path(state["suite"]),
            container if container.is_file() else None,
        )
    argv = [
        sys.executable,
        str(ROOT / "scripts" / "collect_report.py"),
        "--elements",
        str(out / MERGED["gate"]),
        str(out / "report"),
    ]
    for variant, flag in (("null", "--null-run"), ("injection", "--injection-run")):
        if variant in variants:
            argv += [flag, str(out / MERGED[variant])]
    runner = report_runner or run_report
    return runner(argv) == 0


def run_report(argv: list[str]) -> int:
    return subprocess.run(argv, check=False).returncode


def condor_submit(sub: Path) -> list[int]:
    """Submit a .sub file; the cluster id it was given (exactly one)."""
    done = subprocess.run(
        ["condor_submit", str(sub)],
        capture_output=True,
        text=True,
        check=True,
    )
    print(done.stdout, end="")
    clusters = parse_submit(done.stdout)
    if len(clusters) != 1:
        raise RuntimeError(f"expected one cluster from {sub}, got {clusters}")
    return clusters


def split_sub(text: str) -> tuple[list[str], list[tuple[str, str, list[str]]]]:
    """Header lines and the queue statements of a generated .sub file: (case, variant, lines)."""
    header: list[str] = []
    blocks: list[tuple[str, str, list[str]]] = []
    block: list[str] = []
    case: str | None = None
    variant = ""
    for line in text.splitlines():
        key, _, value = line.partition("=")
        key, value = key.strip(), value.strip()
        if not blocks and not block and key != "case":
            header.append(line)
            continue
        block.append(line)
        if key == "case":
            case = value
        elif key == "variant":
            variant = value
        elif line.strip() == "queue" and case is not None:
            blocks.append((case, variant, block))
            block, case, variant = [], None, ""
    return header, blocks


def required_chunks(out: Path, case_id: str) -> list[str]:
    """Chunk case ids of a chunked case, from its merge case (DIR/cases/<case>.json); [] otherwise."""
    path = out / "cases" / f"{case_id}.json"
    if not path.is_file():
        return []
    spec = json.loads(path.read_text(encoding="utf-8"))
    for command in spec.get("commands", []):
        if command.get("name") == "chunk-merge":
            # argv entries /chunks/<chunk id>/<safe chunk id>
            return [
                a.split("/")[2] for a in command["argv"] if a.startswith("/chunks/")
            ]
    return []


#: Merge module whose chunk jobs must have written their per-event data (CHUNK_DATA).
DATA_MERGE_MODULE = "obdeect_validation.adapters.camera_chunks"
CHUNK_DATA = "chunk_data.npz"


def requires_chunk_data(out: Path, case_id: str) -> bool:
    """True if the merge of a chunked case reads the per-event data of its chunks."""
    path = out / "cases" / f"{case_id}.json"
    spec = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
    return any(
        DATA_MERGE_MODULE in command.get("argv", [])
        for command in spec.get("commands", [])
        if command.get("name") == "chunk-merge"
    )


def chunk_problem(
    out: Path, variant_dir: str, chunk_id: str, needs_data: bool
) -> str | None:
    """Why the chunk job cannot be merged, or None if it left a usable result.

    Usable: a verdict (not ERROR/BLOCKED) and, for the merges that read it, the per-event data
    (chunk_data.npz) in the chunk's case directory. A blocked chunk (candidate_pipeline_complete 0)
    has no verdict and is not merged.
    """
    run_dir = out / variant_dir / _safe_id(chunk_id)
    entry = timing_table.load_case_entry(run_dir)
    if entry is None:
        return "no result"
    status = str(entry.get("status", ""))
    if status not in OK_STATUSES:
        reason = entry.get("reason") or entry.get("metric_error") or entry.get("error")
        return f"{status}" + (f" ({reason})" if reason else "")
    if needs_data and not (run_dir / _safe_id(chunk_id) / CHUNK_DATA).is_file():
        return f"{CHUNK_DATA} missing"
    return None


def submit_merges(
    out: Path,
    state: dict,
    deadline_at: float,
    clock: Callable[[], float],
    log: Callable[[str], None],
) -> None:
    """Phase 2: submit the merge jobs of DIR/merge.sub whose chunk jobs all have a verdict.

    A merge job with a missing chunk, or ready only after the deadline, is not submitted: its case
    gets an ERROR row with the reason, and a later call (run_all.py wait) considers it again. Merge
    jobs already submitted are left alone. Records the merge clusters and the skipped jobs in state
    and writes it.
    """
    state["phase"] = "merge"
    state.setdefault("merge_clusters", [])
    state["skipped"] = []
    submitted = {(j["case"], j["variant"]) for j in state["jobs"]}
    merge_sub = out / MERGE_SUB
    if merge_sub.is_file():
        header, blocks = split_sub(merge_sub.read_text(encoding="utf-8"))
        ready: list[tuple[str, str, list[str]]] = []
        for case, variant, lines in blocks:
            if (case, variant) in submitted:
                continue
            variant_dir = "gate" if variant == "" else variant
            chunk_ids = required_chunks(out, case)
            if not chunk_ids:
                raise RuntimeError(f"{case}: no chunk-merge command in its case file")
            needs_data = requires_chunk_data(out, case)
            problems = {
                c: chunk_problem(out, variant_dir, c, needs_data) for c in chunk_ids
            }
            problems = {c: p for c, p in problems.items() if p is not None}
            if problems:
                note = "chunk jobs not usable, merge not submitted: " + "; ".join(
                    f"{c}: {p}" for c, p in problems.items()
                )
            elif clock() >= deadline_at:
                note = "deadline reached before the merge job was submitted"
            else:
                ready.append((case, variant, lines))
                continue
            state["skipped"].append({"case": case, "variant": variant, "note": note})
            log(f"merge of {case} ({variant_dir}) not submitted: {note}")
        if ready:
            text = "\n".join(header + [ln for _, _, lines in ready for ln in lines])
            sub = out / MERGE_SUBMIT_SUB
            sub.write_text(text + "\n", encoding="utf-8")
            cluster = condor_submit(sub)
            state["merge_clusters"] = [*state["merge_clusters"], *cluster]
            state["clusters"] = [*state["clusters"], *cluster]
            state["jobs"] = [
                *state["jobs"],
                *(
                    {"cluster": cluster[0], "proc": i, "case": c, "variant": v}
                    for i, (c, v, _) in enumerate(ready)
                ),
            ]
            log(f"{len(ready)} merge job(s) submitted to cluster {cluster[0]}")
    write_state(out, state)


def wait_and_collect(
    out: Path,
    deadline_minutes: float,
    poll_seconds: float,
    start: float | None = None,
    *,
    query: Callable[[list[int]], Snapshot | None] | None = None,
    history: Callable[[int], Snapshot | None] | None = None,
    clock: Callable[[], float] = time.monotonic,
    sleep: Callable[[float], None] = time.sleep,
    log: Callable[[str], None] = print,
    report_runner: Callable[[list[str]], int] | None = None,
) -> tuple[list[Row], bool]:
    """Wait for the jobs recorded in DIR/submitted.json (until the deadline), then classify and collect.

    The deadline is start + deadline_minutes (start defaults to now). Returns the rows and whether the
    report was written.
    """
    state = json.loads((out / STATE_FILE).read_text(encoding="utf-8"))
    start = clock() if start is None else start
    deadline_at = start + deadline_minutes * 60
    query_fn = query or condor_q

    def wait(clusters: list[int]) -> Snapshot | None:
        return wait_for_jobs(
            clusters, deadline_at, poll_seconds, query_fn, clock, sleep, log
        )

    # a state file without "phase" is from before the two phases: all jobs are in "clusters"
    if "phase" in state:
        wait(state["chunk_clusters"])
        submit_merges(out, state, deadline_at, clock, log)
    snapshot = wait(state["clusters"])
    rows = classify(out, state, snapshot, history or condor_history)
    report_ok = collect_reports(out, state, report_runner)
    with (out / ROWS_FILE).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["variant", "case", "wall_seconds", "verdict", "note"])
        for row in rows:
            writer.writerow(
                [row.variant, row.case, row.wall_seconds, row.verdict, row.note]
            )
    return rows, report_ok


def format_table(rows: list[Row]) -> str:
    head = ["variant", "case", "wall_s", "verdict", "note"]
    body = [
        [
            r.variant,
            r.case,
            "-" if r.wall_seconds is None else f"{r.wall_seconds:.0f}",
            r.verdict,
            r.note,
        ]
        for r in rows
    ]
    widths = [max(len(str(c)) for c in col) for col in zip(head, *body, strict=True)]

    def fmt(cells: list[str]) -> str:
        return "  ".join(str(c).ljust(w) for c, w in zip(cells, widths)).rstrip()

    lines = [fmt(head), fmt(["-" * w for w in widths])]
    lines += [fmt(b) for b in body]
    return "\n".join(lines)


def write_state(out: Path, state: dict) -> None:
    (out / STATE_FILE).write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")


def report_outcome(rows: list[Row], report_ok: bool, out: Path) -> int:
    print(format_table(rows))
    missing = [r for r in rows if r.missing]
    print()
    print(f"overall: {_overall([{'status': r.verdict} for r in rows])}")
    print(f"cases without a result (ERROR): {len(missing)}")
    print(f"report: {'written' if report_ok else 'FAILED'} in {out / 'report'}")
    return 0 if not missing and report_ok else 1


def cmd_run(args: argparse.Namespace) -> int:
    start = time.monotonic()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    # written by make_case_jobs only when there are merge jobs: a leftover one must not be submitted
    (out / MERGE_SUB).unlink(missing_ok=True)
    (out / MERGE_SUBMIT_SUB).unlink(missing_ok=True)
    suite = args.suite.resolve()
    variants = ["gate", *dict.fromkeys(v for v in args.variants if v != "gate")]
    cmd = [
        sys.executable,
        str(HERE / "make_case_jobs.py"),
        "--suite",
        str(suite),
        "--sif",
        str(args.sif.resolve()),
        "--models",
        str(args.models.resolve()),
        "--output",
        str(out),
        "--variants",
        *variants,
        "--max-hours",
        str(args.max_hours),
    ]
    if args.reference:
        cmd += ["--reference", str(args.reference.resolve())]
    if args.corsika_data:
        cmd += ["--corsika-data", str(args.corsika_data.resolve())]
    subprocess.run(cmd, check=True)
    jobs = read_jobs(out / "cases.sub")
    clusters: list[int] = []
    records: list[dict] = []
    if jobs:
        clusters = condor_submit(out / "cases.sub")
        records = [
            {"cluster": clusters[0], "proc": i, "case": case, "variant": variant}
            for i, (case, variant) in enumerate(jobs)
        ]
    write_state(
        out,
        {
            "suite": str(suite),
            "variants": variants,
            "phase": "chunks",  # wait_and_collect submits merge.sub (if any) after these
            "chunk_clusters": clusters,
            "merge_clusters": [],
            "clusters": list(clusters),
            "jobs": records,
            "skipped": [],
        },
    )
    print(f"{len(records)} job(s) submitted to {clusters or 'no cluster'}")
    rows, report_ok = wait_and_collect(
        out, args.deadline_minutes, args.poll_seconds, start
    )
    return report_outcome(rows, report_ok, out)


def cmd_wait(args: argparse.Namespace) -> int:
    out = args.output.resolve()
    rows, report_ok = wait_and_collect(out, args.deadline_minutes, args.poll_seconds)
    return report_outcome(rows, report_ok, out)


def add_wait_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--deadline-minutes",
        type=float,
        default=DEFAULT_DEADLINE_MINUTES,
        help="stop waiting this long after the start (default 60)",
    )
    parser.add_argument(
        "--poll-seconds",
        type=float,
        default=DEFAULT_POLL_SECONDS,
        help="seconds between condor_q polls (default 30)",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="command", required=True)
    run_p = sub.add_parser("run", help="submit the suite's jobs, then wait and collect")
    run_p.add_argument("--suite", required=True, type=Path)
    run_p.add_argument("--sif", required=True, type=Path)
    run_p.add_argument("--models", required=True, type=Path)
    run_p.add_argument("--output", required=True, type=Path)
    run_p.add_argument(
        "--variants",
        nargs="*",
        default=[],
        choices=["null", "injection"],
        help="variants besides gate",
    )
    run_p.add_argument("--reference", type=Path, default=None)
    run_p.add_argument("--corsika-data", type=Path, default=None)
    run_p.add_argument("--max-hours", type=float, default=5.0)
    add_wait_options(run_p)
    run_p.set_defaults(func=cmd_run)
    wait_p = sub.add_parser(
        "wait", help="wait for the jobs of an earlier run, then collect"
    )
    wait_p.add_argument("output", type=Path)
    add_wait_options(wait_p)
    wait_p.set_defaults(func=cmd_wait)
    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
