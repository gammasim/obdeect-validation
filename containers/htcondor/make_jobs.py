#!/usr/bin/env python3
"""Write HTCondor jobs for validation cases that need more statistics than a local run.

Usage: python3 containers/htcondor/make_jobs.py --sif IMAGE.sif --output DIR [--events N]
       [--chunks K] [--cpus N] --models DIR [--corsika-data DIR] [--submit]

--chunks K splits each case into K independent runs of events/K events (different seeds, small
memory: the obdeect camera run keeps all events of a point in memory) and a merge job per case
(trigger_bias_merge adds the counts; the merge case has the metrics of the original case). The
jobs.sub (K = 1) or chunks.sub, then merge.sub after the chunks have finished (no DAG: DAGMan
cannot authenticate on the DESY pool).

For each case in JOBS a copy with a larger ``--events`` value is written to DIR/cases/, with the
placeholder ``{validation}`` etc. left to the runner. DIR also gets ``jobs.sub`` and ``job.sh``.
Each job runs ``obdeect-validate run --case`` in the SIF (apptainer) and writes to
DIR/results/<case id>/. Statistics are set by the ``--events`` argument of the bias-curve run;
cases whose statistics are not a case-file value are listed in README.md (HTCondor section).
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
import sys

sys.path.insert(0, str(ROOT / "src"))
from obdeect_validation.runner import load_case_file

# (case file, case id) with an ``--events`` argument; ~1e5 events per threshold for 1 % rates.
JOBS = [
    ("cases/lst/trg-bias-curve-lstn01.json", "lst.trg.bias-curve-lstn01-long"),
    (
        "cases/flashcam/flashcam.trg.bias-curve-msts02.json",
        "flashcam.trg.bias-curve-msts02",
    ),
    (
        "cases/nectarcam/nectarcam.trg.bias-curve-mstn02.json",
        "nectarcam.trg.bias-curve-mstn02",
    ),
    ("cases/sst/sst.trg.bias-curve-ssts01.json", "sst.trg.bias-curve-ssts01"),
]


def scaled_case(
    file: str, case_id: str, events: int, cpus: int, seed: int | None = None
) -> dict:
    """The expanded case with ``--events`` and ``--workers`` replaced in the bias-curve command."""
    case = next(c for c in load_case_file(ROOT / file) if c["id"] == case_id)
    done = 0
    for command in case["commands"]:
        argv = command["argv"]
        if "--events" in argv:
            argv[argv.index("--events") + 1] = str(events)
            done += 1
            if seed is not None:
                if "--seed" in argv:
                    argv[argv.index("--seed") + 1] = str(seed)
                else:
                    argv += ["--seed", str(seed)]
            if "--workers" in argv:
                argv[argv.index("--workers") + 1] = str(cpus)
            command["timeout"] = 7 * 86400
    if done != 1:
        raise SystemExit(f"{case_id}: expected one --events argument, found {done}")
    case["timeout"] = 7 * 86400
    return case


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument(
        "--sif",
        required=True,
        type=Path,
        help="apptainer image of obdeect-validation:mode3",
    )
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--events", type=int, default=100000)
    ap.add_argument("--cpus", type=int, default=8)
    ap.add_argument(
        "--chunks", type=int, default=1, help="independent runs per case (merged)"
    )
    ap.add_argument(
        "--max-hours",
        type=float,
        default=5.0,
        help="wall-time limit of every job (hours); a longer job is removed by HTCondor",
    )
    ap.add_argument("--seed-base", type=int, default=1000)
    ap.add_argument(
        "--models",
        required=True,
        type=Path,
        help="released simulation-models checkout (8.0.0)",
    )
    ap.add_argument(
        "--reference",
        type=Path,
        default=ROOT.parent / "sim_telarray",
        help="sim_telarray checkout",
    )
    ap.add_argument("--corsika-data", type=Path, default=None)
    ap.add_argument(
        "--case",
        action="append",
        default=None,
        metavar="FILE:ID",
        help="case file (absolute or relative to the repository) and the job id; repeatable; "
        "replaces the built-in list",
    )
    ap.add_argument("--submit", action="store_true", help="run condor_submit")
    args = ap.parse_args()

    out = args.output.resolve()
    (out / "cases").mkdir(parents=True, exist_ok=True)
    (out / "logs").mkdir(exist_ok=True)
    chunks = max(1, args.chunks)
    # (job name, case id) of every run job; per case also the merge case when chunks > 1
    runs: dict[str, list[str]] = {}
    jobs = [tuple(item.rsplit(":", 1)) for item in args.case] if args.case else JOBS
    for file, case_id in jobs:
        if chunks == 1:
            case = scaled_case(file, case_id, args.events, args.cpus)
            (out / "cases" / f"{case_id}.json").write_text(
                json.dumps(case, indent=1) + "\n"
            )
            runs[case_id] = [case_id]
            continue
        ids = []
        for k in range(chunks):
            chunk_id = f"{case_id}-c{k}"
            case = scaled_case(
                file,
                chunk_id and case_id,
                args.events // chunks,
                args.cpus,
                args.seed_base + k,
            )
            case["id"] = chunk_id
            (out / "cases" / f"{chunk_id}.json").write_text(
                json.dumps(case, indent=1) + "\n"
            )
            ids.append(chunk_id)
        runs[case_id] = ids
        original = next(c for c in load_case_file(ROOT / file) if c["id"] == case_id)
        merge_case = {
            "id": case_id,
            "name": f"{original.get('name', case_id)} (merged {chunks} chunks of {args.events // chunks} events)",
            "requires": ["python3"],
            "timeout": 3600,
            "commands": [
                {
                    "name": "merge-chunks",
                    "argv": [
                        "{python}",
                        "-m",
                        "obdeect_validation.adapters.trigger_bias_merge",
                        "--chunks",
                    ]
                    + [f"/chunks/{i}/{i}" for i in ids],
                    "timeout": 3600,
                }
            ],
            "metrics": original["metrics"],
        }
        (out / "cases" / f"{case_id}.merge.json").write_text(
            json.dumps(merge_case, indent=1) + "\n"
        )
    for script in ("job.sh", "merge.sh"):
        shutil.copy(Path(__file__).with_name(script), out / script)
        (out / script).chmod(0o755)
    env = (
        f"SIF={args.sif.resolve()} VALIDATION={ROOT} REFERENCE={args.reference.resolve()} "
        f"MODELS={args.models.resolve()} OUT={out}/results CASEDIR={out}/cases"
        + (f" CORSIKA_DATA={args.corsika_data.resolve()}" if args.corsika_data else "")
    )
    # Chunks are small (the obdeect camera run holds all events of a point in memory).
    memory = "32GB" if chunks == 1 else "8GB"

    def submit_text(executable: str, cpus: int, mem: str, queue: str = "") -> str:
        return "\n".join(
            [
                "universe = vanilla",
                f"executable = {out}/{executable}",
                "arguments = $(case)",
                f'environment = "{env}"',
                f"request_cpus = {cpus}",
                f"request_memory = {mem}",
                "request_disk = 100GB",
                f"output = {out}/logs/$(case).out",
                f"error = {out}/logs/$(case).err",
                f"log = {out}/logs/$(case).log",
                "should_transfer_files = NO",
                f"+MaxRuntimeHours = {args.max_hours:g}",
                (
                    "periodic_remove = (JobStatus == 2) && "
                    f"((time() - EnteredCurrentStatus) > {int(args.max_hours * 3600)})"
                ),
                queue,
            ]
        )

    if chunks == 1:
        text = submit_text("job.sh", args.cpus, memory) + "\n"
        text += "".join(f"case = {c}\nqueue\n" for c in runs)
        (out / "jobs.sub").write_text(text)
        target = out / "jobs.sub"
        print(f"wrote {len(runs)} jobs to {target}")
    else:
        # No DAG: DAGMan has no Kerberos credential on the DESY pool and cannot submit jobs.
        # Two plain submit files: chunks.sub now, merge.sub after all chunks have finished.
        all_ids = [i for ids in runs.values() for i in ids]
        (out / "chunks.sub").write_text(
            submit_text("job.sh", args.cpus, memory)
            + "\n"
            + "".join(f"case = {i}\nqueue\n" for i in all_ids)
        )
        (out / "merge.sub").write_text(
            submit_text("merge.sh", 1, "4GB")
            + "\n"
            + "".join(f"case = {c}\nqueue\n" for c in runs)
        )
        target = out / "chunks.sub"
        print(
            f"wrote {len(all_ids)} chunk jobs ({target}) and {len(runs)} merge jobs ({out}/merge.sub)"
        )
    if args.submit:
        subprocess.run(["condor_submit", str(target)], check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
