#!/usr/bin/env python3
"""Write one HTCondor job per case (and variant) of a suite.

Usage: python3 containers/htcondor/make_case_jobs.py --suite suites/acceptance-container.json
       --sif IMAGE.sif --models DIR --output DIR [--variants gate null injection]
       [--max-hours 4] [--cpus 2] [--memory 8GB] [--corsika-data DIR] [--only ID ...] [--submit]

Every case is an independent job (cases of a suite share no state), so the wall time of a suite
is that of its slowest case. A job that runs longer than --max-hours is removed by HTCondor
(periodic_remove) and shows up as a missing result. Results: DIR/<gate|null|injection>/<case id>/.
Step timeouts: the per-case copies written to DIR/cases/ raise every case or step timeout of at
least --long-step-timeout-threshold seconds (default 1200) to at least --long-step-timeout seconds
(default 16200 = 4.5 h, below the 5 h job limit). Shorter timeouts (config and stream steps) are kept,
so hangs there are still reported as timeouts. Timeouts above the target are never lowered.
Collect them into one run directory with scripts/merge_runs.py. Cases that already have a result
in DIR are skipped (--force runs them again): resubmit after fixing a few failed cases and only
those run. No DAG: DAGMan cannot authenticate on the DESY pool.
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from obdeect_validation.runner import _safe_id, load_suite

VARIANT_DIRS = {"gate": None, "null": "null", "injection": "injection"}


def raise_long_timeouts(case: dict, floor: float, threshold: float) -> int:
    """Raise the case-level and command-level timeouts >= threshold (s) to at least floor (s).

    Returns the number of timeouts changed. Only the case copy used by the job is changed.
    """
    nodes = [case] + [c for c in case.get("commands", []) if isinstance(c, dict)]
    changed = 0
    for node in nodes:
        value = node.get("timeout")
        if (
            isinstance(value, (int, float))
            and not isinstance(value, bool)
            and threshold <= value < floor
        ):
            node["timeout"] = floor
            changed += 1
    return changed


def finished(result_dir: Path) -> bool:
    """True if the one-case run in result_dir ended with a verdict other than ERROR/BLOCKED."""
    summary = result_dir / "summary.json"
    if not summary.is_file():
        return False
    try:
        status = json.loads(summary.read_text(encoding="utf-8")).get("status")
    except OSError, ValueError:
        return False
    return status in ("PASS", "FAIL", "UNDERPOWERED", "RECORDED")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--suite", required=True, type=Path)
    ap.add_argument("--sif", required=True, type=Path)
    ap.add_argument("--models", required=True, type=Path)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--reference", type=Path, default=ROOT.parent / "sim_telarray")
    ap.add_argument("--corsika-data", type=Path, default=None)
    ap.add_argument(
        "--variants", nargs="+", default=["gate"], choices=sorted(VARIANT_DIRS)
    )
    ap.add_argument("--only", nargs="*", default=None, help="case ids (default: all)")
    ap.add_argument("--max-hours", type=float, default=5.0)
    ap.add_argument(
        "--long-step-timeout",
        type=float,
        default=16200.0,
        help="raise case/step timeouts >= the threshold to at least this many seconds (0 = off)",
    )
    ap.add_argument("--long-step-timeout-threshold", type=float, default=1200.0)
    ap.add_argument("--cpus", type=int, default=2)
    ap.add_argument("--memory", default="8GB")
    ap.add_argument("--disk", default="40GB")
    ap.add_argument(
        "--memory-rule",
        action="append",
        default=["camera.pixel-flat*=16GB", "camera.linearity*=16GB"],
        metavar="PATTERN=MEMORY",
        help="memory for cases whose id matches the glob (repeatable; first match wins)",
    )
    ap.add_argument(
        "--force", action="store_true", help="also run cases that have a result"
    )
    ap.add_argument("--submit", action="store_true")
    args = ap.parse_args()

    out = args.output.resolve()
    cases = load_suite(args.suite.resolve())["cases"]
    if args.only:
        wanted = set(args.only)
        unknown = wanted - {c["id"] for c in cases}
        if unknown:
            raise SystemExit(f"not in the suite: {sorted(unknown)}")
        cases = [c for c in cases if c["id"] in wanted]
    raised = 0
    if args.long_step_timeout > 0:
        for case in cases:
            raised += raise_long_timeouts(
                case, args.long_step_timeout, args.long_step_timeout_threshold
            )
    print(f"raised {raised} long timeouts to at least {args.long_step_timeout:g} s")
    (out / "cases").mkdir(parents=True, exist_ok=True)
    (out / "logs").mkdir(exist_ok=True)
    jobs = []
    for case in cases:
        (out / "cases" / f"{case['id']}.json").write_text(
            json.dumps(case, indent=1) + "\n"
        )
        for variant in args.variants:
            if variant != "gate" and not (case.get("variants") or {}).get(variant):
                continue  # the case defines no such variant
            result = out / variant / _safe_id(case["id"])
            if not args.force and finished(result):
                continue
            memory = next(
                (
                    m
                    for pattern, _, m in (r.partition("=") for r in args.memory_rule)
                    if fnmatch.fnmatch(case["id"], pattern)
                ),
                args.memory,
            )
            jobs.append((case["id"], "" if variant == "gate" else variant, memory))
    # container.json for the merged run: image, reference commits (read from the SIF)
    info = {"image": str(args.sif.resolve())}
    for key, name in (
        ("sim_telarray_commit", "REFERENCE_COMMIT"),
        ("obdeect_commit", "OBDEECT_COMMIT"),
    ):
        done = subprocess.run(
            ["apptainer", "exec", str(args.sif), "cat", f"/opt/mode3/{name}"],
            capture_output=True,
            text=True,
            check=False,
        )
        info[key] = done.stdout.strip() if done.returncode == 0 else "unknown"
    (out / "container.json").write_text(json.dumps(info, indent=2) + "\n")
    script = out / "case_job.sh"
    text = Path(__file__).with_name("case_job.sh").read_text()
    # Not rewritten when unchanged: a running job holds the file open ("Text file busy").
    if not script.is_file() or script.read_text() != text:
        script.write_text(text)
    script.chmod(0o755)
    env = (
        f"SIF={args.sif.resolve()} VALIDATION={ROOT} REFERENCE={args.reference.resolve()} "
        f"MODELS={args.models.resolve()} OUT={out} CASEDIR={out}/cases"
        + (f" CORSIKA_DATA={args.corsika_data.resolve()}" if args.corsika_data else "")
    )
    seconds = int(args.max_hours * 3600)
    lines = [
        "universe = vanilla",
        f"executable = {script}",
        "arguments = $(case) $(variant)",
        f'environment = "{env}"',
        f"request_cpus = {args.cpus}",
        "request_memory = $(mem)",
        f"request_disk = {args.disk}",
        f"output = {out}/logs/$(case)-$(variant).out",
        f"error = {out}/logs/$(case)-$(variant).err",
        f"log = {out}/logs/$(case)-$(variant).log",
        "should_transfer_files = NO",
        f"+MaxRuntimeHours = {max(1, int(args.max_hours + 0.999))}",
        f"periodic_remove = (JobStatus == 2) && ((time() - EnteredCurrentStatus) > {seconds})",
        "",
    ]
    for case_id, variant, memory in jobs:
        lines += [
            f"case = {case_id}",
            f"variant = {variant}",
            f"mem = {memory}",
            "queue",
            "",
        ]
    sub = out / "cases.sub"
    sub.write_text("\n".join(lines))
    print(
        f"{len(jobs)} jobs of {len(cases)} cases (variants: {', '.join(args.variants)}) in {sub}"
    )
    if args.submit and jobs:
        subprocess.run(["condor_submit", str(sub)], check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
