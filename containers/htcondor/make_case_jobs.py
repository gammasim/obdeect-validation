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
import copy
import fnmatch
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from obdeect_validation.runner import _safe_id, load_suite

VARIANT_DIRS = {"gate": None, "null": "null", "injection": "injection"}
#: Adapter modules that can be chunked: the merge kind of camera_chunks, or "bias" (trigger_bias_merge).
CHUNKED_ADAPTERS = {
    "camera_pedestal": "pedestal",
    "camera_timing": "timing",
    "camera_flasher": "flasher",
    "camera_trigger": "trigger",
    "camera_stimuli:single-pe": "single-pe",
    "camera_stimuli:pixel-flat": "pixel-flat",
    "camera_stimuli:linearity": "linearity",
    "camera_stimuli:pedestal-nsb": "pedestal-nsb",
    "trigger_bias_run": "bias",
    "simtools_validate_optics": "optics",
    "shower_chain_params": "shower",
    "chain_optics": "chain",
}
SHOWER_KINDS = ("shower", "chain")
SHOWER_MERGE_MODULE = "obdeect_validation.adapters.shower_chunks"
SPLIT_MODULE = "obdeect_validation.adapters.iact_split"
SHOWER_CHUNK_INPUT = "chunk.iact"
SPLIT_TIMEOUT = 900
CHUNK_MERGE_MODULE = "obdeect_validation.adapters.camera_chunks"
BIAS_MERGE_MODULE = "obdeect_validation.adapters.trigger_bias_merge"
OPTICS_MODULE = "obdeect_validation.adapters.simtools_validate_optics"
MERGE_TIMEOUT = 1800
#: Variant keys kept in a chunk job: no detect, since a chunk job has no checks to detect with.
CHUNK_VARIANT_KEYS = ("expect", "description")
#: Variant keys kept in a merge job, which judges the injected error with its checks.
MERGE_VARIANT_KEYS = ("expect", "description", "detect")
#: Memory per job: PATTERN (glob on the case id) = request. No job may request more than 16 GB.
MEMORY_RULES = [
    "camera.pixel-flat*=16GB",
    "camera.linearity*=16GB",
    "camera.single-pe*=16GB",
    "cal.flasher.map-dish=16GB",
    "cal.flasher.map-element-*=16GB",
    "optics.scan-ssts*=16GB",
    "camera.pedestal-nsb-mstn*=16GB",
    "sst.camera.moon*=16GB",
    "sst.req.uv-fraction*=16GB",
    "sst.trg.turnon-image*=16GB",
]


def _argv_value(argv: list[str], flag: str) -> str | None:
    return argv[argv.index(flag) + 1] if flag in argv else None


def _set_argv(argv: list[str], flag: str, value: str) -> None:
    if flag in argv:
        argv[argv.index(flag) + 1] = value
    else:
        argv += [flag, value]


def _variants_for(case: dict, keys: tuple[str, ...], append_argv) -> dict:
    """Variant specs of a chunk or merge job: ``keys`` and the append_argv(spec) of its commands."""
    return {
        name: {k: spec[k] for k in keys if k in spec}
        | {"append_argv": append_argv(spec)}
        for name, spec in (case.get("variants") or {}).items()
    }


def _chunk_cases(case: dict, command: dict, count: int, note: str, edit) -> list[dict]:
    """The case once per chunk, without checks: the merge job evaluates the metrics.

    edit(commands, index, k) turns the adapter command commands[index] into that of chunk k.
    """
    chunks = []
    for k in range(count):
        chunk = copy.deepcopy({key: v for key, v in case.items() if key != "chunks"})
        chunk["id"] = f"{case['id']}-c{k}"
        chunk["name"] = (
            f"{case.get('name', case['id'])} (chunk {k + 1} of {count}{note})"
        )
        chunk["metrics"] = []
        variants = _variants_for(
            case, CHUNK_VARIANT_KEYS, lambda spec: spec.get("append_argv", {})
        )
        if variants:
            chunk["variants"] = variants
        else:
            chunk.pop("variants", None)
        names = [item["name"] for item in chunk["commands"]]
        edit(chunk["commands"], names.index(command["name"]), k)
        chunks.append(chunk)
    return chunks


def _chunk_dirs(chunks: list[dict]) -> list[str]:
    """Result directories of the chunk jobs: the variant directory is bound at /chunks."""
    return [f"/chunks/{c['id']}/{_safe_id(c['id'])}" for c in chunks]


def _merge_case(
    case: dict, label: str, argv: list[str], variant_argv=lambda spec: []
) -> dict:
    """The job with the case id that pools the chunk results and evaluates its metrics."""
    merge = {
        "id": case["id"],
        "name": f"{case.get('name', case['id'])} (merged {label})",
        "requires": ["python3"],
        "timeout": MERGE_TIMEOUT,
        "commands": [{"name": "chunk-merge", "argv": argv, "timeout": MERGE_TIMEOUT}],
        "metrics": case.get("metrics", []),
    }
    variants = _variants_for(
        case,
        MERGE_VARIANT_KEYS,
        lambda spec: {"chunk-merge": variant_argv(spec)},
    )
    if variants:
        merge["variants"] = variants
    return merge


def _expand_optics_chunks(
    case: dict, command: dict, count: int
) -> tuple[list[dict], dict]:
    """simtools_validate_optics: chunk k runs the items i with i % count == k (one item is one
    simtools run of one offset, see simtools_validate_optics.run_chunk).
    """

    def edit(commands, index, k):
        _set_argv(commands[index]["argv"], "--chunk", str(k))
        _set_argv(commands[index]["argv"], "--chunk-count", str(count))

    chunks = _chunk_cases(case, command, count, "", edit)
    argv = ["{python}", "-m", OPTICS_MODULE]
    for flag in ("--config", "--margins"):
        argv += [flag, _argv_value(command["argv"], flag)]
    argv += ["--merge-chunks", *_chunk_dirs(chunks)]
    # The merge applies the analysis-level flags (injection) of the adapter command.
    merge = _merge_case(
        case,
        f"{count} offset chunks",
        argv,
        lambda spec: list(spec.get("append_argv", {}).get(command["name"], [])),
    )
    return chunks, merge


def _expand_shower_chunks(
    case: dict, command: dict, count: int, kind: str
) -> tuple[list[dict], dict]:
    """Shower chains (shower_chain_params, chain_optics): chunk k runs the whole showers of byte
    range k of the CORSIKA input (iact_split, balanced by bytes), seeds offset by SEED_STEP * k.

    Each chunk job first writes its input (split-input); shower_chunks pools the partial data.
    The chunk jobs carry the analysis-level flags (null, injection); the merge takes none.
    """
    source = _argv_value(command["argv"], "--input")
    if source is None:
        raise SystemExit(f"{case['id']}: the adapter command has no --input")

    def edit(commands, index, k):
        _set_argv(commands[index]["argv"], "--input", SHOWER_CHUNK_INPUT)
        _set_argv(commands[index]["argv"], "--chunk-index", str(k))
        split = ["{python}", "-m", SPLIT_MODULE, "--input", source]
        split += ["--chunks", str(count), "--index", str(k)]
        split += ["--output", SHOWER_CHUNK_INPUT]
        commands.insert(
            index, {"name": "split-input", "argv": split, "timeout": SPLIT_TIMEOUT}
        )

    chunks = _chunk_cases(case, command, count, ", whole showers", edit)
    argv = ["{python}", "-m", SHOWER_MERGE_MODULE, "--kind", kind]
    argv += ["--chunks", *_chunk_dirs(chunks)]
    return chunks, _merge_case(case, f"{count} shower chunks", argv)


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


def expand_chunks(case: dict) -> tuple[list[dict], dict | None]:
    """Chunk jobs and the merge case of a case with a ``chunks`` definition.

    Chunk k is the case with ``events`` events and seed (case seed + SEED_STEP * k), id
    "<id>-c<k>". Returns ([case], None) for a case without chunks.
    """
    spec = case.get("chunks")
    if not spec:
        return [case], None
    from obdeect_validation.adapters import camera_chunks

    found = []
    for command in case["commands"]:
        name = (_argv_value(command["argv"], "-m") or "").rsplit(".", 1)[-1]
        with_mode = f"{name}:{_argv_value(command['argv'], '--mode')}"
        key = with_mode if with_mode in CHUNKED_ADAPTERS else name
        if key in CHUNKED_ADAPTERS:
            found.append((CHUNKED_ADAPTERS[key], command))
    if len(found) != 1:
        raise SystemExit(
            f"{case['id']}: a chunked case needs one chunkable adapter command"
        )
    kind, command = found[0]
    count = int(spec["count"])
    if kind == "optics":
        return _expand_optics_chunks(case, command, count)
    if kind in SHOWER_KINDS:
        return _expand_shower_chunks(case, command, count, kind)
    if _argv_value(command["argv"], "--events") is None:
        raise SystemExit(f"{case['id']}: the adapter command has no --events")
    base_seed = int(_argv_value(command["argv"], "--seed") or 1)
    events = int(spec["events"])

    def edit(commands, index, k):
        _set_argv(commands[index]["argv"], "--events", str(events))
        seed = base_seed + camera_chunks.SEED_STEP * k
        _set_argv(commands[index]["argv"], "--seed", str(seed))

    chunks = _chunk_cases(case, command, count, f", {events} events", edit)
    if kind == "bias":
        argv = ["{python}", "-m", BIAS_MERGE_MODULE, "--chunks", *_chunk_dirs(chunks)]
        for flag in ("--rate-margin", "--min-rate-hz"):  # analysis settings of the case
            argv += [flag, _argv_value(command["argv"], flag)]
    else:
        argv = ["{python}", "-m", CHUNK_MERGE_MODULE, "--kind", kind]
        argv += ["--chunks", *_chunk_dirs(chunks)]
    return chunks, _merge_case(case, f"{count} chunks of {events} events", argv)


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
        default=list(MEMORY_RULES),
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
    merge_jobs = []
    for original in cases:
        chunk_cases, merge_case = expand_chunks(original)
        for case in chunk_cases:
            (out / "cases" / f"{case['id']}.json").write_text(
                json.dumps(case, indent=1) + "\n"
            )
        if merge_case is not None:
            (out / "cases" / f"{original['id']}.json").write_text(
                json.dumps(merge_case, indent=1) + "\n"
            )
        for variant in args.variants:
            if variant != "gate" and not (original.get("variants") or {}).get(variant):
                continue  # the case defines no such variant
            memory = next(
                (
                    m
                    for pattern, _, m in (r.partition("=") for r in args.memory_rule)
                    if fnmatch.fnmatch(original["id"], pattern)
                ),
                args.memory,
            )
            variant_arg = "" if variant == "gate" else variant
            for case in chunk_cases:
                if args.force or not finished(out / variant / _safe_id(case["id"])):
                    jobs.append((case["id"], variant_arg, memory))
            if merge_case is not None and (
                args.force or not finished(out / variant / _safe_id(original["id"]))
            ):
                merge_jobs.append((original["id"], variant_arg, memory))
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
        f"MODELS={args.models.resolve()} OUT={out} CASEDIR={out}/cases THREADS={args.cpus}"
        + (f" CORSIKA_DATA={args.corsika_data.resolve()}" if args.corsika_data else "")
    )
    seconds = int(args.max_hours * 3600)
    header = [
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

    def queue_lines(items) -> list[str]:
        lines = []
        for case_id, variant, memory in items:
            lines += [
                f"case = {case_id}",
                f"variant = {variant}",
                f"mem = {memory}",
                "queue",
                "",
            ]
        return lines

    sub = out / "cases.sub"
    sub.write_text("\n".join(header + queue_lines(jobs)))
    print(
        f"{len(jobs)} jobs of {len(cases)} cases (variants: {', '.join(args.variants)}) in {sub}"
    )
    if merge_jobs:
        # Merge of the chunked cases: submit after all their chunk jobs have finished (no DAG).
        merge_sub = out / "merge.sub"
        merge_sub.write_text("\n".join(header + queue_lines(merge_jobs)))
        print(
            f"{len(merge_jobs)} merge jobs in {merge_sub}: condor_submit it after the chunk jobs"
        )
    if args.submit and jobs:
        subprocess.run(["condor_submit", str(sub)], check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
