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


def _expand_optics_chunks(
    case: dict, command: dict, count: int
) -> tuple[list[dict], dict]:
    """Chunks of simtools_validate_optics: chunk k runs the items i with i % count == k.

    An item is one simtools run of one offset (sim_telarray and the candidate, see
    simtools_validate_optics.run_chunk). Chunk jobs have no metrics; their variants keep only the
    argv (the null / injection flags). The merge job pools the chunk tables and evaluates the
    case metrics (the variant flags are appended to its "chunk-merge" command).
    """
    chunks = []
    for k in range(count):
        chunk = copy.deepcopy({key: v for key, v in case.items() if key != "chunks"})
        chunk["id"] = f"{case['id']}-c{k}"
        chunk["name"] = f"{case.get('name', case['id'])} (chunk {k + 1} of {count})"
        chunk["metrics"] = []
        for item in chunk["commands"]:
            if item["name"] == command["name"]:
                _set_argv(item["argv"], "--chunk", str(k))
                _set_argv(item["argv"], "--chunk-count", str(count))
        chunk["variants"] = _variants_for(
            case, CHUNK_VARIANT_KEYS, lambda _, spec: spec.get("append_argv", {})
        )
        if not chunk["variants"]:
            del chunk["variants"]
        chunks.append(chunk)
    config = _argv_value(command["argv"], "--config")
    chunk_dirs = [f"/chunks/{c['id']}/{_safe_id(c['id'])}" for c in chunks]
    merge = {
        "id": case["id"],
        "name": f"{case.get('name', case['id'])} (merged {count} offset chunks)",
        "requires": ["python3"],
        "timeout": MERGE_TIMEOUT,
        "commands": [
            {
                "name": "chunk-merge",
                "argv": [
                    "{python}",
                    "-m",
                    OPTICS_MODULE,
                    "--config",
                    config,
                    "--margins",
                    _argv_value(command["argv"], "--margins"),
                    "--merge-chunks",
                    *chunk_dirs,
                ],
                "timeout": MERGE_TIMEOUT,
            }
        ],
        "metrics": case.get("metrics", []),
    }
    # The merge applies the analysis-level flags (injection) of the adapter command.
    variants = _variants_for(
        case,
        MERGE_VARIANT_KEYS,
        lambda _, spec: {
            "chunk-merge": list(spec.get("append_argv", {}).get(command["name"], []))
        },
    )
    if variants:
        merge["variants"] = variants
    return chunks, merge


def _expand_shower_chunks(
    case: dict, command: dict, count: int, kind: str
) -> tuple[list[dict], dict]:
    """Chunks of a shower chain (shower_chain_params, chain_optics): chunk k runs the whole showers of
    byte range k of the CORSIKA input (iact_split, balanced by bytes), seeds offset by SEED_STEP * k.

    Each chunk job first writes its input (split-input) and then runs the adapter on it. Chunk jobs
    have no metrics; the merge job pools the partial data of the chunks (shower_chunks) and evaluates
    the case metrics.
    """
    source = _argv_value(command["argv"], "--input")
    if source is None:
        raise SystemExit(f"{case['id']}: the adapter command has no --input")
    chunks = []
    for k in range(count):
        chunk = copy.deepcopy({key: v for key, v in case.items() if key != "chunks"})
        chunk["id"] = f"{case['id']}-c{k}"
        chunk["name"] = (
            f"{case.get('name', case['id'])} (chunk {k + 1} of {count}, whole showers)"
        )
        chunk["metrics"] = []
        for index, item in enumerate(chunk["commands"]):
            if item["name"] == command["name"]:
                _set_argv(item["argv"], "--input", SHOWER_CHUNK_INPUT)
                _set_argv(item["argv"], "--chunk-index", str(k))
                chunk["commands"].insert(
                    index,
                    {
                        "name": "split-input",
                        "argv": [
                            "{python}",
                            "-m",
                            SPLIT_MODULE,
                            "--input",
                            source,
                            "--chunks",
                            str(count),
                            "--index",
                            str(k),
                            "--output",
                            SHOWER_CHUNK_INPUT,
                        ],
                        "timeout": SPLIT_TIMEOUT,
                    },
                )
                break
        chunk["variants"] = _variants_for(
            case, CHUNK_VARIANT_KEYS, lambda _, spec: spec.get("append_argv", {})
        )
        if not chunk["variants"]:
            del chunk["variants"]
        chunks.append(chunk)
    chunk_dirs = [f"/chunks/{c['id']}/{_safe_id(c['id'])}" for c in chunks]
    merge = {
        "id": case["id"],
        "name": f"{case.get('name', case['id'])} (merged {count} shower chunks)",
        "requires": ["python3"],
        "timeout": MERGE_TIMEOUT,
        "commands": [
            {
                "name": "chunk-merge",
                "argv": [
                    "{python}",
                    "-m",
                    SHOWER_MERGE_MODULE,
                    "--kind",
                    kind,
                    "--chunks",
                    *chunk_dirs,
                ],
                "timeout": MERGE_TIMEOUT,
            }
        ],
        "metrics": case.get("metrics", []),
    }
    # The chunk jobs carry the analysis-level flags (null, injection); the merge takes none.
    variants = _variants_for(
        case, MERGE_VARIANT_KEYS, lambda _, spec: {"chunk-merge": []}
    )
    if variants:
        merge["variants"] = variants
    return chunks, merge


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


def _argv_value(argv: list[str], flag: str) -> str | None:
    return argv[argv.index(flag) + 1] if flag in argv else None


def _set_argv(argv: list[str], flag: str, value: str) -> None:
    if flag in argv:
        argv[argv.index(flag) + 1] = value
    else:
        argv += [flag, value]


#: Variant keys kept in a chunk job: no detect, since a chunk job has no checks to detect with.
CHUNK_VARIANT_KEYS = ("expect", "description")
#: Variant keys kept in a merge job, which judges the injected error with its checks.
MERGE_VARIANT_KEYS = ("expect", "description", "detect")


def _variants_for(case: dict, keys: tuple[str, ...], append_argv) -> dict:
    """Variant specs of a chunk or merge job: the given keys and the append_argv of its commands.

    append_argv(name, spec) gives the append_argv of the job for the variant name.
    """
    variants = {}
    for name, spec in (case.get("variants") or {}).items():
        variants[name] = {k: spec[k] for k in keys if k in spec}
        variants[name]["append_argv"] = append_argv(name, spec)
    return variants


def expand_chunks(case: dict) -> tuple[list[dict], dict | None]:
    """Chunk jobs and the merge case of a case with a ``chunks`` definition.

    Chunk k is the case with ``events`` events and seed (case seed + SEED_STEP * k), id
    "<id>-c<k>", without the chunks key. The merge case has the case id: one command that pools
    the per-event data of the chunk result directories (/chunks/<chunk id>/<safe chunk id>, the
    variant directory of the job is bound at /chunks) and the metrics of the case. Returns
    ([case], None) for a case without chunks.
    """
    spec = case.get("chunks")
    if not spec:
        return [case], None
    from obdeect_validation.adapters import camera_chunks

    kinds = []
    adapter_commands = []
    for command in case["commands"]:
        module = _argv_value(command["argv"], "-m") or ""
        name = module.rsplit(".", 1)[-1]
        mode = _argv_value(command["argv"], "--mode")
        key = f"{name}:{mode}" if f"{name}:{mode}" in CHUNKED_ADAPTERS else name
        if key in CHUNKED_ADAPTERS:
            kinds.append(CHUNKED_ADAPTERS[key])
            adapter_commands.append(command)
    if len(adapter_commands) != 1:
        raise SystemExit(
            f"{case['id']}: a chunked case needs one chunkable adapter command"
        )
    if kinds[0] == "optics":
        return _expand_optics_chunks(case, adapter_commands[0], int(spec["count"]))
    if kinds[0] in SHOWER_KINDS:
        return _expand_shower_chunks(
            case, adapter_commands[0], int(spec["count"]), kinds[0]
        )
    if _argv_value(adapter_commands[0]["argv"], "--events") is None:
        raise SystemExit(f"{case['id']}: the adapter command has no --events")
    base = {k: v for k, v in case.items() if k != "chunks"}
    base_seed = int(_argv_value(adapter_commands[0]["argv"], "--seed") or 1)
    count, events = int(spec["count"]), int(spec["events"])
    chunks = []
    for k in range(count):
        chunk = copy.deepcopy(base)
        chunk["id"] = f"{case['id']}-c{k}"
        chunk["name"] = (
            f"{case.get('name', case['id'])} (chunk {k + 1} of {count}, {events} events)"
        )
        # Chunk jobs have no checks: the merge job evaluates the metrics of the case.
        chunk["metrics"] = []
        chunk["variants"] = _variants_for(
            case, CHUNK_VARIANT_KEYS, lambda _, spec: spec.get("append_argv", {})
        )
        if not chunk["variants"]:
            del chunk["variants"]
        for command in chunk["commands"]:
            if command["name"] == adapter_commands[0]["name"]:
                _set_argv(command["argv"], "--events", str(events))
                _set_argv(
                    command["argv"],
                    "--seed",
                    str(base_seed + camera_chunks.SEED_STEP * k),
                )
        chunks.append(chunk)
    chunk_dirs = [f"/chunks/{c['id']}/{_safe_id(c['id'])}" for c in chunks]
    if kinds[0] == "bias":
        merge_argv = ["{python}", "-m", BIAS_MERGE_MODULE, "--chunks", *chunk_dirs]
        for flag in ("--rate-margin", "--min-rate-hz"):  # analysis settings of the case
            merge_argv += [flag, _argv_value(adapter_commands[0]["argv"], flag)]
    else:
        merge_argv = ["{python}", "-m", CHUNK_MERGE_MODULE, "--kind", kinds[0]]
        merge_argv += ["--chunks", *chunk_dirs]
    variants = _variants_for(
        case, MERGE_VARIANT_KEYS, lambda _, spec: {"chunk-merge": []}
    )
    merge = {
        "id": case["id"],
        "name": f"{case.get('name', case['id'])} (merged {count} chunks of {events} events)",
        "requires": ["python3"],
        "timeout": MERGE_TIMEOUT,
        "commands": [
            {"name": "chunk-merge", "argv": merge_argv, "timeout": MERGE_TIMEOUT}
        ],
        "metrics": case.get("metrics", []),
    }
    if variants:
        merge["variants"] = variants
    return chunks, merge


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
        default=[
            "camera.pixel-flat*=16GB",
            "camera.linearity*=16GB",
            "camera.single-pe*=24GB",
            "cal.flasher.map-dish=32GB",
            "cal.flasher.map-element-*=32GB",
            "optics.scan-ssts*=16GB",
            "camera.pedestal-nsb-mstn*=16GB",
            "sst.camera.moon*=32GB",
            "sst.req.uv-fraction*=16GB",
            "sst.trg.turnon-image*=32GB",
        ],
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
