"""End-to-end production comparison: CORSIKA7 piped into sim_telarray or into the obdeect chain.

Both runs are ``simtools-simulate-prod`` of the same site, array layout, primary, energy range, core
scatter and CORSIKA seeds (CORSIKA writes to ``TELFIL |multi_pipe.sh`` in both, so each chain reads
the same showers as they are produced):

    reference   corsika sim_telarray
    candidate   corsika corsika_to_stream obdeect_atmosphere obdeect_optics obdeect_camera

Both end in one ``.simtel.zst`` (hessio EventIO). The adapter records, per chain, the CPU and wall
time of the whole run (``wait4`` rusage of ``simtools-simulate-prod``), the CPU of each stage that
simtools accounts (``*.resources.json``, summed as ``*_stage_cpu_s``), and then compares the two files
with ``simtel_structure``: the block types and counts, and the telescopes of each stored array event.

``wait4`` includes the CPU of the descendants that the run has reaped (Linux accumulates them into the
waited-for child), so ``*_cpu_s`` covers the CORSIKA and simulation stages as long as simtools waits for
them. Descendants that are not reaped before the run ends are not counted there; the ``*_stage_cpu_s``
sum is the cross-check.

CPU: pass ``--cpu N`` to pin each run to one core with ``taskset``; the total CPU is then also the
wall time of a run without parallelism. The tracing threads of the obdeect optics stage are set to
one (``--threads``) so that the stage does not spin on idle cores.

Usage (inside the validation container; /e2e is the scratch directory):
    python -m obdeect_validation.adapters.performance_e2e --site North --layout CTAO-North-Alpha \
        --showers 20 --output /e2e/north-alpha
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import subprocess
import sys
import time
from pathlib import Path

from obdeect_validation.adapters import simtel_structure as ss

REFERENCE_STAGES = ["corsika", "sim_telarray"]


def candidate_stages(threads, envelope):
    """Stage list of the obdeect chain (simtools names, options after a colon)."""
    atmosphere = "obdeect_atmosphere"
    if envelope:
        atmosphere += ":efficiency_envelope=qe"
    return [
        "corsika",
        "corsika_to_stream",
        atmosphere,
        f"obdeect_optics:threads={threads}",
        "obdeect_camera",
    ]


def simtools_argv(args, label, output, stages):
    return [
        "simtools-simulate-prod",
        "--site", args.site,
        "--model_version", args.model_version,
        "--array_layout_name", args.layout,
        "--primary", args.primary,
        "--zenith_angle", str(args.zenith),
        "--azimuth_angle", str(args.azimuth),
        "--energy_range", str(args.energy_min), "GeV", str(args.energy_max), "GeV",
        "--core_scatter", f"{args.core_scatter_count} {args.core_scatter_radius} m",
        "--showers_per_run", str(args.showers),
        "--corsika_seeds", "1", "2", "3", "4",
        "--simulation_seed", "1", "2",
        "--instrument_seed", "1",
        "--corsika_interaction_table_path", args.corsika_tables,
        "--simulation_models_path", args.models,
        "--log_level", "INFO",
        "--output_path", str(output),
        "--label", label,
        "--simulation_software", *stages,
    ]  # fmt: skip


def timed(argv, cpu, log):
    """Run argv (pinned to one core when cpu is not None); return (wall s, user s, system s, code)."""
    if cpu is not None:
        argv = ["taskset", "-c", str(cpu), *argv]
    start = time.monotonic()
    with open(log, "wb") as handle:
        child = subprocess.Popen(argv, stdout=handle, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(child.pid, 0)
    wall = time.monotonic() - start
    code = os.waitstatus_to_exitcode(status)
    return wall, usage.ru_utime, usage.ru_stime, code


def stage_cpu(output):
    """CPU seconds (user, system) and wall of each accounted stage of a run, by role."""
    roles = {}
    for path in glob.glob(f"{output}/**/*.resources.json", recursive=True):
        record = json.loads(Path(path).read_text())
        role = record.get("role", Path(path).name)
        roles[role] = {
            "user_s": record.get("user_cpu_seconds", 0.0),
            "system_s": record.get("system_cpu_seconds", 0.0),
            "wall_s": record.get("wall_time_seconds", 0.0),
            "peak_rss_mb": record.get("peak_rss_bytes", 0) / 1e6,
        }
    return roles


def find_file(output):
    files = sorted(glob.glob(f"{output}/**/*.simtel.zst", recursive=True))
    return files[0] if files else None


def event_agreement(reference, candidate):
    """Counts of stored events, identical telescope sets and total telescope events.

    Events are matched by their key (shower, array index) as read by event_table, not by their
    position in the file: a missing or reordered event then cannot pair with an unrelated one.
    """
    ref = {(r["shower"], r["index"]): r for r in reference}
    cand = {(r["shower"], r["index"]): r for r in candidate}
    common = ref.keys() & cand.keys()
    return {
        "reference_events": len(reference),
        "candidate_events": len(candidate),
        "reference_telescope_events": sum(len(r["telescopes"]) for r in reference),
        "candidate_telescope_events": sum(len(r["telescopes"]) for r in candidate),
        "matched_events": len(common),
        "identical_telescope_sets": sum(
            ref[key]["telescopes"] == cand[key]["telescopes"] for key in common
        ),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--site", default="North")
    parser.add_argument("--layout", default="CTAO-North-Alpha")
    parser.add_argument("--model-version", default="7.0.0")
    parser.add_argument("--primary", default="gamma")
    parser.add_argument("--zenith", type=float, default=20.0)
    parser.add_argument("--azimuth", type=float, default=180.0)
    parser.add_argument("--energy-min", type=float, default=100.0, help="GeV")
    parser.add_argument("--energy-max", type=float, default=3000.0, help="GeV")
    parser.add_argument("--core-scatter-count", type=int, default=5)
    parser.add_argument("--core-scatter-radius", type=float, default=800.0, help="m")
    parser.add_argument("--showers", type=int, default=20)
    parser.add_argument("--corsika-tables", default="/corsika-data")
    parser.add_argument("--models", default="/models")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--cpu", type=int, default=None, help="pin each run to this core"
    )
    parser.add_argument(
        "--threads", type=int, default=1, help="tracing threads of the optics stage"
    )
    parser.add_argument(
        "--no-envelope", action="store_true", help="no QE efficiency envelope"
    )
    parser.add_argument("--chains", default="reference,candidate")
    args = parser.parse_args(argv)

    args.output.mkdir(parents=True, exist_ok=True)
    chains = {
        "reference": REFERENCE_STAGES,
        "candidate": candidate_stages(args.threads, not args.no_envelope),
    }
    metrics, details = {}, {"stages": {}, "argv": {}}
    files = {}
    for name in args.chains.split(","):
        out = args.output / name
        argv_run = simtools_argv(args, name, out, chains[name])
        details["argv"][name] = argv_run
        wall, user, system, code = timed(
            argv_run, args.cpu, args.output / f"{name}.log"
        )
        metrics[f"{name}_exit"] = code
        metrics[f"{name}_wall_s"] = wall
        metrics[f"{name}_cpu_s"] = user + system
        details["stages"][name] = stage_cpu(out)
        metrics[f"{name}_stage_cpu_s"] = sum(
            stage["user_s"] + stage["system_s"]
            for stage in details["stages"][name].values()
        )
        files[name] = find_file(out)
        print(
            f"{name}: exit {code}, wall {wall:.1f} s, CPU {user + system:.1f} s",
            flush=True,
        )
    missing = sorted(name for name, path in files.items() if path is None)
    metrics["missing_output"] = missing
    if missing:
        # A run without its .simtel.zst is a failed case, not a skipped comparison.
        print(f"no .simtel.zst written by: {', '.join(missing)}", file=sys.stderr)
    elif len(files) == 2:
        ref_counts = ss.block_counts(files["reference"])
        cand_counts = ss.block_counts(files["candidate"])
        rows = ss.compare_counts(ref_counts, cand_counts)
        (args.output / "structure.txt").write_text(ss.format_table(rows) + "\n")
        only_ref, only_cand = ss.missing_types(ref_counts, cand_counts)
        details["block_types_only_in_reference"] = only_ref
        details["block_types_only_in_candidate"] = only_cand
        metrics["block_types_missing_in_candidate"] = len(only_ref)
        metrics["block_rows_equal"] = sum(r[2] == r[3] for r in rows)
        metrics["block_rows"] = len(rows)
        metrics.update(
            event_agreement(
                ss.event_table(files["reference"]), ss.event_table(files["candidate"])
            )
        )
        metrics["file_bytes_reference"] = os.path.getsize(files["reference"])
        metrics["file_bytes_candidate"] = os.path.getsize(files["candidate"])
    (args.output / "metrics.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n"
    )
    (args.output / "details.json").write_text(
        json.dumps(details, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(metrics, indent=2, sort_keys=True))
    exits_ok = all(metrics.get(f"{n}_exit", 1) == 0 for n in args.chains.split(","))
    return 0 if exits_ok and not missing else 1


if __name__ == "__main__":
    sys.exit(main())
