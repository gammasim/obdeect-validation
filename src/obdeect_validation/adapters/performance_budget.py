"""Timing ratios of the performance cases: values only, no pass/fail here.

Host-dependent timings are records: each function returns ratios or fractions for metrics.json,
and the case files show them without a verdict. A quantity that was not measured is left out and
its reason is returned in reasons (written to details.json). Peak RSS is reported.

Reference values (from the plan's "Performance budget per shower", kept for the reader):
  * from-corsika + propagation CPU <= 10 % of the reference sim_telarray CPU time (per shower).
  * stream pipe throughput >= 1 GB/s (decimal, 1e9 bytes/s) for to-simtel and for a cat | tee pipe.
  * whole chain (envelope candidate) wall and CPU vs reference; the model compile is excluded.
  * light-source chains (flasher-dish, point-source): candidate wall vs reference wall.
"""

from __future__ import annotations

import re

CPU_FRACTION_LIMIT = 0.10
PIPE_LIMIT_GB_PER_S = 1.0
GIGABYTE = 1e9

# sim_telarray (Bypass_Optics=3) line that says the candidate is camera-only: the optics are applied
# by obdeect, so the timed chain is the production chain (obdeect optics + sim_telarray camera).
CAMERA_ONLY_LINE = re.compile(r"Bypass_Optics=3 \(camera only\) for telescope")
PIPE_MEMBERS = ("from_corsika", "propagation")
THREAD_LABELS = ("candidate_envelope_threads1", "candidate_envelope")


def _measured(metrics: dict, keys: list[str]) -> bool:
    return all(isinstance(metrics.get(key), (int, float)) for key in keys)


def _cpu_fraction(
    out: dict,
    reasons: dict,
    name: str,
    cpu_keys: list[str],
    ref_key: str,
    metrics: dict,
) -> None:
    """CPU of cpu_keys summed, as a fraction of ref_key (record)."""
    if not _measured(metrics, [*cpu_keys, ref_key]) or metrics[ref_key] <= 0:
        reasons[name] = f"not measured: {', '.join([*cpu_keys, ref_key])}"
        return
    out[f"{name}_fraction"] = sum(metrics[key] for key in cpu_keys) / metrics[ref_key]


def shower_budgets(metrics: dict) -> tuple[dict, dict]:
    """Timing ratios of the air-shower case, and the reasons of any ratio not measured.

    Records (names as in metrics.json):
      from_corsika_propagation_cpu_fraction            separate stages, threads=1
      envelope_from_corsika_propagation_cpu_fraction   pipe members of the envelope candidate
      candidate_envelope[_threads1]_{wall,cpu}_ratio   whole chain (model compile excluded) / reference
    """
    out: dict = {}
    reasons: dict = {}
    ref_cpu = "reference_sim_telarray_cpu_s"
    _cpu_fraction(
        out,
        reasons,
        "from_corsika_propagation_cpu",
        [
            "candidate_threads1_from_corsika_cpu_s",
            "candidate_threads1_propagation_cpu_s",
        ],
        ref_cpu,
        metrics,
    )
    _cpu_fraction(
        out,
        reasons,
        "envelope_from_corsika_propagation_cpu",
        [f"candidate_envelope_{name}_cpu_s" for name in PIPE_MEMBERS],
        ref_cpu,
        metrics,
    )
    for label in THREAD_LABELS:
        for key, short in (("wall_s", "wall"), ("cpu_s", "cpu")):
            ref, cand = f"reference_{key}", f"{label}_{key}"
            compile_key = f"{label}_compile_model_{key}"
            budget = f"{label}_{short}"
            if _measured(metrics, [ref, cand, compile_key]) and metrics[ref] > 0:
                # The model compile runs once per repetition, not per shower: it is reported as
                # its own stage (<label>_compile_model_*) and left out of the chain ratio.
                out[f"{budget}_ratio"] = (
                    metrics[cand] - metrics[compile_key]
                ) / metrics[ref]
            else:
                reasons[budget] = f"not measured: {ref}, {cand}, {compile_key}"
    return out, reasons


def source_budgets(
    metrics: dict, label: str = "candidate_threads1"
) -> tuple[dict, dict]:
    """Light-source chains: candidate wall time / reference wall time (flasher-dish, point-source)."""
    out: dict = {}
    reasons: dict = {}
    name = f"{label}_wall"
    if _measured(metrics, [f"{label}_wall_s", "reference_wall_s"]):
        out[f"{name}_ratio"] = metrics[f"{label}_wall_s"] / metrics["reference_wall_s"]
    else:
        reasons[name] = f"not measured: {label}_wall_s, reference_wall_s"
    return out, reasons


def pipe_budgets(throughputs: dict[str, float | None]) -> tuple[dict, dict]:
    """Pipe throughput [GB/s] per member; a member not measured gives a reason, no value."""
    out: dict = {}
    reasons: dict = {}
    for name, value in throughputs.items():
        budget = f"{name}_pipe_throughput"
        if value is None:
            reasons[budget] = "not measured"
            continue
        out[f"{name}_pipe_gb_per_s"] = value
    return out, reasons


def throughput_gb_per_s(size_bytes: float, wall_s: float) -> float | None:
    """Decimal GB per second of size_bytes moved in wall_s, or None for a non-positive time."""
    if wall_s is None or wall_s <= 0:
        return None
    return size_bytes / wall_s / GIGABYTE


def count_camera_only(text: str) -> int:
    """Number of sim_telarray 'Bypass_Optics=3 (camera only)' lines in its output text."""
    return len(CAMERA_ONLY_LINE.findall(text))
