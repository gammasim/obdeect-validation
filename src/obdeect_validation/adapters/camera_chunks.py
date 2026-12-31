"""Chunked camera runs: per-event data, pooled metrics and the merge of chunks.

A chunk is an independent run of a camera adapter with its own seed and event count; it writes
CHUNK_DATA with its per-event data. The merge concatenates the events of all chunks and computes
the metrics of the pooled sample with the same functions as a single run (event-cluster standard
errors, jackknife for the median RMS); counts are summed. Verdicts are never averaged.

Pedestal keys "<tag>__<name>" (tag "off" / "nsb"): per-event mean of each side, per-event and
per-pixel sum and sum of squares of the pedestal samples (the pixel RMS over events and samples is
pooled from them), ped_samples (must agree) and event_count_delta. Timing keys: matched trigger
times "sim" and "native", count_delta. Other kinds: see camera_event_data.

Merge step (in a case directory): python -m obdeect_validation.adapters.camera_chunks
--kind KIND --chunks DIR [DIR ...]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import camera_common as cc
from obdeect_validation.adapters import common

#: File written by every chunk run (kept by the runner: see runner.KEPT_FILE_NAMES).
CHUNK_DATA = "chunk_data.npz"
#: Stimulus, flasher and trigger modes (camera_event_data): event data pooled by merge_data.
EVENT_KINDS = (
    "single-pe",
    "pixel-flat",
    "flasher",
    "trigger",
    "pedestal-nsb",
    "linearity",
)
KINDS = ("pedestal", "timing", *EVENT_KINDS)
#: Keys whose values are counts: summed when chunks are merged.
SUMMED_SUFFIXES = (
    "event_count_delta",
    "count_delta",
    "events_native",
    "events_reference",
    "clip_above",
    "clip_mismatch",
    "unexpected",
    "n_events",
)
#: Seed step between chunks of one case (sim_telarray and obdeect seeds of the chunks differ).
SEED_STEP = 100
SEP = "__"


def pedestal_event_data(
    aligned: dict, pedestal: slice, tag: str
) -> dict[str, np.ndarray]:
    """Per-event pedestal data of one NSB setting. Raises ValueError without events."""
    out: dict[str, np.ndarray] = {}
    for side in ("sim", "native"):
        arr = cc.as_samples(aligned[f"{side}_samples"])
        if arr.ndim != 4 or arr.shape[0] == 0:
            raise ValueError(
                f"{tag} {side}: no events to summarise (events {arr.shape[0] if arr.ndim else 0}); "
                "check the trigger / forced-trigger setting of this level"
            )
        sums, squares = cc.pedestal_moments(arr, pedestal)
        samples = len(range(*pedestal.indices(arr.shape[-1])))
        out[f"{tag}{SEP}{side}_mean"] = sums.sum(axis=1) / (arr.shape[2] * samples)
        out[f"{tag}{SEP}{side}_sum"] = sums
        out[f"{tag}{SEP}{side}_sumsq"] = squares
    out[f"{tag}{SEP}ped_samples"] = np.array(samples)
    out[f"{tag}{SEP}event_count_delta"] = np.array(
        len(aligned["native_only_triggered"]) + len(aligned["sim_only"])
    )
    return out


def pixel_rms_median(sums: np.ndarray, sumsq: np.ndarray, samples: int) -> float:
    """Median over pixels of the sample standard deviation over events and pedestal samples."""
    n = sums.shape[0] * samples
    if n < 2:
        raise ValueError("a pedestal RMS needs at least two samples per pixel")
    total = sums.sum(axis=0)
    variance = (sumsq.sum(axis=0) - total**2 / n) / (n - 1)
    return float(np.median(np.sqrt(np.maximum(variance, 0.0))))


def pedestal_metrics_from_data(data: dict[str, np.ndarray], tag: str) -> dict:
    """Gate and information metrics of one NSB setting from (pooled) per-event pedestal data."""
    sides = ("sim", "native")
    mean, total, square = (
        {side: data[f"{tag}{SEP}{side}_{name}"] for side in sides}
        for name in ("mean", "sum", "sumsq")
    )
    samples = int(data[f"{tag}{SEP}ped_samples"])
    n_events = len(mean["sim"])
    mean_diff, _, mean_se = cc.paired_difference(mean["sim"], mean["native"])

    def rms(side, idx=slice(None)):
        return pixel_rms_median(total[side][idx], square[side][idx], samples)

    def rms_ratio_minus_one(idx):
        return rms("native", idx) / rms("sim", idx) - 1.0

    prefix = f"pedestal_{tag}"
    per_pixel_values = n_events * samples * total["sim"].shape[1]
    rms_side = {side: rms(side) for side in sides}
    metrics = {
        # Gate quantities: signed native - sim mean difference (ADC) and RMS ratio - 1, with
        # event-cluster standard errors (paired mean; jackknife over events for the median RMS).
        f"pedestal_{tag}_mean_diff_adc": mean_diff,
        f"pedestal_{tag}_mean_diff_adc_se": mean_se,
        f"pedestal_{tag}_rms_ratio_minus_one": rms_side["native"] / rms_side["sim"]
        - 1.0,
        f"pedestal_{tag}_rms_ratio_minus_one_se": cc.jackknife_se(
            n_events, rms_ratio_minus_one
        ),
        f"{prefix}_event_count_delta": int(data[f"{tag}{SEP}event_count_delta"]),
    }
    for side in sides:
        metrics[f"{prefix}_mean_{side}_adc"] = float(
            total[side].sum() / per_pixel_values
        )
        metrics[f"{prefix}_rms_{side}_adc"] = rms_side[side]
    return metrics


def timing_event_data(sim, native, count_delta: int) -> dict[str, np.ndarray]:
    """Matched trigger times (sim, native) of the events on both sides and the one-sided count."""
    return {
        "sim": np.asarray(sim, dtype=float),
        "native": np.asarray(native, dtype=float),
        "count_delta": np.array(int(count_delta)),
    }


def timing_metrics_from_data(data: dict[str, np.ndarray]) -> dict:
    """Trigger-time metrics from (pooled) matched trigger times."""
    sim, nat = data["sim"], data["native"]
    if len(sim) < 2:
        raise RuntimeError(
            "trigger timing needs at least two events triggered on both sides"
        )
    mean, _, se = cc.paired_difference(sim, nat)
    return {
        # Gate quantities: signed native - sim trigger time difference [ns] and its event-cluster se.
        "trigger_time_diff_ns": mean,
        "trigger_time_diff_ns_se": se,
        "trigger_time_diff_ns_n": len(sim),
        # G-DIST of the two time distributions (FC-TRG-05: times on the 4 ns grid)
        "trigger_time_ad_p": gates.distribution_pvalue(sim, nat)["pvalue"],
        "trigger_time_sd_sim_ns": float(sim.std(ddof=1)),
        "trigger_time_sd_native_ns": float(nat.std(ddof=1)),
        "trigger_time_corr": float(np.corrcoef(sim, nat)[0, 1]),
        "trigger_time_matched_events": len(sim),
        "trigger_time_count_delta": int(data["count_delta"]),
    }


def merge_data(chunks: list[dict[str, np.ndarray]]) -> dict[str, np.ndarray]:
    """Pool the per-event data of chunks: events are concatenated, counts summed, scalars must agree."""
    if not chunks:
        raise ValueError("no chunks to merge")
    keys = set(chunks[0])
    merged: dict[str, np.ndarray] = {}
    for index, chunk in enumerate(chunks):
        if set(chunk) != keys:
            raise ValueError(f"chunk {index}: keys differ from chunk 0")
    for key in sorted(keys):
        parts = [np.asarray(chunk[key]) for chunk in chunks]
        if key.endswith(SUMMED_SUFFIXES):
            merged[key] = np.array(sum(int(p) for p in parts))
        elif key.endswith("ped_samples"):
            if any(int(p) != int(parts[0]) for p in parts):
                raise ValueError(f"{key}: pedestal samples differ between chunks")
            merged[key] = parts[0]
        elif key == "params":
            if any(str(p) != str(parts[0]) for p in parts):
                raise ValueError("run parameters differ between chunks")
            merged[key] = parts[0]
        else:
            if any(p.shape[1:] != parts[0].shape[1:] for p in parts):
                raise ValueError(f"{key}: array shapes differ between chunks")
            merged[key] = np.concatenate(parts, axis=0)
    return merged


def pooled_metrics(kind: str, data: dict[str, np.ndarray]) -> dict:
    """Metrics of the (pooled) per-event data of one kind (see KINDS)."""
    if kind == "timing":
        return timing_metrics_from_data(data)
    if kind == "pedestal":
        metrics: dict = {}
        for tag in sorted({key.split(SEP)[0] for key in data if SEP in key}):
            metrics.update(pedestal_metrics_from_data(data, tag))
        return metrics
    if kind not in EVENT_KINDS:
        raise ValueError(f"unknown kind {kind!r}; expected one of {', '.join(KINDS)}")
    from obdeect_validation.adapters import camera_event_data as ced

    params = ced.decode_params(data["params"]) if "params" in data else {}
    metrics_function = getattr(ced, f"{kind.replace('-', '_')}_metrics_from_data")
    if kind == "linearity":
        return metrics_function(data, params)
    names = {
        "single-pe": ("n_boot",),
        "pixel-flat": ("n_boot",),
        "trigger": ("intensities", "margin"),
    }.get(kind, ())
    return metrics_function(data, *(params[name] for name in names))


def save_chunk_data(root: Path, data: dict[str, np.ndarray]) -> Path:
    """Write the per-event data of one chunk run (CHUNK_DATA in root)."""
    path = root / CHUNK_DATA
    np.savez_compressed(path, **data)
    return path


def load_chunk_data(directory: Path) -> dict[str, np.ndarray]:
    path = directory / CHUNK_DATA
    if not path.is_file():
        raise RuntimeError(f"missing per-event data of a chunk: {path}")
    with np.load(path) as npz:
        return {key: npz[key] for key in npz.files}


def n_events(data: dict[str, np.ndarray]) -> int:
    if "n_events" in data:
        return int(data["n_events"])
    for key, value in data.items():
        if key.endswith("_mean") or key == "sim":
            return len(value)
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--kind", required=True, choices=KINDS)
    parser.add_argument(
        "--chunks",
        nargs="+",
        required=True,
        type=Path,
        help="case result directories of the chunk runs (with metrics.json and chunk_data.npz)",
    )
    args = parser.parse_args(argv)
    chunk_data = []
    for directory in args.chunks:
        metrics_path = directory / "metrics.json"
        if not metrics_path.is_file():
            raise SystemExit(f"missing chunk result: {metrics_path}")
        chunk_metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
        # The trigger adapter has no completeness metric: it raises on an incomplete run and
        # writes chunk_data.npz only at the end of a complete one (load_chunk_data requires it).
        if (
            args.kind != "trigger"
            and chunk_metrics.get("candidate_pipeline_complete") != 1
        ):
            raise SystemExit(f"chunk did not complete: {directory}")
        chunk_data.append(load_chunk_data(directory))
    chunk_events = [n_events(data) for data in chunk_data]
    metrics = pooled_metrics(args.kind, merge_data(chunk_data))
    if args.kind != "trigger":
        metrics["candidate_pipeline_complete"] = 1
    details = {
        "kind": args.kind,
        "chunks": [str(c) for c in args.chunks],
        "chunk_events": chunk_events,
        "events": sum(chunk_events),
    }
    common.write_results(metrics, details, Path.cwd())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
