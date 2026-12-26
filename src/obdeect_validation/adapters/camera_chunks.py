"""Chunked camera runs (pedestal, timing): per-event data, pooled metrics and the merge of chunks.

A chunk is an independent run of camera_pedestal or camera_timing with its own seed and event
count. Each run writes CHUNK_DATA (chunk_data.npz) with its per-event data; the merge concatenates
the events of all chunks and computes the metrics of the pooled sample with the same functions as
a single run. Means, standard errors (event-cluster, jackknife for the median RMS) and counts
therefore equal those of one run on the same events; counts of events on one side only are summed.
Verdicts are never averaged.

Per-event data of the pedestal (per tag "off" / "nsb", keys "<tag>__<name>"):
- sim_mean, native_mean: per-event pedestal mean (events,)
- sim_sum, native_sum, sim_sumsq, native_sumsq: per-event, per-pixel sum and sum of squares over the
  pedestal samples (events, pixels); the pixel RMS over events and samples is pooled from them
- ped_samples: pedestal samples per pixel and event (scalar, must agree between chunks)
- event_count_delta: events on one side only (scalar, summed)

Per-event data of the timing (keys "sim", "native", "count_delta"): matched trigger times of the
two sides (events,) and the count of events on one side only.

Usage (merge step, in a case directory of a chunk run): python -m obdeect_validation.adapters.camera_chunks
--kind pedestal|timing --chunks DIR [DIR ...]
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


# --------------------------------------------------------------------------------------------
# Pedestal
# --------------------------------------------------------------------------------------------


def pedestal_event_data(
    aligned: dict, pedestal: slice, tag: str
) -> dict[str, np.ndarray]:
    """Per-event pedestal data of one NSB setting (see module doc). Raises ValueError without events."""
    out: dict[str, np.ndarray] = {}
    for side, key in (("sim", "sim_samples"), ("native", "native_samples")):
        arr = np.asarray(aligned[key])
        if arr.ndim != 4 or arr.shape[0] == 0:
            raise ValueError(
                f"{tag} {side}: no events to summarise (events {arr.shape[0] if arr.ndim else 0}); "
                "check the trigger / forced-trigger setting of this level"
            )
        high = arr[:, 0][..., pedestal]  # (events, pixels, ped samples), native dtype
        n_events = high.shape[0]
        mean = np.empty(n_events)
        sums = np.empty((n_events, high.shape[1]))
        sumsq = np.empty((n_events, high.shape[1]))
        # Float64 copies per block of events only; the sums are of ADC integers (exact).
        for start, stop in cc.event_blocks(high):
            block = np.asarray(high[start:stop], dtype=float)
            mean[start:stop] = block.mean(axis=(1, 2))
            sums[start:stop] = block.sum(axis=2)
            sumsq[start:stop] = (block**2).sum(axis=2)
        out[f"{tag}{SEP}{side}_mean"] = mean
        out[f"{tag}{SEP}{side}_sum"] = sums
        out[f"{tag}{SEP}{side}_sumsq"] = sumsq
        samples = high.shape[2]
    out[f"{tag}{SEP}ped_samples"] = np.array(samples)
    out[f"{tag}{SEP}event_count_delta"] = np.array(
        len(aligned["native_only_triggered"]) + len(aligned["sim_only"])
    )
    return out


def _pixel_rms_median(sums: np.ndarray, sumsq: np.ndarray, samples: int) -> float:
    """Median over pixels of the sample standard deviation over events and pedestal samples."""
    n = sums.shape[0] * samples
    if n < 2:
        raise ValueError("a pedestal RMS needs at least two samples per pixel")
    total = sums.sum(axis=0)
    total_sq = sumsq.sum(axis=0)
    variance = (total_sq - total**2 / n) / (n - 1)
    return float(np.median(np.sqrt(np.maximum(variance, 0.0))))


def pedestal_metrics_from_data(data: dict[str, np.ndarray], tag: str) -> dict:
    """Gate and information metrics of one NSB setting from (pooled) per-event pedestal data."""
    sim_mean = data[f"{tag}{SEP}sim_mean"]
    native_mean = data[f"{tag}{SEP}native_mean"]
    sim_sum, native_sum = data[f"{tag}{SEP}sim_sum"], data[f"{tag}{SEP}native_sum"]
    sim_sq, native_sq = data[f"{tag}{SEP}sim_sumsq"], data[f"{tag}{SEP}native_sumsq"]
    samples = int(data[f"{tag}{SEP}ped_samples"])
    n_events = len(sim_mean)
    mean_diff, _, mean_se = cc.paired_difference(sim_mean, native_mean)
    sim_rms = _pixel_rms_median(sim_sum, sim_sq, samples)
    native_rms = _pixel_rms_median(native_sum, native_sq, samples)
    rms_relative = native_rms / sim_rms - 1.0

    def rms_ratio_minus_one(idx):
        s = _pixel_rms_median(sim_sum[idx], sim_sq[idx], samples)
        n = _pixel_rms_median(native_sum[idx], native_sq[idx], samples)
        return n / s - 1.0

    rms_se = cc.jackknife_se(n_events, rms_ratio_minus_one)
    per_pixel_values = n_events * samples * sim_sum.shape[1]
    prefix = f"pedestal_{tag}"
    return {
        # Gate quantities: signed native - sim mean difference (ADC) and RMS ratio - 1, with
        # event-cluster standard errors (paired mean; jackknife over events for the median RMS).
        f"pedestal_{tag}_mean_diff_adc": mean_diff,
        f"pedestal_{tag}_mean_diff_adc_se": mean_se,
        f"pedestal_{tag}_rms_ratio_minus_one": rms_relative,
        f"pedestal_{tag}_rms_ratio_minus_one_se": rms_se,
        f"{prefix}_mean_sim_adc": float(sim_sum.sum() / per_pixel_values),
        f"{prefix}_mean_native_adc": float(native_sum.sum() / per_pixel_values),
        f"{prefix}_rms_sim_adc": sim_rms,
        f"{prefix}_rms_native_adc": native_rms,
        f"{prefix}_event_count_delta": int(data[f"{tag}{SEP}event_count_delta"]),
    }


# --------------------------------------------------------------------------------------------
# Timing
# --------------------------------------------------------------------------------------------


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


# --------------------------------------------------------------------------------------------
# Merge
# --------------------------------------------------------------------------------------------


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
    """Metrics of the pooled per-event data of one kind ("pedestal" or "timing")."""
    if kind == "timing":
        return timing_metrics_from_data(data)
    if kind == "pedestal":
        tags = sorted({key.split(SEP)[0] for key in data if SEP in key})
        metrics: dict = {}
        for tag in tags:
            metrics.update(pedestal_metrics_from_data(data, tag))
        return metrics
    if kind in EVENT_KINDS:
        from obdeect_validation.adapters import camera_event_data as ced

        params = ced.decode_params(data["params"]) if "params" in data else {}
        if kind == "single-pe":
            return ced.single_pe_metrics_from_data(data, int(params["n_boot"]))
        if kind == "pixel-flat":
            return ced.pixel_flat_metrics_from_data(data, int(params["n_boot"]))
        if kind == "flasher":
            return ced.flasher_metrics_from_data(data)
        if kind == "trigger":
            return ced.trigger_metrics_from_data(
                data, params["intensities"], params["margin"]
            )
        if kind == "pedestal-nsb":
            return ced.pedestal_nsb_metrics_from_data(data)
        return ced.linearity_metrics_from_data(data, params)
    raise ValueError(f"unknown kind {kind!r}; expected one of {', '.join(KINDS)}")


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
    chunk_data, chunk_events = [], []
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
        data = load_chunk_data(directory)
        chunk_data.append(data)
        chunk_events.append(n_events(data))
    merged = merge_data(chunk_data)
    metrics = pooled_metrics(args.kind, merged)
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
