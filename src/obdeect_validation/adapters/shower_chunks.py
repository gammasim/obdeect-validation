"""Chunked shower chains: pooling of per-event partial data and the merge of chunk runs.

A chunk of a shower case is the chain (direct sim_telarray, obdeect candidate, sim_telarray bypass)
on a range of whole showers (iact_split). Each run saves its partial data (CHUNK_DATA, arrays only)
and the analysis of the pooled partials gives the metrics. Per-event arrays are concatenated in chunk
order, counters (keys "*__sum") are summed, and configuration values (keys "fadc_max", "hillas_names",
"details_json", "telescopes") must agree between chunks, so the pooled metrics equal those of one run
on the same showers and events.

Usage (merge step): python -m obdeect_validation.adapters.shower_chunks --kind shower|chain
--chunks DIR [DIR ...]   (each DIR holds the CHUNK_DATA file of one chunk run; writes metrics.json and
details.json in the current directory)
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from obdeect_validation.adapters import common
from obdeect_validation.adapters.iact_split import CHUNK_DATA

KINDS = ("shower", "chain")
SUM_SUFFIX = "__sum"
FIRST_KEYS = ("fadc_max", "hillas_names")
TAKE_FIRST_KEYS = (
    "details_json",
)  # per chunk (input paths differ); taken from chunk 0
MAX_SUFFIX = "__max"


def save(root: Path, arrays: dict) -> Path:
    """Write the partial data of one run (root/CHUNK_DATA, no pickled objects)."""
    path = Path(root) / CHUNK_DATA
    np.savez_compressed(path, **{k: np.asarray(v) for k, v in arrays.items()})
    return path


def load(directory: Path) -> dict:
    path = Path(directory) / CHUNK_DATA
    if not path.is_file():
        raise SystemExit(f"missing partial data of a chunk: {path}")
    with np.load(path, allow_pickle=False) as npz:
        return {key: npz[key] for key in npz.files}


def pool(partials: list[dict]) -> dict:
    """Pool the partial data of chunks in order (see module doc)."""
    if not partials:
        raise ValueError("no chunks to pool")
    keys = set(partials[0])
    for index, part in enumerate(partials):
        if set(part) != keys:
            raise ValueError(f"chunk {index}: keys differ from chunk 0")
    pooled = {}
    for key in sorted(keys):
        values = [np.asarray(part[key]) for part in partials]
        if key.endswith(SUM_SUFFIX):
            pooled[key] = sum(values[1:], values[0])
        elif key.endswith(MAX_SUFFIX):
            pooled[key] = np.max(np.stack(values))
        elif key in TAKE_FIRST_KEYS:
            pooled[key] = values[0]
        elif key in FIRST_KEYS:
            if any(not _same(v, values[0]) for v in values[1:]):
                raise ValueError(f"{key}: differs between chunks")
            pooled[key] = values[0]
        else:
            if any(v.shape[1:] != values[0].shape[1:] for v in values):
                raise ValueError(f"{key}: array shapes differ between chunks")
            pooled[key] = np.concatenate(values, axis=0)
    return pooled


def _same(a, b) -> bool:
    if a.dtype.kind == "f":
        return np.array_equal(a, b, equal_nan=True)
    return np.array_equal(a, b)


def merge_main(argv=None) -> int:
    """Merge the chunk runs of one kind into the metrics and details of the case."""
    from obdeect_validation.adapters import chain_optics, shower_chain_params

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--kind", required=True, choices=KINDS)
    parser.add_argument("--chunks", nargs="+", required=True, type=Path)
    args = parser.parse_args(argv)
    partials = [load(directory) for directory in args.chunks]
    root = Path.cwd()
    blocked = [p for p in partials if "blocked__max" in p and int(p["blocked__max"])]
    if blocked:  # a blocked candidate pipeline in any chunk: no pooled metrics
        metrics, details = chain_optics.blocked_result(
            root, decode_details(blocked[0]["details_json"])
        )
        common.write_results(metrics, details, root)
        return 0
    pooled = pool(partials)
    if args.kind == "shower":
        metrics, details = shower_chain_params.finish(pooled, root)
    else:
        metrics, details = chain_optics.finish(pooled, root)
    details["chunking"] = {
        "kind": args.kind,
        "chunks": [str(d) for d in args.chunks],
        "chunk_events": [int(p["n_keys__sum"]) for p in partials],
    }
    common.write_results(metrics, details, root)
    return 0


def encode_details(details: dict) -> np.ndarray:
    """Analysis details as a JSON string array (stored with the partial data)."""
    return np.array(json.dumps(details, default=common._plain, allow_nan=False))


def decode_details(value) -> dict:
    return json.loads(str(value))


if __name__ == "__main__":
    raise SystemExit(merge_main())
