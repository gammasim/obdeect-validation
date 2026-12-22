"""Merge independent chunks of a trigger bias-curve run into one result.

Each chunk is a ``trigger_bias_run`` result directory (details.json) with its own seed and the same
telescope, thresholds and NSB levels. Counts and exposure are added: the chunks are independent
samples of the same Poisson process (exposure = events x exposure per event). The merged table goes
through the same analysis as a single run (``trigger_bias_curve.analyse_table``), so the standard
errors reflect the total statistics. Writes metrics.json and details.json to the current directory.

Usage: python -m obdeect_validation.adapters.trigger_bias_merge --chunks DIR [DIR ...]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from obdeect_validation.adapters import common
from obdeect_validation.adapters import trigger_bias_curve as bc


def merge_tables(tables: list[dict]) -> dict:
    """Sum the count tables of several chunks; all chunks need the same thresholds and levels."""
    if not tables:
        raise ValueError("no chunks to merge")
    first = tables[0]
    merged = {
        "thresholds": list(first["thresholds"]),
        "exposure_s": 0.0,
        "nsb": {
            level: {side: [0] * len(counts) for side, counts in sides.items()}
            for level, sides in first["nsb"].items()
        },
    }
    for index, table in enumerate(tables):
        if table["thresholds"] != first["thresholds"] or set(table["nsb"]) != set(
            first["nsb"]
        ):
            raise ValueError(
                f"chunk {index}: thresholds or NSB levels differ from chunk 0"
            )
        merged["exposure_s"] += float(table["exposure_s"])
        for level, sides in table["nsb"].items():
            for side, counts in sides.items():
                target = merged["nsb"][level][side]
                if len(counts) != len(target):
                    raise ValueError(
                        f"chunk {index}: {level}/{side} has a different length"
                    )
                for position, value in enumerate(counts):
                    target[position] += int(value)
    return merged


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--chunks", nargs="+", required=True, type=Path)
    parser.add_argument("--rate-margin", type=float, required=True)
    parser.add_argument("--min-rate-hz", type=float, required=True)
    args = parser.parse_args(argv)
    details_list = []
    for directory in args.chunks:
        path = directory / "details.json"
        if not path.is_file():
            raise SystemExit(f"missing chunk result: {path}")
        details_list.append(json.loads(path.read_text(encoding="utf-8")))
    table = merge_tables([d["table"] for d in details_list])
    result = bc.analyse_table(
        table, margin=args.rate_margin, min_rate=args.min_rate_hz, proton_file=None
    )
    details = {
        **{
            k: v
            for k, v in details_list[0].items()
            if k not in ("points", "table", "events")
        },
        "events": sum(int(d["events"]) for d in details_list),
        "chunks": [str(c) for c in args.chunks],
        "chunk_events": [int(d["events"]) for d in details_list],
        "table": table,
        "details_analysis": result["details"],
        "safe_threshold_rule": result["details"]["safe_threshold_rule"],
    }
    common.write_results(result["metrics"], details, Path.cwd())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
