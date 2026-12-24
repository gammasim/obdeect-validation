"""Split a CORSIKA IACT (EventIO) file into contiguous shower ranges for chunked chains.

The chains of the shower cases (CORSIKA -> obdeect -> sim_telarray) cost time in proportion to the
showers they process, and neither sim_telarray (MAXIMUM_EVENTS stops, no skip) nor the obdeect CLI
can start at a given shower. A chunk is therefore a file of its own: the run header, the input card
and the telescope definition, the EventHeader blocks of the showers of the chunk (whole showers only,
so the camera event keys of camera_chunks-style reuse counting stay intact), and the run end. Bytes
are copied unchanged, so the event numbers of the chunk are those of the input.

The shower ranges are balanced by bytes at shower boundaries: chunk k holds the showers whose
EventHeader starts in [k / N, (k + 1) / N) of the event bytes, rounded to a shower boundary.

Usage: python -m obdeect_validation.adapters.iact_split --input FILE --chunks N --index K --output FILE
"""

from __future__ import annotations

import argparse
import bisect
import json
import os
from dataclasses import dataclass
from pathlib import Path

from eventio.base import EventIOFile, is_gzip, is_zstd
from eventio.iact import EventHeader, RunEnd

#: Seed step between chunks of one case: chunk k runs sim_telarray and obdeect with seeds + SEED_STEP * k.
SEED_STEP = 100
#: Partial per-event data of a chunk run (shower_chunks); kept with the results.
CHUNK_DATA = "chunk_data.npz"
COPY_BLOCK = 64 * 1024 * 1024


@dataclass(frozen=True)
class Layout:
    """Byte layout of an uncompressed IACT file: prefix (run header ... first EventHeader), one start
    offset and event number per EventHeader, the RunEnd offset and the file size."""

    size: int
    prefix_end: int
    run_end: int
    starts: tuple[int, ...]
    numbers: tuple[int, ...]

    @property
    def shower_starts(self) -> list[int]:
        """Byte offsets of the first EventHeader of each shower (reuses of a shower are consecutive)."""
        return [
            start
            for i, start in enumerate(self.starts)
            if i == 0 or self.numbers[i] != self.numbers[i - 1]
        ]

    @property
    def shower_indices(self) -> list[int]:
        """Index into starts of the first EventHeader of each shower."""
        return [
            i
            for i in range(len(self.starts))
            if i == 0 or self.numbers[i] != self.numbers[i - 1]
        ]


def layout(path: Path | str) -> Layout:
    """Scan the EventIO headers of an uncompressed IACT file (payloads are not read)."""
    path = Path(path)
    if is_gzip(str(path)) or is_zstd(str(path)):
        raise ValueError(f"{path}: compressed IACT files cannot be split by byte range")
    starts, numbers = [], []
    prefix_end = run_end = None
    reader = EventIOFile(str(path))
    try:
        while True:
            position = reader._next_header_pos
            try:
                obj = next(reader)
            except StopIteration:
                break
            if isinstance(obj, EventHeader):
                if prefix_end is None:
                    prefix_end = position
                starts.append(position)
                numbers.append(int(obj.parse()["event_number"]))
            elif isinstance(obj, RunEnd):
                run_end = position
    finally:
        reader._finalize()
    if not starts or run_end is None:
        raise ValueError(f"{path}: no showers or no run end")
    if run_end < starts[-1]:
        raise ValueError(f"{path}: run end before the last shower")
    return Layout(
        size=os.path.getsize(path),
        prefix_end=prefix_end,
        run_end=run_end,
        starts=tuple(starts),
        numbers=tuple(numbers),
    )


def plan(info: Layout, chunks: int) -> list[tuple[int, int]]:
    """Shower index ranges [first, stop) of the chunks, balanced by bytes at shower boundaries."""
    if chunks < 1:
        raise ValueError("at least one chunk")
    shower_at = info.shower_indices  # index into starts of each shower
    shower_bytes = [info.starts[i] for i in shower_at]
    n_showers = len(shower_at)
    if chunks > n_showers:
        raise ValueError(f"{chunks} chunks but only {n_showers} showers")
    first_byte, last_byte = info.prefix_end, info.run_end
    cuts = [0]
    for k in range(1, chunks):
        target = first_byte + (last_byte - first_byte) * k / chunks
        cut = bisect.bisect_left(shower_bytes, target)
        # Keep every chunk non-empty and the cuts strictly increasing.
        cut = min(max(cut, cuts[-1] + 1), n_showers - (chunks - k))
        cuts.append(cut)
    cuts.append(n_showers)
    return [(cuts[k], cuts[k + 1]) for k in range(chunks)]


def chunk_bytes(info: Layout, chunks: int, index: int) -> tuple[int, int]:
    """Byte range [start, stop) of the showers of chunk index (of chunks)."""
    if not 0 <= index < chunks:
        raise ValueError(f"chunk index {index} outside 0..{chunks - 1}")
    first, stop = plan(info, chunks)[index]
    shower_at = info.shower_indices
    start_byte = info.starts[shower_at[first]]
    stop_byte = info.starts[shower_at[stop]] if stop < len(shower_at) else info.run_end
    return start_byte, stop_byte


def split(source: Path | str, chunks: int, index: int, output: Path | str) -> dict:
    """Write chunk index of chunks of source to output; returns the summary (showers, events, bytes)."""
    source, output = Path(source), Path(output)
    info = layout(source)
    first, stop = plan(info, chunks)[index]
    start_byte, stop_byte = chunk_bytes(info, chunks, index)
    with source.open("rb") as src, output.open("wb") as dst:
        for begin, end in (
            (0, info.prefix_end),
            (start_byte, stop_byte),
            (info.run_end, info.size),
        ):
            _copy(src, dst, begin, end)
    shower_numbers = [info.numbers[i] for i in info.shower_indices[first:stop]]
    events = sum(1 for start in info.starts if start_byte <= start < stop_byte)
    return {
        "source": str(source),
        "chunk": index,
        "chunks": chunks,
        "showers": stop - first,
        "shower_event_numbers": [shower_numbers[0], shower_numbers[-1]]
        if shower_numbers
        else [],
        "event_headers": events,
        "bytes": output.stat().st_size,
    }


def _copy(src, dst, begin: int, end: int) -> None:
    src.seek(begin)
    remaining = end - begin
    while remaining > 0:
        block = src.read(min(COPY_BLOCK, remaining))
        if not block:
            raise OSError("unexpected end of the IACT file")
        dst.write(block)
        remaining -= len(block)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--chunks", required=True, type=int)
    parser.add_argument("--index", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    summary = split(args.input, args.chunks, args.index, args.output)
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
