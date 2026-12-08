"""Structure of sim_telarray (hessio) EventIO files and its comparison between two productions.

Two views of a ``.simtel`` or ``.simtel.zst`` file:

* ``block_counts``: how many EventIO objects of each type there are at each nesting depth (the
  "how the file looks" check: the same block types in the same numbers).
* ``event_table``: per MC event, whether it was stored as an array event, the telescopes with data
  and the trigger multiplicity (the physics view: which telescopes triggered).

Both views use pyeventio only; nothing here depends on sim_telarray or obdeect.
"""

from __future__ import annotations

import collections
import os
import tempfile
from pathlib import Path

#: Nesting depth that block_counts descends to (0 = top level of the file).
MAX_DEPTH = 3


def _plain(path):
    """The path of an uncompressed copy of the file (zstd files are expanded to a temporary file)."""
    path = Path(path)
    if path.suffix != ".zst":
        return path, False
    import zstandard

    handle, name = tempfile.mkstemp(suffix=".simtel")
    with os.fdopen(handle, "wb") as out, path.open("rb") as source:
        zstandard.ZstdDecompressor().copy_stream(source, out)
    return Path(name), True


def _walk(obj, depth, counts):
    counts[(depth, type(obj).__name__)] += 1
    if depth >= MAX_DEPTH:
        return
    try:
        children = list(obj)
    except Exception:  # noqa: BLE001  leaf blocks do not iterate (pyeventio raises per type)
        return
    for child in children:
        _walk(child, depth + 1, counts)


def block_counts(path):
    """Counter of (depth, block type name) over the whole file."""
    from eventio import EventIOFile

    plain, temporary = _plain(path)
    counts = collections.Counter()
    try:
        with EventIOFile(plain) as source:
            for obj in source:
                _walk(obj, 0, counts)
    finally:
        if temporary:
            plain.unlink()
    return counts


def event_table(path):
    """Per MC event (shower id, array index): telescopes with data and trigger information.

    Returns a list of dicts in file order: ``shower`` (CORSIKA event number), ``index`` (array
    index of the reuse), ``stored`` (an array event is in the file), ``telescopes`` (sorted
    telescope ids with a telescope event) and ``triggered`` (telescope ids of the central trigger).
    """
    from eventio.simtel import SimTelFile

    plain, temporary = _plain(path)
    rows = []
    try:
        with SimTelFile(plain) as source:
            for event in source:
                header = event.get("mc_event", {})
                rows.append(
                    {
                        "shower": int(header.get("shower_num", -1)),
                        "index": int(header.get("event", -1)),
                        "stored": True,
                        "telescopes": sorted(
                            int(t) for t in event.get("telescope_events", {})
                        ),
                        "triggered": sorted(
                            int(t)
                            for t in event.get("trigger_information", {}).get(
                                "triggered_telescopes", []
                            )
                        ),
                    }
                )
    finally:
        if temporary:
            plain.unlink()
    return rows


def compare_counts(reference, candidate):
    """Rows (depth, type, reference count, candidate count) over the union of both files."""
    keys = sorted(set(reference) | set(candidate))
    return [(k[0], k[1], reference.get(k, 0), candidate.get(k, 0)) for k in keys]


def missing_types(reference, candidate):
    """Block types that the reference has and the candidate does not (and the reverse)."""
    ref = {k[1] for k in reference}
    cand = {k[1] for k in candidate}
    return sorted(ref - cand), sorted(cand - ref)


def format_table(rows):
    """Plain-text table of compare_counts rows; differences are marked."""
    lines = [f"{'depth':<6}{'block':<28}{'reference':>10}{'candidate':>10}"]
    for depth, name, ref, cand in rows:
        mark = "" if ref == cand else "  <--"
        lines.append(f"{depth:<6}{name:<28}{ref:>10}{cand:>10}{mark}")
    return "\n".join(lines)
