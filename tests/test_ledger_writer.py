"""Ledger tamper case: the stream Writer refuses a backward efficiency status step (needs obdeect)."""

import pytest

obdeect_stream = pytest.importorskip("obdeect.stream")

from obdeect_validation.adapters import ledger_tamper as lt  # noqa: E402


def _source(path):
    """A minimal valid stream: one run with a mirror efficiency status (not the factor under test), one event."""
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", {})
        writer.write(
            "efficiency_status",
            {"factors": "mirror_reflectivity", "mirror_reflectivity.state": "applied"},
        )
        writer.write("event", {})
        writer.write("event_end", {})
        writer.write("run_end", {})
    return path


def test_writer_refuses_envelope_then_pending(tmp_path):
    source = _source(tmp_path / "src.pst")
    error = lt.write_checked(
        source, tmp_path / "bad.pst", lt.sequence_editor("envelope", "pending")
    )
    assert error is not None
    assert lt.WRITER_REFUSAL in error


def test_writer_accepts_pending_then_envelope(tmp_path):
    source = _source(tmp_path / "src.pst")
    assert (
        lt.write_checked(
            source, tmp_path / "ok.pst", lt.sequence_editor("pending", "envelope")
        )
        is None
    )
    assert any(
        r["type"] == "efficiency_status"
        for r in obdeect_stream.Reader(str(tmp_path / "ok.pst"))
    )
