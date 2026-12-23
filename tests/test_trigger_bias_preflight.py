"""Preflight of the trigger bias adapter: obdeect camera run must know --trigger-only (mocked subprocess)."""

import subprocess

import pytest

from obdeect_validation.adapters import trigger_bias_run as tbr


class _Done:
    def __init__(self, stdout="", stderr="", returncode=0):
        self.stdout, self.stderr, self.returncode = stdout, stderr, returncode


def _mock_run(monkeypatch, result=None, error=None):
    calls = []

    def fake_run(argv, **kwargs):
        calls.append(argv)
        if error is not None:
            raise error
        return result

    monkeypatch.setattr(tbr.subprocess, "run", fake_run)
    return calls


def test_preflight_accepts_new_obdeect(monkeypatch):
    help_text = "usage: obdeect camera run [-h] --trigger-only --workers N\n"
    calls = _mock_run(monkeypatch, _Done(stdout=help_text))
    tbr.preflight_obdeect()
    assert calls == [["obdeect", "camera", "run", "--help"]]


def test_preflight_rejects_old_obdeect(monkeypatch):
    help_text = "usage: obdeect camera run [-h] --output OUT --workers N\n"
    _mock_run(monkeypatch, _Done(stdout=help_text))
    with pytest.raises(RuntimeError) as excinfo:
        tbr.preflight_obdeect()
    assert str(excinfo.value) == (
        "obdeect too old: camera run has no --trigger-only (needs obdeect >= ff09bed); "
        "rebuild the image"
    )


def test_preflight_rejects_when_subcommand_missing_from_stderr(monkeypatch):
    _mock_run(monkeypatch, _Done(stderr="error: invalid choice: 'run'\n", returncode=2))
    with pytest.raises(RuntimeError, match="obdeect too old"):
        tbr.preflight_obdeect()


def test_preflight_reports_missing_binary(monkeypatch):
    _mock_run(monkeypatch, error=FileNotFoundError("obdeect"))
    with pytest.raises(RuntimeError, match="cannot run 'obdeect'"):
        tbr.preflight_obdeect()


def test_analyse_stops_before_any_run_when_obdeect_is_old(monkeypatch, tmp_path):
    _mock_run(monkeypatch, _Done(stdout="no flag here\n"))
    called = []
    monkeypatch.setattr(tbr.cc, "setup_from_args", lambda args: called.append(args))
    with pytest.raises(RuntimeError, match="rebuild the image"):
        tbr.analyse(tmp_path, args=None)
    assert called == []


def test_subprocess_module_is_used(monkeypatch):
    # The preflight uses subprocess.run with captured output (no shell, no check).
    seen = {}

    def fake_run(argv, **kwargs):
        seen.update(kwargs)
        return _Done(stdout="--trigger-only")

    monkeypatch.setattr(subprocess, "run", fake_run)
    tbr.preflight_obdeect()
    assert seen["capture_output"] is True and seen["check"] is False
