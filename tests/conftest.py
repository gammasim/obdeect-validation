"""Fixtures shared by several test modules."""

import importlib.util
import json
from pathlib import Path

import pytest

from obdeect_validation.adapters import camera_chunks

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def make_case_jobs():
    """The HTCondor job writer (a script in containers/htcondor, not part of the package)."""
    path = ROOT / "containers" / "htcondor" / "make_case_jobs.py"
    spec = importlib.util.spec_from_file_location("make_case_jobs", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def write_chunk_dir(tmp_path):
    """Write the output directory of one finished chunk job: event data and metrics."""

    def write(name, data, complete=1):
        directory = tmp_path / name
        directory.mkdir()
        camera_chunks.save_chunk_data(directory, data)
        metrics = {"candidate_pipeline_complete": complete}
        (directory / "metrics.json").write_text(json.dumps(metrics), encoding="utf-8")
        return directory

    return write
