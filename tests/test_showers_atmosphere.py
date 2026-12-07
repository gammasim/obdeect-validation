"""Atmosphere-table option of chain_optics (showers): default unchanged, explicit table recorded."""

import argparse

import pytest

from obdeect_validation.adapters import chain_optics as co


def test_default_atmosphere_record_is_unit_table():
    record = co.atmosphere_record(None)
    assert record["reference"] == "unit table (optical depth 0)"


def test_explicit_atmosphere_table_is_used_and_recorded(tmp_path):
    table = tmp_path / "table.dat"
    table.write_text("300 0.5\n")
    assert co.atmosphere_table(tmp_path, table) == table.resolve()
    record = co.atmosphere_record(table)
    assert record["file"] == str(table.resolve())
    assert "obdeect atmosphere stage is not exercised" in record["candidate"]


def test_missing_atmosphere_table_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        co.atmosphere_table(tmp_path, tmp_path / "absent.dat")


def test_chain_optics_accepts_atmosphere_table_option(tmp_path):
    parser = argparse.ArgumentParser()
    co._add_arguments(parser)
    args = parser.parse_args(
        ["--config", "c.cfg", "--atmosphere-table", str(tmp_path / "t.dat")]
    )
    assert args.atmosphere_table == tmp_path / "t.dat"
    assert parser.parse_args(["--config", "c.cfg"]).atmosphere_table is None
