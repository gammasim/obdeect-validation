"""The LST Hillas matrix passes the telescope azimuth that matches each input's shower header."""

from pathlib import Path

import pytest

from obdeect_validation import runner

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases" / "lst" / "hillas-8.0.0.json"


def _expanded():
    return runner.load_case_file(CASE)


def _azimuth_of(case: dict) -> str:
    argv = next(
        c["argv"] for c in case["commands"] if c["name"] == "shower-chain-params"
    )
    return argv[argv.index("--azimuth") + 1]


def test_every_row_sets_an_azimuth_value():
    cases = _expanded()
    assert len(cases) == 10
    for case in cases:
        assert _azimuth_of(case) in ("0", "180"), case["id"]


def test_az180_row_uses_azimuth_zero():
    cases = {c["id"]: c for c in _expanded()}
    assert _azimuth_of(cases["lst.shw.hillas-lstn01-az180-8.0.0"]) == "0"
    assert _azimuth_of(cases["lst.shw.hillas-lstn01-gamma20-8.0.0"]) == "180"


@pytest.mark.parametrize("case", _expanded(), ids=lambda c: c["id"])
def test_azimuth_matches_the_input_header(case):
    chain_optics = pytest.importorskip("obdeect_validation.adapters.chain_optics")
    input_path = Path(
        case["commands"][-1]["argv"][
            case["commands"][-1]["argv"].index("--input") + 1
        ].replace("{validation}", str(ROOT))
    )
    if not input_path.is_file():
        pytest.skip(f"input not available: {input_path}")
    try:
        header = chain_optics.header_pointing(input_path)
    except (OSError, ImportError) as error:
        pytest.skip(f"cannot read the shower header: {error}")
    if not header["azimuth_fixed"]:
        pytest.skip("diffuse input: the shower header has no fixed azimuth")
    assert float(_azimuth_of(case)) == pytest.approx(header["telescope_azimuth_deg"])
