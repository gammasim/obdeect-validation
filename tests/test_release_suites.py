"""The suites are generated from the case tiers and cover every case."""

import importlib.util
import json
from pathlib import Path

from obdeect_validation.runner import load_case_file, load_suite

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "make_suites", ROOT / "scripts/make_suites.py"
)
make_suites = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(make_suites)


def _ids(name: str) -> set[str]:
    return {
        case["id"] for case in load_suite(ROOT / "suites" / f"{name}.json")["cases"]
    }


def test_generated_suites_are_up_to_date():
    for name, entries in make_suites.build().items():
        committed = json.loads((ROOT / "suites" / f"{name}.json").read_text())["cases"]
        assert committed == entries, f"suites/{name}.json: run scripts/make_suites.py"


def test_every_case_is_in_exactly_one_tier_suite():
    tiers = ("acceptance", "contracts", "studies", "performance", "model-7.0.0")
    seen: dict[str, str] = {}
    for name in tiers:
        for case_id in _ids(name):
            assert case_id not in seen, f"{case_id} in {seen.get(case_id)} and {name}"
            seen[case_id] = name
    all_ids = {
        case["id"]
        for path in (ROOT / "cases").rglob("*.json")
        for case in load_case_file(path)
    }
    assert set(seen) == all_ids


def test_container_and_full_suites_have_every_case():
    all_ids = {
        case["id"]
        for path in (ROOT / "cases").rglob("*.json")
        for case in load_case_file(path)
    }
    assert _ids("full") == _ids("acceptance-container") == all_ids


def test_acceptance_subsets():
    assert _ids("fast") | _ids("acceptance-optics-scan") <= _ids("acceptance")
    assert not _ids("fast") & _ids("acceptance-optics-scan")


def test_acceptance_covers_the_telescope_types_in_camera_and_optics():
    expected = {"LSTN-01", "LSTS-01", "MSTN-02", "MSTS-02", "SSTS-01"}
    camera, optics = set(), set()
    for case in load_suite(ROOT / "suites/acceptance.json")["cases"]:
        text = json.dumps(case["commands"])
        if not case["id"].startswith(("camera.", "optics.")):
            continue
        found = {
            name
            for name in expected
            if name in text or name.lower().replace("-", "") in text
        }
        (camera if case["id"].startswith("camera.") else optics).update(found)
    assert expected <= camera
    assert expected <= optics


def test_hand_written_suites_load():
    for name in ("smoke", "regression"):
        assert load_suite(ROOT / "suites" / f"{name}.json")["cases"]
