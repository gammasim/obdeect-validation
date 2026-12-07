"""Write the acceptance suites (model 8.0.0) from the case files.

Run from the repository root: ``python3 scripts/make_suites.py``. The suites are generated so
that every acceptance case is in exactly one element suite and in ``acceptance.json``; edit the
case files, not the generated suites.

- ``acceptance-<element>.json``: the acceptance cases of one element (element from the case id,
  using ``element_rules`` of ``scripts/report_layout.json``; a case of several elements goes to
  the first one).
- ``acceptance.json``: all acceptance cases.
- ``fast.json``: acceptance cases that need only obdeect (no sim_telarray, LightEmission,
  CORSIKA or simtools runs); run on every merge to obdeect ``main``.
- ``acceptance-container.json``: the other acceptance cases except the optics scans (container).
- ``acceptance-optics-scan.json``: the multi-seed optics scans (container, hours per case).

Acceptance cases are the element cases (``lst.``, ``mst.``, ``flashcam.``, ``nectarcam.``,
``sst.``, ``site.``, ``cal.``), the model-8.0.0 camera, chain and optics cases and the model-free
format, propagation and light-source cases of the full suite. Smoke cases, SCT cases and the
7.0.0 cases (regression, ``full.json``) are not acceptance cases.
"""

from __future__ import annotations

import fnmatch
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ELEMENT_PREFIXES = ("lst.", "mst.", "flashcam.", "nectarcam.", "sst.", "site.", "cal.")
VERSIONED_DIRS = ("camera", "chain", "optics")
MODEL_FREE_PREFIXES = (
    "stream.",
    "propagation.",
    "sources.",
    "robustness.",
    "determinism.",
)
HOST_REQUIREMENTS = {"obdeect", "python3", "cc", "c++", "clang++", "g++"}


def _cases() -> list[tuple[Path, dict]]:
    return [
        (path, json.loads(path.read_text(encoding="utf-8")))
        for path in sorted((ROOT / "cases").rglob("*.json"))
    ]


def _full_suite_ids() -> set[str]:
    full = json.loads((ROOT / "suites/full.json").read_text(encoding="utf-8"))
    ids = set()
    for entry in full["cases"]:
        case = json.loads(
            (ROOT / "suites" / entry).resolve().read_text(encoding="utf-8")
        )
        ids.add(case["id"])
    return ids


def is_acceptance(path: Path, case: dict, full_ids: set[str]) -> bool:
    case_id = case["id"]
    if "smoke" in case_id or "sct" in case_id:
        return False
    if case_id.startswith(ELEMENT_PREFIXES):
        return True
    if path.parent.name in VERSIONED_DIRS:
        return "8.0.0" in case_id or case_id.startswith("optics.scan-")
    return case_id.startswith(MODEL_FREE_PREFIXES) and case_id in full_ids


def is_host_only(case: dict) -> bool:
    """Element case that needs only obdeect and files of this repository and the models."""
    text = json.dumps(case)
    requires = set(case.get("requires", []))
    container_paths = ("{reference}", "{validation}/inputs", "/validation/")
    return (
        case["id"].startswith(ELEMENT_PREFIXES)
        and requires <= HOST_REQUIREMENTS
        and not any(path in text for path in container_paths)
    )


def element(case_id: str, rules: list[dict]) -> str:
    for rule in rules:
        if fnmatch.fnmatchcase(case_id, rule["pattern"]):
            return rule["elements"][0] if rule["elements"] else "framework"
    return "framework"


def build() -> dict[str, list[str]]:
    rules = json.loads(
        (ROOT / "scripts/report_layout.json").read_text(encoding="utf-8")
    )
    full_ids = _full_suite_ids()
    suites: dict[str, list[str]] = {
        "acceptance": [],
        "fast": [],
        "acceptance-container": [],
        "acceptance-optics-scan": [],
    }
    for path, case in _cases():
        if not is_acceptance(path, case, full_ids):
            continue
        relative = "../" + path.relative_to(ROOT).as_posix()
        suites["acceptance"].append(relative)
        suites.setdefault(
            "acceptance-" + element(case["id"], rules["element_rules"]), []
        ).append(relative)
        if is_host_only(case):
            suites["fast"].append(relative)
        elif case["id"].startswith("optics.scan-"):
            suites["acceptance-optics-scan"].append(relative)
        else:
            suites["acceptance-container"].append(relative)
    return suites


def main() -> None:
    for name, cases in sorted(build().items()):
        (ROOT / "suites" / f"{name}.json").write_text(
            json.dumps({"id": name, "cases": cases}, indent=2) + "\n", encoding="utf-8"
        )
        print(f"suites/{name}.json: {len(cases)} cases")


if __name__ == "__main__":
    main()
