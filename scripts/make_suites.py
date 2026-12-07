"""Write the acceptance suites (model 8.0.0) from the case files.

Run from the repository root: ``python3 scripts/make_suites.py``. The suites are generated so
that every acceptance case is in ``acceptance.json`` and in exactly one of the other three;
edit the case files, not the generated suites.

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

import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from obdeect_validation.runner import load_case_file  # noqa: E402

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
    """(file, case) for every case; a template file gives one entry per matrix row."""
    return [
        (path, case)
        for path in sorted((ROOT / "cases").rglob("*.json"))
        for case in load_case_file(path)
    ]


def _full_suite_ids() -> set[str]:
    full = json.loads((ROOT / "suites/full.json").read_text(encoding="utf-8"))
    ids = set()
    for entry in full["cases"]:
        path = (ROOT / "suites" / entry.partition("#")[0]).resolve()
        ids.update(case["id"] for case in load_case_file(path))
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


def build() -> dict[str, list[str]]:
    """Suite entries: a file once if all its cases go to the suite, else ``file#case-id``."""
    full_ids = _full_suite_ids()
    members: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    per_file: dict[str, int] = defaultdict(int)
    for path, case in _cases():
        relative = "../" + path.relative_to(ROOT).as_posix()
        per_file[relative] += 1
        if not is_acceptance(path, case, full_ids):
            continue
        names = ["acceptance"]
        if is_host_only(case):
            names.append("fast")
        elif case["id"].startswith("optics.scan-"):
            names.append("acceptance-optics-scan")
        else:
            names.append("acceptance-container")
        for name in names:
            members[name][relative].append(case["id"])
    suites: dict[str, list[str]] = {
        name: []
        for name in (
            "acceptance",
            "fast",
            "acceptance-container",
            "acceptance-optics-scan",
        )
    }
    for name, files in members.items():
        entries = suites[name]
        for relative, ids in files.items():
            if len(ids) == per_file[relative]:
                entries.append(relative)
            else:
                entries.extend(f"{relative}#{case_id}" for case_id in ids)
    return suites


def main() -> None:
    for name, cases in sorted(build().items()):
        (ROOT / "suites" / f"{name}.json").write_text(
            json.dumps({"id": name, "cases": cases}, indent=2) + "\n", encoding="utf-8"
        )
        print(f"suites/{name}.json: {len(cases)} cases")


if __name__ == "__main__":
    main()
