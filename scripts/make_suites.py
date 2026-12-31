"""Write the suites from the case files (their ``tier``, model version and requirements).

Run from the repository root: ``python3 scripts/make_suites.py``. Edit the case files, not the
generated suites. ``smoke.json`` and ``regression.json`` (obdeect-only cases for a laptop,
``environments/host.json``) are hand-written.

- ``acceptance.json``: the validation verdict, every ``tier: acceptance`` case except the model 7.0.0
  regression rows. Two subsets for cheaper runs: ``fast.json`` (needs only obdeect, python and the
  model files; run on every merge to obdeect ``main``) and ``acceptance-optics-scan.json``
  (multi-seed optics scans, hours per case).
- ``contracts.json``: ``tier: contract`` (software behaviour), ``studies.json``: ``tier: study``
  (record-only values), ``performance.json``: ``tier: performance`` (timing on a quiet host).
- ``model-7.0.0.json``: the model 7.0.0 regression rows (id ends ``-7.0.0``, name says
  "regression"): copies of 8.0.0 cases kept to see model-version changes. Cases that exist only at
  7.0.0 (SCT) are acceptance cases.
- ``full.json``: every case of every tier, as the list of the tier suites.
  ``acceptance-container.json``, the suite of a container (HTCondor) run, is the same list. Timings
  of performance cases from a shared node are not comparable with a quiet host.
- ``camera.json`` (``cases/camera``) and ``shower.json`` (``cases/shower``): gated cases of one
  directory; the launcher selects their environments by suite name.
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from obdeect_validation.runner import load_case_file

HOST_REQUIREMENTS = {"obdeect", "python3", "cc", "c++", "clang++", "g++"}
CONTAINER_PATHS = ("{reference}", "{validation}/inputs", "/validation/")
GENERATED = (
    "acceptance",
    "fast",
    "acceptance-optics-scan",
    "contracts",
    "studies",
    "performance",
    "model-7.0.0",
    "camera",
    "shower",
)


def _cases() -> list[tuple[Path, dict]]:
    """(file, case) for every case; a template file gives one entry per matrix row."""
    return [
        (path, case)
        for path in sorted((ROOT / "cases").rglob("*.json"))
        for case in load_case_file(path)
    ]


def is_host_only(case: dict) -> bool:
    """Needs only obdeect, python and files of this repository and the models."""
    text = json.dumps(case)
    return set(case.get("requires", [])) <= HOST_REQUIREMENTS and not any(
        path in text for path in CONTAINER_PATHS
    )


def suites_of(path: Path, case: dict) -> list[str]:
    tier = case.get("tier", "acceptance")
    regression = case["id"].endswith("-7.0.0") and "regression" in case["name"]
    names = []
    directory = path.relative_to(ROOT / "cases").parts[0]
    if tier == "study":
        return ["studies"]
    if tier == "performance":
        return ["performance"]
    if regression:
        names.append("model-7.0.0")
    elif tier == "contract":
        names.append("contracts")
    else:
        names.append("acceptance")
        if case["id"].startswith("optics.scan-"):
            names.append("acceptance-optics-scan")
        elif is_host_only(case):
            names.append("fast")
    if directory in ("camera", "shower"):
        names.append(directory)
    return names


#: Disjoint suites that together hold every case.
TIER_SUITES = ("acceptance", "contracts", "studies", "performance", "model-7.0.0")


def build() -> dict[str, list[str]]:
    """Suite entries: a file once if all its cases go to the suite, else ``file#case-id``."""
    members: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    per_file: dict[str, int] = defaultdict(int)
    for path, case in _cases():
        relative = "../" + path.relative_to(ROOT).as_posix()
        per_file[relative] += 1
        for name in suites_of(path, case):
            members[name][relative].append(case["id"])
    suites: dict[str, list[str]] = {name: [] for name in GENERATED}
    for name, files in members.items():
        entries = suites[name]
        for relative, ids in files.items():
            if len(ids) == per_file[relative]:
                entries.append(relative)
            else:
                entries.extend(f"{relative}#{case_id}" for case_id in ids)
    for name in ("full", "acceptance-container"):
        suites[name] = [f"{tier}.json" for tier in TIER_SUITES]
    return suites


def main() -> None:
    for name, cases in build().items():
        (ROOT / "suites" / f"{name}.json").write_text(
            json.dumps({"id": name, "cases": cases}, indent=2) + "\n", encoding="utf-8"
        )
        print(f"suites/{name}.json: {len(cases)} entries")


if __name__ == "__main__":
    main()
