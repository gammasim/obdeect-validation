"""Regenerate fixtures/plan-coverage.json from the element plans (validation-plan/*.md).

Every table row starting with a plan test id (`| LST-IMP-01 |`) is one plan test. Element and
stage come from scripts/report_layout.json ("coverage": plan file names, token map, overrides).

    python scripts/extract_plan_coverage.py [PLAN_DIR] [OUTPUT]
"""

import argparse
import json
import re
from pathlib import Path

ROW = re.compile(r"^\| ([A-Z]{2,4}-[A-Z]{2,4}-[0-9]{2}) \|", re.MULTILINE)
ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parent
DEFAULT_PLAN_DIR = (
    WORKSPACE / "project-notes/projects/cta/202612/obdeect-validation/validation-plan"
)
DEFAULT_OUTPUT = ROOT / "fixtures" / "plan-coverage.json"
LAYOUT = ROOT / "scripts" / "report_layout.json"


def extract(plan_dir: Path, coverage: dict) -> dict:
    """Plan test ids per element: {"elements": {element: [{id, stage, file}, ...]}}."""
    overrides = coverage.get("plan_stage_overrides", {})
    tokens = coverage["plan_tokens"]
    elements: dict[str, list[dict]] = {}
    seen: dict[str, str] = {}
    for filename, element in coverage["plan_files"].items():
        path = plan_dir / filename
        if not path.is_file():
            raise FileNotFoundError(path)
        for test_id in ROW.findall(path.read_text(encoding="utf-8")):
            if test_id in seen:
                raise ValueError(f"{test_id} in {filename} and {seen[test_id]}")
            seen[test_id] = filename
            token = test_id.split("-")[1]
            stage = overrides.get(test_id, tokens.get(token))
            if stage is None:
                raise ValueError(f"{test_id}: no stage for token {token}")
            elements.setdefault(element, []).append(
                {"id": test_id, "stage": stage, "file": filename}
            )
    return {
        "source": "validation-plan/*.md, rows '| <ID> |' (scripts/extract_plan_coverage.py)",
        "elements": {key: elements[key] for key in sorted(elements)},
    }


def dumps(data: dict) -> str:
    """JSON with one line per plan test."""
    blocks = []
    for element, rows in data["elements"].items():
        body = ",\n".join("      " + json.dumps(row) for row in rows)
        blocks.append(f"    {json.dumps(element)}: [\n{body}\n    ]")
    return (
        "{\n"
        f'  "source": {json.dumps(data["source"])},\n'
        '  "elements": {\n' + ",\n".join(blocks) + "\n  }\n}\n"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("plan_dir", nargs="?", type=Path, default=DEFAULT_PLAN_DIR)
    parser.add_argument("output", nargs="?", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    layout = json.loads(LAYOUT.read_text(encoding="utf-8"))
    data = extract(args.plan_dir, layout["coverage"])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(dumps(data), encoding="utf-8")
    total = sum(len(rows) for rows in data["elements"].values())
    print(f"{total} plan test ids -> {args.output}")


if __name__ == "__main__":
    main()
