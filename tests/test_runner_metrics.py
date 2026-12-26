import json
import sys
from pathlib import Path

from obdeect_validation import runner


def test_commands_sharing_a_directory_keep_all_metrics(tmp_path: Path) -> None:
    def write(name: str) -> dict:
        code = f"import json; json.dump({{'{name}': 1}}, open('metrics.json', 'w'))"
        return {"name": name, "argv": [sys.executable, "-c", code]}

    case = {
        "id": "two-writers",
        "commands": [write("first"), write("second")],
        "metrics": [
            {"metric": "first", "expected": 1, "atol": 0},
            {"metric": "second", "expected": 1, "atol": 0},
        ],
    }
    path = tmp_path / "case.json"
    path.write_text(json.dumps(case))

    result = runner.run(None, path, tmp_path / "out", None)["cases"][0]

    assert result["status"] == "PASS", result.get("metric_error")
