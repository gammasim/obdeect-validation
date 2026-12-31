"""Write case, template and suite JSON compactly: a list or object that fits on one line stays on it.

python3 scripts/format_json.py FILE...
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from obdeect_validation.compact_json import dumps

DEFAULTS = {"reference": 0, "power_factor": 4}


def drop_defaults(value):
    """Remove equivalence settings equal to the runner defaults."""
    if isinstance(value, list):
        return [drop_defaults(item) for item in value]
    if not isinstance(value, dict):
        return value
    value = {key: drop_defaults(item) for key, item in value.items()}
    if isinstance(value.get("equivalence"), dict):
        value["equivalence"] = {
            key: item
            for key, item in value["equivalence"].items()
            if DEFAULTS.get(key, object()) != item
        }
    return value


def main() -> None:
    for name in sys.argv[1:]:
        path = Path(name)
        value = drop_defaults(json.loads(path.read_text(encoding="utf-8")))
        text = dumps(value) + "\n"
        if json.loads(text) != value:  # layout only
            raise SystemExit(f"{path}: formatting changed the content")
        path.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
