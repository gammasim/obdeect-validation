"""Write case, template and suite JSON compactly: a list or object that fits on one line stays on it.

python3 scripts/format_json.py FILE...
"""

import json
import sys
from pathlib import Path

WIDTH = 100


def dumps(value, indent: int = 0, column: int = 0) -> str:
    """``indent``: nesting indentation; ``column``: where the value starts on its first line."""
    inline = json.dumps(value, ensure_ascii=False)
    if (
        column + len(inline) <= WIDTH
        or not isinstance(value, (list, dict))
        or not value
    ):
        return inline
    pad = " " * (indent + 2)
    if isinstance(value, list) and not any(
        isinstance(item, (list, dict)) for item in value
    ):
        # Plain values (an argv): as many per line as fit.
        lines, line = [], pad
        for item in value:
            text = json.dumps(item, ensure_ascii=False) + ","
            if line != pad and len(line) + 1 + len(text) > WIDTH:
                lines.append(line)
                line = pad
            line += ("" if line == pad else " ") + text
        lines.append(line)
        return "[\n" + "\n".join(lines)[:-1] + "\n" + " " * indent + "]"
    if isinstance(value, list):
        items = [pad + dumps(item, indent + 2, indent + 2) for item in value]
    else:
        items = []
        for key, item in value.items():
            prefix = json.dumps(key, ensure_ascii=False) + ": "
            items.append(
                pad + prefix + dumps(item, indent + 2, indent + 2 + len(prefix))
            )
    opening, closing = ("[", "]") if isinstance(value, list) else ("{", "}")
    return opening + "\n" + ",\n".join(items) + "\n" + " " * indent + closing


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
