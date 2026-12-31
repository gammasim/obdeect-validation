"""JSON layout of case, template, suite and baseline files: what fits on one line stays on it."""

import json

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
