"""Configuration validation, command execution, and report writing."""

from __future__ import annotations

import copy
import hashlib
import html
import importlib.metadata
import json
import math
import os
import platform
import re
import shutil
import signal
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from . import __version__, gates

VARIANTS = ("null", "injection")

#: Case tiers. acceptance: physics or computational cross-check with at least one gate (the
#: validation verdict); contract: software behaviour (formats, determinism, robustness, model
#: import round trips); study: record-only values for the reader, never a verdict; performance:
#: run time and memory on a quiet host.
TIERS = ("acceptance", "contract", "study", "performance")

#: What an acceptance case compares obdeect with. analytic: closed form or numerical integral;
#: independent: a re-implementation that shares no code with obdeect; corsika, sim_telarray,
#: lightemission, simtools: the external program; measurement: a measured value.
REFERENCES = (
    "analytic",
    "independent",
    "corsika",
    "sim_telarray",
    "lightemission",
    "simtools",
    "measurement",
)


class ConfigError(ValueError):
    """Raised when a suite or case violates the documented JSON contract."""


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ConfigError(f"cannot read JSON config {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise ConfigError(f"{path}: top level must be a JSON object")
    return value


def _keys(
    value: dict[str, Any], required: set[str], allowed: set[str], where: str
) -> None:
    missing, extra = required - value.keys(), value.keys() - allowed
    if missing or extra:
        details = []
        if missing:
            details.append("missing " + ", ".join(sorted(missing)))
        if extra:
            details.append("unknown " + ", ".join(sorted(extra)))
        raise ConfigError(f"{where}: " + "; ".join(details))


def _string(value: Any, where: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ConfigError(f"{where}: expected a non-empty string")
    return value


def _chunks(value: Any, where: str) -> None:
    """Chunk definition of a case: ``count`` independent runs of ``events`` events each.

    Optics cases (simtools_validate_optics) have no events: their chunks are the offset items of
    the comparison (count only; see make_case_jobs._expand_optics_chunks).
    """
    if not isinstance(value, dict):
        raise ConfigError(f"{where}: expected an object")
    _keys(value, {"count"}, {"count", "events"}, where)
    for key in ("count", "events"):
        if key in value and (
            isinstance(value[key], bool)
            or not isinstance(value[key], int)
            or value[key] < 1
        ):
            raise ConfigError(f"{where}.{key}: expected a positive integer")
    if value["count"] < 2:
        raise ConfigError(f"{where}.count: a chunked case needs at least two chunks")


def validate_case(case: dict[str, Any], where: str = "case") -> dict[str, Any]:
    _keys(
        case,
        {"id", "commands"},
        {
            "id",
            "name",
            "tier",
            "reference",
            "requires",
            "inputs",
            "timeout",
            "commands",
            "metrics",
            "variants",
            "chunks",
        },
        where,
    )
    _string(case["id"], f"{where}.id")
    if case.get("tier", "acceptance") not in TIERS:
        raise ConfigError(f"{where}.tier: expected one of {', '.join(TIERS)}")
    if "reference" in case and case["reference"] not in REFERENCES:
        raise ConfigError(f"{where}.reference: expected one of {', '.join(REFERENCES)}")
    if "chunks" in case:
        _chunks(case["chunks"], f"{where}.chunks")
    if not isinstance(case["commands"], list) or not case["commands"]:
        raise ConfigError(f"{where}.commands: expected a non-empty list")
    if "name" in case:
        _string(case["name"], f"{where}.name")
    if "requires" in case:
        _require_list(case["requires"], f"{where}.requires")
    if "inputs" in case:
        _input_list(case["inputs"], f"{where}.inputs")
    _timeout(case.get("timeout", 3600), f"{where}.timeout")
    for i, command in enumerate(case["commands"]):
        label = f"{where}.commands[{i}]"
        if not isinstance(command, dict):
            raise ConfigError(f"{label}: expected an object")
        _keys(command, {"name", "argv"}, {"name", "argv", "timeout", "cwd"}, label)
        _string(command["name"], f"{label}.name")
        argv = command["argv"]
        if (
            not isinstance(argv, list)
            or not argv
            or any(not isinstance(arg, str) for arg in argv)
        ):
            raise ConfigError(f"{label}.argv: expected a non-empty list of strings")
        if not argv[0]:
            raise ConfigError(f"{label}.argv[0]: executable cannot be empty")
        if "timeout" in command:
            _timeout(command["timeout"], f"{label}.timeout")
        if "cwd" in command:
            rel = Path(_string(command["cwd"], f"{label}.cwd"))
            if rel.is_absolute() or ".." in rel.parts:
                raise ConfigError(
                    f"{label}.cwd: must stay within the case output directory"
                )
    metrics = case.get("metrics", [])
    if not isinstance(metrics, list):
        raise ConfigError(f"{where}.metrics: expected a list")
    for i, check in enumerate(metrics):
        _validate_check(check, f"{where}.metrics[{i}]")
    if "variants" in case:
        _validate_variants(
            case["variants"], case["commands"], metrics, f"{where}.variants"
        )
    return case


def _finite_number(value: Any, where: str) -> float:
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not math.isfinite(value)
    ):
        raise ConfigError(f"{where}: expected a finite number")
    return float(value)


def _validate_check(check: Any, label: str) -> None:
    """Metric check forms: tolerance, range (min and/or max), equivalence, or record-only."""
    if not isinstance(check, dict):
        raise ConfigError(f"{label}: expected an object")
    if "basis" in check:
        _string(check["basis"], f"{label}.basis")
    if "equivalence" in check:
        _keys(
            check,
            {"metric", "equivalence"},
            {"metric", "equivalence", "basis", "reason"},
            label,
        )
        _string(check["metric"], f"{label}.metric")
        if "reason" in check:
            _string(check["reason"], f"{label}.reason")
        eq = check["equivalence"]
        where = f"{label}.equivalence"
        if not isinstance(eq, dict):
            raise ConfigError(f"{where}: expected an object")
        _keys(
            eq,
            {"margin", "se_metric"},
            {"margin", "se_metric", "reference", "power_factor", "dof_metric"},
            where,
        )
        if "dof_metric" in eq:
            _string(eq["dof_metric"], f"{where}.dof_metric")
        if _finite_number(eq["margin"], f"{where}.margin") <= 0:
            raise ConfigError(f"{where}.margin: must be positive")
        _string(eq["se_metric"], f"{where}.se_metric")
        if "reference" in eq:
            _finite_number(eq["reference"], f"{where}.reference")
        if (
            "power_factor" in eq
            and _finite_number(eq["power_factor"], f"{where}.power_factor") <= 0
        ):
            raise ConfigError(f"{where}.power_factor: must be positive")
        return
    if "record" in check:
        _keys(
            check,
            {"metric", "record", "reason"},
            {"metric", "record", "reason"},
            label,
        )
        _string(check["metric"], f"{label}.metric")
        if check["record"] is not True:
            raise ConfigError(f"{label}.record: must be true")
        _string(check["reason"], f"{label}.reason")
        return
    if "min" in check or "max" in check:
        _keys(check, {"metric"}, {"metric", "min", "max", "basis"}, label)
        _string(check["metric"], f"{label}.metric")
        bounds = [
            _finite_number(check[key], f"{label}.{key}")
            for key in ("min", "max")
            if key in check
        ]
        if len(bounds) == 2 and bounds[0] > bounds[1]:
            raise ConfigError(f"{label}: min must not exceed max")
        return
    _keys(
        check,
        {"metric", "expected", "atol"},
        {"metric", "expected", "atol", "basis"},
        label,
    )
    _string(check["metric"], f"{label}.metric")
    for key in ("expected", "atol"):
        _finite_number(check[key], f"{label}.{key}")
    if check["atol"] < 0:
        raise ConfigError(f"{label}.atol: must be non-negative")


def _validate_variants(
    variants: Any, commands: list[Any], metrics: list[Any], where: str
) -> None:
    if not isinstance(variants, dict):
        raise ConfigError(f"{where}: expected an object")
    names = {command["name"] for command in commands}
    for name, spec in variants.items():
        label = f"{where}.{name}"
        if name not in VARIANTS:
            raise ConfigError(
                f"{where}: unknown variant {name!r}; expected one of {', '.join(VARIANTS)}"
            )
        if not isinstance(spec, dict):
            raise ConfigError(f"{label}: expected an object")
        _keys(
            spec,
            {"append_argv"},
            {"append_argv", "expect", "description", "detect"},
            label,
        )
        if "detect" in spec:
            gated = {m["metric"] for m in metrics if "record" not in m}
            detect = spec["detect"]
            if (
                not isinstance(detect, list)
                or not detect
                or any(not isinstance(name, str) for name in detect)
            ):
                raise ConfigError(
                    f"{label}.detect: expected a non-empty list of metrics"
                )
            unknown = sorted(set(detect) - gated)
            if unknown:
                raise ConfigError(
                    f"{label}.detect: not a gated metric of the case: {', '.join(unknown)}"
                )
        append = spec["append_argv"]
        if not isinstance(append, dict):
            raise ConfigError(f"{label}.append_argv: expected an object")
        for command_name, extra in append.items():
            if command_name not in names:
                raise ConfigError(
                    f"{label}.append_argv: unknown command {command_name!r}"
                )
            if not isinstance(extra, list) or any(
                not isinstance(arg, str) for arg in extra
            ):
                raise ConfigError(
                    f"{label}.append_argv.{command_name}: expected a list of strings"
                )
        if name == "injection":
            if spec.get("expect") != "FAIL":
                raise ConfigError(f'{label}.expect: must be "FAIL" for injection')
        elif "expect" in spec:
            raise ConfigError(f"{label}.expect: only allowed for injection")
        if "description" in spec:
            _string(spec["description"], f"{label}.description")


def _timeout(value: Any, where: str) -> float:
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not math.isfinite(value)
        or value <= 0
    ):
        raise ConfigError(f"{where}: expected a positive finite number")
    return float(value)


def _require_list(value: Any, where: str) -> list[str]:
    if not isinstance(value, list) or any(
        not isinstance(item, str) or not item for item in value
    ):
        raise ConfigError(f"{where}: expected a list of executable names")
    return value


def _input_list(value: Any, where: str) -> list[str]:
    if not isinstance(value, list) or any(
        not isinstance(item, str) or not item for item in value
    ):
        raise ConfigError(f"{where}: expected a list of input file paths")
    return value


_PLACEHOLDER = re.compile(r"\{\{(\w+)\}\}")


def _substitute(
    value: Any, row: dict[str, Any], where: str, partial: bool = False
) -> Any:
    """Replace ``{{name}}`` by ``row[name]``; a string that is only a placeholder keeps the type.

    partial: leave placeholders without a value in place (loops inside a template).
    A list element that is only a placeholder of a list value is spliced into the list
    (optional arguments of one matrix row).
    """
    if isinstance(value, str):
        whole = _PLACEHOLDER.fullmatch(value)
        if whole:
            if whole.group(1) not in row:
                if partial:
                    return value
                raise ConfigError(f"{where}: no matrix value for {value}")
            return row[whole.group(1)]

        def one(match: re.Match[str]) -> str:
            if match.group(1) not in row:
                if partial:
                    return match.group(0)
                raise ConfigError(f"{where}: no matrix value for {match.group(0)}")
            return str(row[match.group(1)])

        return _PLACEHOLDER.sub(one, value)
    if isinstance(value, list):
        items: list[Any] = []
        for item in value:
            new = _substitute(item, row, where, partial)
            splice = isinstance(item, str) and isinstance(new, list)
            items.extend(new if splice else [new])
        return items
    if isinstance(value, dict):
        return {
            _substitute(key, row, where, partial): _substitute(
                item, row, where, partial
            )
            for key, item in value.items()
        }
    return value


def _config_command(item: dict[str, Any], where: str) -> dict[str, Any]:
    """``{"sim_telarray_config": telescope, "site": site[, "model": version]}``: the command
    that writes the sim_telarray configuration to ``cfg/model/<version>/CTAO.cfg``."""
    keys = {"sim_telarray_config", "site"}
    _keys(item, keys, keys | {"model"}, f"{where} sim_telarray_config")
    return {
        "name": "generate-sim_telarray-config",
        "timeout": 900,
        "argv": [
            "simtools-generate-array-config",
            "--site",
            item["site"],
            "--array_element_list",
            item["sim_telarray_config"],
            "--model_version",
            item.get("model", "8.0.0"),
            "--simulation_models_path",
            "/models",
            "--output_path",
            "cfg",
        ],
    }


def _loops(value: Any, where: str) -> Any:
    """Expand the shorthand entries inside lists.

    ``{"for": {name: [values]}, "do": [items]}``: the items are repeated, in order, once per
    value with ``{{name}}`` replaced; several names step together (seeds, NSB levels, ...).
    ``{"records": {metric: reason}}``: one record-only check per metric.
    ``{"sim_telarray_config": ...}``: see _config_command.
    """
    if isinstance(value, dict):
        return {key: _loops(item, where) for key, item in value.items()}
    if not isinstance(value, list):
        return value
    items: list[Any] = []
    for item in value:
        if isinstance(item, dict) and "sim_telarray_config" in item:
            items.append(_config_command(item, where))
            continue
        if isinstance(item, dict) and "records" in item:
            _keys(item, {"records"}, {"records"}, f"{where} records")
            items.extend(
                {"metric": metric, "record": True, "reason": reason}
                for metric, reason in item["records"].items()
            )
            continue
        if not (isinstance(item, dict) and "for" in item):
            items.append(_loops(item, where))
            continue
        _keys(item, {"for", "do"}, {"for", "do"}, f"{where} loop")
        names = item["for"]
        if len({len(values) for values in names.values()}) != 1:
            raise ConfigError(f"{where}: loop lists must have one common length")
        for row in zip(*names.values()):
            known = dict(zip(names, row))
            items.extend(_substitute(_loops(item["do"], where), known, where, True))
    return items


def expand_cases(value: dict[str, Any], where: str) -> list[dict[str, Any]]:
    """Cases of one case file: the case itself, or one case per row of a template's matrix.

    A template file is ``{"template": <case with {{name}} placeholders>, "matrix": [rows]}``;
    each row maps placeholder names to values (telescope, site, file names, margins, ...).
    """
    value = _loops(value, where)
    if "template" not in value:
        return [validate_case(value, where)]
    _keys(value, {"template", "matrix"}, {"template", "matrix"}, where)
    rows = value["matrix"]
    if (
        not isinstance(rows, list)
        or not rows
        or not all(isinstance(r, dict) for r in rows)
    ):
        raise ConfigError(f"{where}.matrix: expected a non-empty list of objects")
    cases = []
    for i, row in enumerate(rows):
        spot = f"{where}.matrix[{i}]"
        case = _substitute(value["template"], row, spot)
        if "chunks" in row:  # a chunk definition belongs to the matrix row (one case)
            case["chunks"] = row["chunks"]
        # Optional per-row gate differences, explicit in the row: ``drop_metrics`` (metric names
        # removed from the template) and ``extra_metrics`` (checks appended).
        dropped = row.get("drop_metrics", [])
        if dropped:
            known = {check.get("metric") for check in case.get("metrics", [])}
            if not set(dropped) <= known:
                raise ConfigError(
                    f"{spot}.drop_metrics: not in the template: {sorted(set(dropped) - known)}"
                )
            case["metrics"] = [
                check for check in case["metrics"] if check.get("metric") not in dropped
            ]
        if row.get("extra_metrics"):
            case["metrics"] = [*case.get("metrics", []), *row["extra_metrics"]]
        cases.append(validate_case(case, spot))
    return cases


def load_case_file(path: Path) -> list[dict[str, Any]]:
    """Cases of a case or template file."""
    return expand_cases(_read_json(path), str(path))


def load_suite(path: Path) -> dict[str, Any]:
    """A suite; an entry may name a case or template file, one of its cases or another suite."""
    suite = _read_json(path)
    _keys(suite, {"id", "cases"}, {"id", "cases"}, str(path))
    _string(suite["id"], f"{path}.id")
    if not isinstance(suite["cases"], list) or not suite["cases"]:
        raise ConfigError(f"{path}.cases: expected a non-empty list")
    cases = []
    for i, entry in enumerate(suite["cases"]):
        if isinstance(entry, str):
            # "file.json" (all cases of the file) or "file.json#case-id" (one of a template).
            file_part, _, case_id = entry.partition("#")
            case_path = (path.parent / file_part).resolve()
            if "cases" in _read_json(case_path):
                loaded = load_suite(case_path)["cases"]
            else:
                loaded = load_case_file(case_path)
            if case_id:
                loaded = [case for case in loaded if case["id"] == case_id]
                if not loaded:
                    raise ConfigError(
                        f"{path}.cases[{i}]: no case {case_id!r} in {case_path}"
                    )
            cases.extend(loaded)
        elif isinstance(entry, dict):
            cases.append(validate_case(entry, f"{path}.cases[{i}]"))
        else:
            raise ConfigError(
                f"{path}.cases[{i}]: expected a case object or relative path"
            )
    ids = [case["id"] for case in cases]
    if len(set(ids)) != len(ids):
        raise ConfigError(f"{path}: case ids must be unique")
    if len({_safe_id(case_id) for case_id in ids}) != len(ids):
        raise ConfigError(
            f"{path}: case ids collide after conversion to output directory names"
        )
    return {"id": suite["id"], "cases": cases}


def _environment(path: Path | None) -> dict[str, Any]:
    if path is None:
        return {"env": {}, "requires": [], "modules": [], "inputs": []}
    value = _read_json(path)
    _keys(value, set(), {"env", "requires", "modules", "inputs"}, str(path))
    env = value.get("env", {})
    if not isinstance(env, dict) or any(
        not isinstance(k, str) or not k or not isinstance(v, str)
        for k, v in env.items()
    ):
        raise ConfigError(
            f"{path}.env: expected a mapping of variable names to strings"
        )
    requires = _require_list(value.get("requires", []), f"{path}.requires")
    modules = _require_list(value.get("modules", []), f"{path}.modules")
    inputs = value.get("inputs", [])
    if not isinstance(inputs, list) or any(
        not isinstance(item, str) or not item for item in inputs
    ):
        raise ConfigError(f"{path}.inputs: expected a list of file paths")
    return {
        "env": env,
        "requires": requires,
        "modules": modules,
        "inputs": [((path.parent / item).resolve()) for item in inputs],
    }


def _hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _git(root: Path, *args: str, timeout: float = 120) -> bytes | None:
    """Raw git output, b"" on a git error and None on timeout (recorded as unknown)."""
    try:
        proc = subprocess.run(
            ["git", "-C", str(root), *args],
            capture_output=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return None
    except OSError:
        return b""
    return proc.stdout if proc.returncode == 0 else b""


def _git_provenance() -> list[dict[str, Any]]:
    """HEAD, dirty flag and diff hash of the checkout around the working directory and its siblings."""
    here = Path.cwd().resolve()
    candidates = [here, *here.parents]
    try:
        candidates.extend(
            child for child in here.parent.iterdir() if (child / ".git").exists()
        )
    except OSError:
        pass
    roots: set[Path] = set()
    for candidate in candidates:
        top = _git(candidate, "rev-parse", "--show-toplevel", timeout=5)
        if top:
            roots.add(Path(top.decode(errors="replace").strip()).resolve())
    result = []
    for root in sorted(roots):
        head = _git(root, "rev-parse", "HEAD")
        status = _git(root, "status", "--porcelain")
        # Binary diffs are not text: hash the raw bytes.
        diff = _git(root, "diff", "HEAD", "--binary") if status else b""
        result.append(
            {
                "path": str(root),
                "head": head.decode().strip() or None if head is not None else None,
                "dirty": None if status is None else bool(status),
                "diff_sha256": None
                if not status or diff is None
                else hashlib.sha256(diff).hexdigest(),
            }
        )
    return result


def _tool_fingerprints(
    case: dict[str, Any], environment: dict[str, Any]
) -> tuple[dict[str, str | None], list[str]]:
    names = set(case.get("requires", [])) | set(environment["requires"])
    names.update(command["argv"][0] for command in case["commands"])
    found: dict[str, str | None] = {}
    missing = []
    for name in sorted(names):
        executable = shutil.which(
            name, path=environment["env"].get("PATH", os.environ.get("PATH"))
        )
        if executable is None:
            found[name] = None
            missing.append(name)
        else:
            found[name] = _hash_file(Path(executable))
    return found, missing


def _missing_modules(environment: dict[str, Any]) -> list[str]:
    """Modules of the environment that a fresh interpreter cannot import (one probe per module)."""
    missing = []
    env = {**os.environ, **environment["env"]}
    for module in environment["modules"]:
        try:
            proc = subprocess.run(
                [
                    sys.executable,
                    "-c",
                    "import importlib,sys; importlib.import_module(sys.argv[1])",
                    module,
                ],
                env=env,
                capture_output=True,
                timeout=30,
                check=False,
            )
            available = proc.returncode == 0
        except subprocess.TimeoutExpired:
            available = False
        if not available:
            missing.append(module)
    return missing


def _signal_group(process: subprocess.Popen[bytes], sig: int) -> bool:
    """Signal the process group; False once it is gone.

    macOS reports PermissionError instead of ProcessLookupError for a group that
    only holds zombies.
    """
    try:
        os.killpg(process.pid, sig)
    except ProcessLookupError, PermissionError:
        return False
    return True


def _stop_process_group(process: subprocess.Popen[bytes]) -> None:
    if _signal_group(process, signal.SIGTERM):
        deadline = time.monotonic() + 2
        while time.monotonic() < deadline:
            process.poll()  # reap the leader so the group can disappear
            if not _signal_group(process, 0):
                break
            time.sleep(0.05)
        _signal_group(process, signal.SIGKILL)
    process.wait()


def _provenance(environment: dict[str, Any]) -> dict[str, Any]:
    source_dir = Path(__file__).resolve().parent
    sources = {
        str(path.relative_to(source_dir)): _hash_file(path)
        for path in sorted(source_dir.rglob("*"))
        if path.is_file() and "__pycache__" not in path.parts
    }
    inputs = {
        str(path): _hash_file(path) if path.is_file() else None
        for path in environment["inputs"]
    }
    effective_env = os.environ.copy()
    effective_env.update(environment["env"])
    env_fingerprint = hashlib.sha256(
        json.dumps(dict(sorted(effective_env.items())), separators=(",", ":")).encode()
    ).hexdigest()
    distributions = {}
    for name in (
        "obdeect",
        "obdeect-stream",
        "obdeect-propagation",
        "obdeect-sources",
        "obdeect-ray-tracing",
        "obdeect-camera",
        "gammasimtools",
        "numpy",
        "scipy",
        "astropy",
        "eventio",
    ):
        try:
            distribution = importlib.metadata.distribution(name)
            native = {}
            for entry in distribution.files or ():
                if (
                    str(entry).endswith((".so", ".dylib", ".dll", ".pyd"))
                    or "bin" in Path(str(entry)).parts
                ):
                    installed = Path(distribution.locate_file(entry))
                    if installed.is_file():
                        native[str(entry)] = _hash_file(installed)
            distributions[name] = {
                "version": distribution.version,
                "native_sha256": native,
            }
        except importlib.metadata.PackageNotFoundError:
            distributions[name] = None
    return {
        "runner_version": __version__,
        "python": sys.version,
        "platform": platform.platform(),
        "environment_sha256": env_fingerprint,
        "inputs": inputs,
        "distributions": distributions,
        "sources": sources,
        "git": _git_provenance(),
        # Commits the container image was built from (containers/run-validation.sh build args).
        "image_commits": {
            name: os.environ.get(name) or None
            for name in ("OBDEECT_COMMIT", "SIMTOOLS_COMMIT", "SIMTOOLS_VERSION")
        },
    }


def _fingerprint(
    case: dict[str, Any], provenance: dict[str, Any], tools: dict[str, str | None]
) -> str:
    inputs = {
        item: _hash_file(path) if path.is_file() else None
        for item in case.get("inputs", [])
        for path in [Path(item)]
    }
    payload = {
        "case": case,
        "case_inputs": inputs,
        "provenance": provenance,
        "executables": tools,
    }
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def doctor(path: Path) -> dict[str, Any]:
    environment = _environment(path)
    checks = [{"name": "python", "status": "PASS", "detail": sys.executable}]
    for name in sorted(set(environment["requires"])):
        resolved = shutil.which(
            name, path=environment["env"].get("PATH", os.environ.get("PATH"))
        )
        checks.append(
            {
                "name": name,
                "status": "PASS" if resolved else "BLOCKED",
                "detail": resolved or "executable not found",
            }
        )
    for module in sorted(set(environment["modules"])):
        missing = _missing_modules({**environment, "modules": [module]})
        checks.append(
            {
                "name": module,
                "status": "BLOCKED" if missing else "PASS",
                "detail": "module not importable" if missing else "import available",
            }
        )
    for input_path in environment["inputs"]:
        checks.append(
            {
                "name": str(input_path),
                "status": "PASS" if input_path.is_file() else "BLOCKED",
                "detail": "file available"
                if input_path.is_file()
                else "file not found",
            }
        )
    return {
        "status": "BLOCKED"
        if any(c["status"] == "BLOCKED" for c in checks)
        else "PASS",
        "checks": checks,
    }


def _safe_id(value: str) -> str:
    cleaned = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in value)
    if cleaned in ("", ".", ".."):
        raise ConfigError(f"unsafe case id: {value!r}")
    return cleaned


def placeholder_values(environment: dict[str, Any]) -> dict[str, str]:
    """Values of the placeholders in case argv and inputs.

    ``{python}`` is this interpreter. ``{validation}`` and ``{reference}`` are the
    validation repository (``VALIDATION_ROOT``, default ``/validation``) and the
    sim_telarray checkout (``SIMTEL_REFERENCE_SOURCE``, default ``/reference``).
    They are read from the environment file's ``env`` block first, then from the
    process environment, so the container defaults are unchanged.
    """
    env = {**os.environ, **environment["env"]}
    return {
        "python": sys.executable,
        "validation": env.get("VALIDATION_ROOT") or "/validation",
        "reference": env.get("SIMTEL_REFERENCE_SOURCE") or "/reference",
    }


def expand_placeholders(text: str, values: dict[str, str]) -> str:
    """Replace each ``{name}`` placeholder of ``values`` in ``text``; others are kept."""
    for name, value in values.items():
        text = text.replace("{" + name + "}", value)
    return text


def _expand_case(case: dict[str, Any], environment: dict[str, Any]) -> dict[str, Any]:
    values = placeholder_values(environment)
    expanded = copy.deepcopy(case)
    for command in expanded["commands"]:
        command["argv"] = [expand_placeholders(arg, values) for arg in command["argv"]]
    if "inputs" in expanded:
        expanded["inputs"] = [
            expand_placeholders(item, values) for item in expanded["inputs"]
        ]
    return expanded


def _with_variant(case: dict[str, Any], variant: str) -> dict[str, Any]:
    """Copy of the case with the variant's argv appended to the named commands."""
    appended = case["variants"][variant].get("append_argv", {})
    updated = copy.deepcopy(case)
    for command in updated["commands"]:
        command["argv"] = [*command["argv"], *appended.get(command["name"], [])]
    return updated


def _judge_injection(
    result: dict[str, Any], expect: str, detect: list[str] | None = None
) -> dict[str, Any]:
    """An injected error is detected when the gated status equals ``expect``.

    The gated status comes from the checks named in the variant's ``detect`` list, or from all
    gated checks (tolerance and equivalence; record-only checks never count) when there is no
    list. Name the checks the injected error must trip when other gates could fail for an
    unrelated reason.
    """
    if result["status"] in ("ERROR", "BLOCKED"):
        return result
    checks = [m for m in result.get("metrics", []) if m.get("status") != "REC"]
    if detect:
        checks = [m for m in checks if m["metric"] in detect]
    gated = _checks_status(checks) if checks else "RECORDED"
    result["gated_status"] = gated
    if gated == expect:
        result["status"] = "PASS"
        result["sensitivity"] = "detected"
    else:
        result["status"] = "FAIL"
        result["sensitivity"] = "missed"
    return result


# Large simulation products that a case no longer needs once its metrics are written: photon
# streams, CORSIKA and sim_telarray event files, camera event arrays. Set KEEP_INTERMEDIATE=1 to
# keep them (debugging); otherwise a full suite needs several hundred GB.
INTERMEDIATE_SUFFIXES = (
    ".pst",
    ".gst",
    ".iact",
    ".simtel",
    ".simtel.gz",
    ".simtel.zst",
    ".hdata",
    ".npz",
    ".eventio",
)
INTERMEDIATE_MIN_BYTES = 5 * 1024 * 1024
# Per-event data of chunk runs: the merge step of a chunked case reads it (camera_chunks).
KEPT_FILE_NAMES = ("chunk_data.npz",)


def remove_intermediate(case_dir: Path) -> dict[str, Any]:
    """Delete large intermediate files below case_dir; returns their names and total size."""
    removed: dict[str, Any] = {"files": [], "bytes": 0}
    if os.environ.get("KEEP_INTERMEDIATE") == "1" or not case_dir.is_dir():
        return removed
    for path in sorted(case_dir.rglob("*")):
        if (
            path.is_file()
            and not path.is_symlink()
            and path.name not in KEPT_FILE_NAMES
            and path.name.endswith(INTERMEDIATE_SUFFIXES)
            and path.stat().st_size >= INTERMEDIATE_MIN_BYTES
        ):
            removed["bytes"] += path.stat().st_size
            removed["files"].append(path.relative_to(case_dir).as_posix())
            path.unlink()
    return removed


def _run_case(
    case: dict[str, Any],
    output: Path,
    environment: dict[str, Any],
    provenance: dict[str, Any],
    missing_modules: list[str] | None = None,
) -> dict[str, Any]:
    tools, missing = _tool_fingerprints(case, environment)
    fingerprint = _fingerprint(case, provenance, tools)
    if missing_modules is None:
        missing_modules = _missing_modules(environment)
    # Inputs of the environment block every case; inputs of the case only that case.
    wanted = [*environment["inputs"], *(Path(item) for item in case.get("inputs", []))]
    missing_inputs = list(
        dict.fromkeys(str(path) for path in wanted if not path.is_file())
    )
    result: dict[str, Any] = {
        "id": case["id"],
        "name": case.get("name", case["id"]),
        "tier": case.get("tier", "acceptance"),
        "reference": case.get("reference"),
        "fingerprint": fingerprint,
        "status": "BLOCKED" if missing or missing_inputs or missing_modules else "PASS",
        "missing": missing,
        "missing_modules": missing_modules,
        "missing_inputs": missing_inputs,
        "steps": [],
        "metrics": [],
    }
    if missing or missing_inputs or missing_modules:
        return result
    case_dir = output / _safe_id(case["id"])
    case_dir.mkdir(parents=True, exist_ok=True)
    base_env = os.environ.copy()
    base_env.update(environment["env"])
    values: dict[str, Any] = {}
    metric_error = None
    for command in case["commands"]:
        step_dir = case_dir / command.get("cwd", ".")
        step_dir.mkdir(parents=True, exist_ok=True)
        timeout = command.get("timeout", case.get("timeout", 3600))
        started = time.monotonic()
        step_number = len(result["steps"]) + 1
        log_prefix = f"{step_number:02d}-{_safe_id(command['name'])}"
        stdout_path = step_dir / f"{log_prefix}.stdout.log"
        stderr_path = step_dir / f"{log_prefix}.stderr.log"
        step = {
            "name": command["name"],
            "argv": command["argv"],
            "cwd": str(step_dir),
            "status": "PASS",
        }
        step["stdout_log"] = str(stdout_path.relative_to(output))
        step["stderr_log"] = str(stderr_path.relative_to(output))
        try:
            metrics_file = step_dir / "metrics.json"
            if metrics_file.exists():
                metrics_file.unlink()
            with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
                proc = subprocess.Popen(
                    command["argv"],
                    cwd=step_dir,
                    env=base_env,
                    stdout=stdout,
                    stderr=stderr,
                    start_new_session=True,
                )
                try:
                    returncode = proc.wait(timeout=timeout)
                except KeyboardInterrupt:
                    _stop_process_group(proc)
                    step.update(
                        {"returncode": None, "status": "ERROR", "error": "interrupted"}
                    )
                    step["duration_seconds"] = round(time.monotonic() - started, 6)
                    result["steps"].append(step)
                    result["status"] = "ERROR"
                    result["interrupted"] = True
                    break
                except subprocess.TimeoutExpired:
                    _stop_process_group(proc)
                    raise
            step.update(
                {
                    "returncode": returncode,
                    "status": "PASS" if returncode == 0 else "ERROR",
                }
            )
        except subprocess.TimeoutExpired:
            step.update(
                {
                    "returncode": None,
                    "status": "ERROR",
                    "error": f"timed out after {timeout:g} seconds",
                }
            )
        except OSError as exc:
            step.update({"returncode": None, "status": "ERROR", "error": str(exc)})
        step["duration_seconds"] = round(time.monotonic() - started, 6)
        result["steps"].append(step)
        # Read now: a later command with the same cwd replaces the file.
        if step["status"] == "PASS" and metrics_file.exists():
            try:
                loaded = json.loads(metrics_file.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError) as exc:
                metric_error = metric_error or f"invalid {metrics_file}: {exc}"
            else:
                if isinstance(loaded, dict):
                    values.update(loaded)
                else:
                    metric_error = (
                        metric_error or f"{metrics_file} must contain an object"
                    )
        if step["status"] != "PASS":
            result["status"] = "ERROR"
            break
    if result["status"] == "PASS":
        # Also without checks (chunk jobs of a chunked case): a blocked candidate run must not be
        # recorded as a result, since its chunk would be merged.
        metric_files = list(
            dict.fromkeys(
                case_dir / command.get("cwd", ".") / "metrics.json"
                for command in case["commands"]
            )
        )
        if metric_error:
            result["status"] = "ERROR"
            result["metric_error"] = metric_error
        if (
            result["status"] == "PASS"
            and values.get("candidate_pipeline_complete") == 0
        ):
            # The adapter wrote only the blocked marker (no other metric): report why it
            # was blocked, not the first metric it did not write. A details.json verdict of
            # BLOCKED (the setup cannot run, e.g. no enabled pixels) gives BLOCKED, not ERROR.
            blocked = _blocked_details(metric_files)
            reason = str(blocked.get("blocked")) if blocked else None
            if blocked and blocked.get("verdict") == "BLOCKED":
                result["status"] = "BLOCKED"
                result["reason"] = reason
            else:
                result["status"] = "ERROR"
                result["metric_error"] = "candidate pipeline incomplete: " + (
                    reason or "no reason recorded in details.json"
                )
        if result["status"] == "PASS" and case.get("metrics"):
            for check in case["metrics"]:
                try:
                    result["metrics"].append(_check_metric(check, values))
                except _MetricError as exc:
                    result["status"] = "ERROR"
                    result["metric_error"] = str(exc)
                    break
            if result["status"] == "PASS":
                result["status"] = _checks_status(result["metrics"])
        elif result["status"] == "PASS":
            # No checks: the commands ran, but nothing was compared, so this is not a pass.
            result["status"] = "RECORDED"
    return result


def _blocked_details(metric_files: list[Path]) -> dict[str, Any] | None:
    """The details.json (next to a metrics.json) that records a 'blocked' reason, if any."""
    for metric_file in metric_files:
        details = metric_file.parent / "details.json"
        if not details.is_file():
            continue
        try:
            loaded = json.loads(details.read_text(encoding="utf-8"))
        except OSError, json.JSONDecodeError:
            continue
        if isinstance(loaded, dict) and loaded.get("blocked"):
            return loaded
    return None


class _MetricError(ValueError):
    """A metric needed by a check is missing or not a finite number."""


def _number(values: dict[str, Any], name: str) -> float:
    actual = values.get(name)
    if (
        isinstance(actual, bool)
        or not isinstance(actual, (int, float))
        or not math.isfinite(actual)
    ):
        raise _MetricError(f"missing or non-numeric metric {name!r}")
    return float(actual)


def _undecidable(values: dict[str, Any], name: str) -> bool:
    """True if the metric is present but null or non-finite (too few events)."""
    if name not in values:
        return False
    actual = values[name]
    if actual is None:
        return True
    return (
        isinstance(actual, (int, float))
        and not isinstance(actual, bool)
        and not math.isfinite(actual)
    )


def _optional_number(actual: Any) -> float | None:
    if isinstance(actual, (int, float)) and not isinstance(actual, bool):
        return float(actual) if math.isfinite(actual) else None
    return None


def _check_metric(check: dict[str, Any], values: dict[str, Any]) -> dict[str, Any]:
    """Evaluate one check; the returned entry carries its status (REC for record-only)."""
    if "equivalence" in check:
        eq = check["equivalence"]
        reference = float(eq.get("reference", 0))
        if _undecidable(values, check["metric"]) or _undecidable(
            values, eq["se_metric"]
        ):
            # The adapter wrote the metric but had too few events for a value or an se.
            return {
                **check,
                "actual": _optional_number(values.get(check["metric"])),
                "reference": reference,
                "se": None,
                "lower": None,
                "upper": None,
                "status": "UNDERPOWERED",
            }
        actual = _number(values, check["metric"])
        se = _number(values, eq["se_metric"])
        dof = _number(values, eq["dof_metric"]) if "dof_metric" in eq else None
        try:
            verdict = gates.equivalence(
                actual - reference,
                se,
                eq["margin"],
                eq.get("power_factor", 4.0),
                dof,
            )
        except ValueError as exc:
            raise _MetricError(f"equivalence check {check['metric']!r}: {exc}") from exc
        return {
            **check,
            "actual": actual,
            "reference": reference,
            "se": se,
            "dof": dof,
            "lower": verdict["lower"],
            "upper": verdict["upper"],
            "status": verdict["verdict"],
        }
    if "record" in check:
        actual = values.get(check["metric"])
        if actual is not None:
            actual = _number(values, check["metric"])
        return {**check, "actual": actual, "status": "REC"}
    actual = _number(values, check["metric"])
    if "expected" in check:
        passed = abs(actual - check["expected"]) <= check["atol"]
    else:
        passed = check.get("min", -math.inf) <= actual <= check.get("max", math.inf)
    return {**check, "actual": actual, "status": "PASS" if passed else "FAIL"}


def _checks_status(entries: list[dict[str, Any]]) -> str:
    """Case status from check entries: FAIL beats UNDERPOWERED beats PASS; REC ignored.

    A case without gates (no checks, or record-only checks) has status RECORDED, not PASS.
    """
    statuses = {entry["status"] for entry in entries}
    if statuses <= {"REC"}:
        return "RECORDED"
    return next(
        (s for s in ("FAIL", "UNDERPOWERED") if s in statuses),
        "PASS",
    )


REPORT_STYLE = (
    "body{font-family:sans-serif;margin:1.5rem}table{border-collapse:collapse}"
    "td,th{border:1px solid #ccc;padding:.3rem .6rem;vertical-align:top;text-align:left}"
    "img{max-width:28rem;margin:.3rem .3rem 0 0;border:1px solid #ddd}"
    ".s{padding:0 .4rem;border-radius:.2rem;color:#fff;font-weight:bold}"
    ".PASS{background:#2a7f3f}.FAIL{background:#b3261e}.ERROR{background:#7a1f7a}.BLOCKED{background:#8a6d00}"
    ".UNDERPOWERED{background:#b36b00}.REC{background:#555}.RECORDED{background:#555}"
)


def _badge(status: str) -> str:
    return f"<span class='s {html.escape(status)}'>{html.escape(status)}</span>"


def _figures(output: Path, case_id: str) -> list[Path]:
    case_dir = output / _safe_id(case_id)
    if not case_dir.is_dir():
        return []
    return sorted(p for p in case_dir.rglob("*") if p.suffix in (".png", ".svg"))


def _overall(cases: list[dict[str, Any]]) -> str:
    """Worst status first: ERROR, BLOCKED, FAIL, UNDERPOWERED, otherwise PASS.

    RECORDED cases (record-only checks) do not change the suite status unless every case is one.
    """
    statuses = {case["status"] for case in cases}
    if statuses == {"RECORDED"}:
        return "RECORDED"
    return next(
        (s for s in ("ERROR", "BLOCKED", "FAIL", "UNDERPOWERED") if s in statuses),
        "PASS",
    )


def _write_reports(output: Path, summary: dict[str, Any]) -> None:
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    cases = summary["cases"]
    suite = ET.Element(
        "testsuite",
        name=summary["suite"],
        tests=str(len(cases)),
        failures=str(sum(c["status"] in ("FAIL", "UNDERPOWERED") for c in cases)),
        errors=str(sum(c["status"] == "ERROR" for c in cases)),
        skipped=str(sum(c["status"] == "BLOCKED" for c in cases)),
    )
    for case in cases:
        node = ET.SubElement(
            suite, "testcase", name=case["id"], classname=summary["suite"]
        )
        if case["status"] == "FAIL":
            ET.SubElement(
                node, "failure", message="scientific metric outside tolerance"
            )
        elif case["status"] == "UNDERPOWERED":
            ET.SubElement(node, "failure", message="UNDERPOWERED")
        elif case["status"] in ("ERROR", "BLOCKED"):
            ET.SubElement(
                node,
                "error" if case["status"] == "ERROR" else "skipped",
                message=case["status"],
            )
    ET.ElementTree(suite).write(
        output / "junit.xml", encoding="utf-8", xml_declaration=True
    )
    rows = []
    for case in cases:
        details = []
        for step in case.get("steps", []):
            stdout = html.escape(step["stdout_log"])
            stderr = html.escape(step["stderr_log"])
            details.append(
                f"<li>{html.escape(step['name'])}: {_badge(step['status'])} (<a href='{stdout}'>stdout</a>, <a href='{stderr}'>stderr</a>)</li>"
            )
        for metric in case.get("metrics", []):
            details.append(
                f"<li>{html.escape(metric['metric'])}: {metric['actual']} {_badge(metric['status'])}</li>"
            )
        for key in ("reason", "error", "metric_error", "sensitivity"):
            if case.get(key):
                details.append(f"<li>{key}: {html.escape(str(case[key]))}</li>")
        for key in ("missing", "missing_modules", "missing_inputs"):
            if case.get(key):
                details.append(
                    f"<li>{key.replace('_', ' ')}: {html.escape(', '.join(case[key]))}</li>"
                )
        figures = "".join(
            f"<a href='{html.escape(str(path.relative_to(output)))}'><img loading='lazy' src='{html.escape(str(path.relative_to(output)))}' alt=''></a>"
            for path in _figures(output, case["id"])
        )
        rows.append(
            f"<tr><td>{html.escape(case['id'])}</td><td>{html.escape(case['name'])}</td>"
            f"<td>{_badge(case['status'])}</td><td><ul>{''.join(details)}</ul>{figures}</td></tr>"
        )
    page = (
        "<!doctype html><meta charset='utf-8'><title>Validation report</title>"
        f"<style>{REPORT_STYLE}</style><h1>"
        + html.escape(summary["suite"])
        + "</h1><p>Status: "
        + _badge(summary["status"])
        + " · <a href='summary.json'>JSON summary</a></p><table><thead><tr><th>Case</th><th>Name</th><th>Status</th><th>Details</th></tr></thead><tbody>"
        + "\n".join(rows)
        + "</tbody></table>\n"
    )
    (output / "report.html").write_text(page, encoding="utf-8")


def run(
    suite_path: Path | None,
    case_path: Path | None,
    output: Path,
    environment_path: Path | None,
    resume: bool = False,
    variant: str | None = None,
) -> dict[str, Any]:
    if variant is not None and variant not in VARIANTS:
        raise ConfigError(
            f"unknown variant {variant!r}; expected one of {', '.join(VARIANTS)}"
        )
    if suite_path:
        suite = load_suite(suite_path)
    else:
        cases = load_case_file(case_path)
        suite_id = cases[0]["id"] if len(cases) == 1 else case_path.stem
        suite = {"id": suite_id, "cases": cases}
    environment = _environment(environment_path)
    output.mkdir(parents=True, exist_ok=True)
    provenance = _provenance(environment)
    missing_modules = _missing_modules(environment)
    previous: dict[str, Any] = {}
    summary_path = output / "summary.json"
    if resume and summary_path.exists():
        prior = _read_json(summary_path)
        previous = {
            case["id"]: case
            for case in prior.get("cases", [])
            if isinstance(case, dict)
        }
    extra: dict[str, Any] = {"variant": variant} if variant is not None else {}
    results = []
    for case in suite["cases"]:
        if variant is not None and variant not in case.get("variants", {}):
            case_result = {
                "id": case["id"],
                "name": case.get("name", case["id"]),
                "status": "BLOCKED",
                "reason": f"variant {variant} not defined",
                "steps": [],
                "metrics": [],
            }
        else:
            if variant is not None:
                case = _with_variant(case, variant)
            case = _expand_case(case, environment)
            tools, _ = _tool_fingerprints(case, environment)
            fingerprint = _fingerprint(case, provenance, tools)
            cached = previous.get(case["id"])
            if (
                cached
                # Same inputs and tools give the same verdict; FAIL, ERROR and UNDERPOWERED are rerun.
                and cached.get("status") in ("PASS", "RECORDED")
                and cached.get("fingerprint") == fingerprint
            ):
                case_result = cached
            else:
                stale = output / _safe_id(case["id"])
                if stale.is_dir():
                    # Outputs of an earlier run of this case (resume): start from a clean
                    # directory, since tools such as simtools refuse to overwrite their files.
                    shutil.rmtree(stale)
                try:
                    case_result = _run_case(
                        case, output, environment, provenance, missing_modules
                    )
                except KeyboardInterrupt:
                    case_result = {
                        "id": case["id"],
                        "name": case.get("name", case["id"]),
                        "status": "ERROR",
                        "error": "interrupted",
                        "interrupted": True,
                        "steps": [],
                        "metrics": [],
                    }
                if variant == "injection" and case.get("metrics"):
                    # A chunk job (no checks) is not judged: its merge job judges the injection.
                    spec = case["variants"]["injection"]
                    _judge_injection(case_result, spec["expect"], spec.get("detect"))
                removed = remove_intermediate(output / _safe_id(case["id"]))
                if removed["files"]:
                    case_result["removed_intermediate"] = removed
        case_result.update(extra)
        results.append(case_result)
        _write_reports(
            output,
            {
                "suite": suite["id"],
                "status": _overall(results),
                "provenance": provenance,
                "cases": results,
                **extra,
            },
        )
        if case_result.get("interrupted"):
            for pending in suite["cases"][len(results) :]:
                results.append(
                    {
                        "id": pending["id"],
                        "name": pending.get("name", pending["id"]),
                        "status": "BLOCKED",
                        "reason": "run interrupted before case started",
                        "steps": [],
                        "metrics": [],
                        **extra,
                    }
                )
            break
    summary = {
        "suite": suite["id"],
        "status": _overall(results),
        "provenance": provenance,
        "cases": results,
        "interrupted": any(case.get("interrupted") for case in results),
        **extra,
    }
    _write_reports(output, summary)
    return summary


def report(run_path: Path) -> dict[str, Any]:
    path = run_path / "summary.json" if run_path.is_dir() else run_path
    summary = _read_json(path)
    if "status" not in summary or "cases" not in summary:
        raise ConfigError(f"{path}: not a validation run summary")
    return summary


def brief(summary: dict[str, Any], run_path: Path) -> dict[str, Any]:
    output = run_path if run_path.is_dir() else run_path.parent
    return {
        "status": summary["status"],
        "cases": [
            {"id": case["id"], "status": case["status"]}
            for case in summary.get("cases", [])
        ],
        "summary_path": str(output / "summary.json"),
        "report_path": str(output / "report.html"),
    }
