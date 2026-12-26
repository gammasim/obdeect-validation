"""Run simtools optics validation with both ray-tracing backends and compare per offset."""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from obdeect_validation import gates
from obdeect_validation.adapters import common

METRICS = ("psf_cm", "eff_area", "eff_flen")
#: Per-chunk result of the chunked comparison (run by run, offset by offset; see run_chunk).
CHUNK_TABLES = "chunk_tables.json"
#: Gate-quantity names of the worst offset (psf_cm is the D80 of the simtools optics table).
GATE_NAMES = {
    "psf_cm": "psf_d80_rel",
    "eff_area": "eff_area_rel",
    "eff_flen": "eff_flen_rel",
}
STAT_BASIS = {
    "psf_cm": "not available: simtools output has no D80 uncertainty",
    "eff_area": "not available: simtools output has no effective-area uncertainty",
    "eff_flen": "eff_flen_err (centroid-propagated) per backend, combined in quadrature",
}


class AdapterError(ValueError):
    """Invalid optics adapter configuration or result."""


def parse_margins(text: str) -> dict[str, float]:
    """Margins of the gate quantities from the command line: JSON object {psf_cm, eff_area, eff_flen}."""
    try:
        value = json.loads(text)
    except json.JSONDecodeError as exc:
        raise AdapterError(f"--margins is not JSON: {exc}") from exc
    if not isinstance(value, dict) or set(value) != set(METRICS):
        raise AdapterError(f"--margins must define exactly {', '.join(METRICS)}")
    for key, margin in value.items():
        if (
            isinstance(margin, bool)
            or not isinstance(margin, (int, float))
            or not margin > 0
        ):
            raise AdapterError(f"--margins.{key} must be a positive number")
    return {key: float(margin) for key, margin in value.items()}


def _config(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AdapterError(f"cannot read config {path}: {exc}") from exc
    if not isinstance(value, dict) or set(value) != {"simtools_config"}:
        raise AdapterError("config must contain simtools_config only")
    app = value["simtools_config"]
    if (
        not isinstance(app, dict)
        or app.get("application") != "simtools-validate-optics"
    ):
        raise AdapterError(
            "simtools_config.application must be simtools-validate-optics"
        )
    options = app.get("configuration")
    if not isinstance(options, dict) or any(not isinstance(k, str) for k in options):
        raise AdapterError("simtools_config.configuration must be an object")
    if "ray_tracing_backend" in options or "output_path" in options:
        raise AdapterError(
            "configuration must omit ray_tracing_backend and output_path; adapter sets them per backend"
        )
    return value


def _column(
    table, name: str, unit, path: Path, offsets: list[float]
) -> list[float | None]:
    """Return column values in ``unit``; NaN is allowed only on axis (eff_flen and its error)."""
    import astropy.units as u

    column = table[name]
    if getattr(column, "unit", None) is None:
        if name not in ("eff_flen", "eff_flen_err"):
            raise AdapterError(f"{path} column {name} has no unit")
        values = [
            float(v) for v in column
        ]  # simtools stores eff_flen as plain cm (ray_tracing.py)
    else:
        try:
            values = [float(v) for v in column.to_value(unit)]
        except u.UnitConversionError as exc:
            raise AdapterError(
                f"{path} column {name} cannot be converted to {unit}"
            ) from exc
    normalized: list[float | None] = []
    for index, value in enumerate(values):
        if math.isfinite(value):
            normalized.append(value)
        elif (
            name in ("eff_flen", "eff_flen_err")
            and math.isnan(value)
            and offsets[index] <= 1e-12
        ):
            normalized.append(None)
        else:
            raise AdapterError(
                f"{path} has undefined {name} at row {index} (offset {offsets[index]:.3g} deg)"
            )
    return normalized


def _table(path: Path) -> dict[str, list[float | None]]:
    try:
        import astropy.units as u
        from astropy.table import QTable
    except ImportError as exc:
        raise AdapterError(
            "astropy is required to compare simtools ECSV output"
        ) from exc
    files = sorted(path.glob("results/*.ecsv"))
    if len(files) != 1:
        raise AdapterError(
            f"expected exactly one results/*.ecsv under {path}; found {len(files)}"
        )
    table = QTable.read(files[0], format="ascii.ecsv")
    required = {"off_x", "off_y", "psf_cm", "eff_area", "eff_flen"}
    missing = required - set(table.colnames)
    if missing:
        raise AdapterError(
            f"{files[0]} is missing columns: {', '.join(sorted(missing))}"
        )
    if len(table) == 0:
        raise AdapterError(f"{files[0]} has no rows")
    off_x = _column(table, "off_x", u.deg, files[0], [0.0] * len(table))
    off_y = _column(table, "off_y", u.deg, files[0], [0.0] * len(table))
    offsets = [math.hypot(x, y) for x, y in zip(off_x, off_y, strict=True)]
    columns: dict[str, list[float | None]] = {"off_x": off_x, "off_y": off_y}
    units = {"psf_cm": u.cm, "eff_area": u.m**2, "eff_flen": u.cm}
    for name, unit in units.items():
        columns[name] = _column(table, name, unit, files[0], offsets)
    columns["eff_flen_err"] = (
        _column(table, "eff_flen_err", u.cm, files[0], offsets)
        if "eff_flen_err" in table.colnames
        else [None] * len(table)
    )
    return columns


def _sorted(table: dict[str, list[float | None]]) -> dict[str, list[float | None]]:
    order = sorted(
        range(len(table["off_x"])), key=lambda i: (table["off_x"][i], table["off_y"][i])
    )
    return {key: [values[i] for i in order] for key, values in table.items()}


def _rows(sim: dict, obd: dict) -> list[dict[str, Any]]:
    """Per aligned offset: signed relative difference (obd/sim - 1) and its statistical error."""
    rows = []
    for index in range(len(sim["off_x"])):
        off_x, off_y = sim["off_x"][index], sim["off_y"][index]
        row: dict[str, Any] = {
            "off_x_deg": off_x,
            "off_y_deg": off_y,
            "angle_deg": math.hypot(off_x, off_y),
        }
        for metric in METRICS:
            left, right = sim[metric][index], obd[metric][index]
            if left is None and right is None:
                row[metric] = None
                continue
            if left is None or right is None:
                raise AdapterError(
                    f"{metric} undefined for only one backend at aligned row {index}"
                )
            if left == 0:
                raise AdapterError(
                    f"reference {metric} is zero at aligned row {index}; relative difference is undefined"
                )
            delta = right / left - 1.0
            se = None
            if metric == "eff_flen":
                err_sim, err_obd = (
                    sim["eff_flen_err"][index],
                    obd["eff_flen_err"][index],
                )
                se = math.hypot(err_obd, err_sim * right / left) / abs(left)
            row[metric] = {
                "sim": left,
                "obd": right,
                "delta": delta,
                "rel_se": se,
            }
        rows.append(row)
    return rows


VALUE_LABELS = {
    "psf_cm": "PSF D80 [cm]",
    "eff_area": "effective mirror area [m²]",
    "eff_flen": "effective focal length [cm]",
}
# Offset directions of the star: along x (E/W, filled markers) or along y (N/S, open markers).
DIRECTIONS = (
    (True, "o", "-", "offset along x (E/W)"),
    (False, "s", "--", "offset along y (N/S)"),
)


def plot_values(rows: list[dict[str, Any]], path: Path, label: str) -> None:
    """obdeect and sim_telarray values per metric against off-axis angle, one panel per metric.

    Colour is the program, marker and line the offset direction of the star: the optics are
    not rotationally symmetric, so the two directions give different values off axis.
    """
    from obdeect_validation.adapters import plotting

    fig, axes = plotting.figure(len(METRICS), 1, (6, 8))
    for axis, metric in zip(axes[:, 0], METRICS, strict=True):
        points = [row for row in rows if row[metric] is not None]
        for program, key, color in (
            ("obdeect", "obd", plotting.NATIVE),
            ("sim_telarray", "sim", plotting.REFERENCE),
        ):
            for east_west, marker, style, direction in DIRECTIONS:
                selected = sorted(
                    (r for r in points if (abs(r["off_y_deg"]) < 1e-9) == east_west),
                    key=lambda row: row["angle_deg"],
                )
                axis.plot(
                    [row["angle_deg"] for row in selected],
                    [row[metric][key] for row in selected],
                    marker=marker,
                    linestyle=style,
                    color=color,
                    markerfacecolor=color if east_west else "white",
                    label=f"{program}, {direction}",
                )
        axis.set_ylabel(VALUE_LABELS[metric])
    axes[0, 0].legend(fontsize="small")
    axes[-1, 0].set_xlabel("off-axis angle [deg]")
    fig.suptitle(f"{label}: obdeect and sim_telarray", fontsize="small")
    plotting.save(fig, path)


def _plot(
    rows: list[dict[str, Any]], margins: dict[str, float], path: Path, label: str
) -> None:
    """Relative obd/sim difference per metric against off-axis angle.

    Colour is the telescope (same colour in every figure), marker and line the offset
    direction; the shaded band is the gate margin.
    """
    from obdeect_validation.adapters import plotting

    color = plotting.case_color(label)
    fig, axes = plotting.figure(len(METRICS), 1, (6, 8))
    for axis, metric in zip(axes[:, 0], METRICS, strict=True):
        axis.axhspan(
            -100 * margins[metric],
            100 * margins[metric],
            color=plotting.LIMIT,
            alpha=0.18,
            label=f"margin ±{100 * margins[metric]:g} %",
        )
        axis.axhline(0, color=plotting.ANALYTIC, linewidth=0.6)
        points = [row for row in rows if row[metric] is not None]
        for east_west, marker, style, name in DIRECTIONS:
            selected = sorted(
                (row for row in points if (abs(row["off_y_deg"]) < 1e-9) == east_west),
                key=lambda row: row["angle_deg"],
            )
            axis.plot(
                [row["angle_deg"] for row in selected],
                [100 * row[metric]["delta"] for row in selected],
                marker=marker,
                linestyle=style,
                color=color,
                markerfacecolor=color if east_west else "white",
                label=name,
            )
        axis.set_ylabel(f"{metric} obd/sim - 1 [%]")
        axis.legend(ncols=3)
    axes[-1, 0].set_xlabel("off-axis angle [deg]")
    fig.suptitle(f"{label}: shaded band = limit", fontsize="small")
    plotting.save(fig, path)


def _versions() -> dict[str, str | None]:
    from importlib import metadata

    out: dict[str, str | None] = {}
    for name in ("gammasimtools", "obdeect"):
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            out[name] = None
    return out


def _run_simtools_in(
    application: str,
    options: dict[str, Any],
    backend: str,
    output: Path,
    *,
    overrides: dict[str, Any] | None = None,
) -> int:
    """Write the configuration of one simtools application run and run it in output.

    The configuration (options, the backend and output_path, and overwrite_model_parameters when
    overrides is given) is written to output/simtools-config.json; stdout and stderr go to
    output/stdout.log and output/stderr.log. Raises AdapterError when the application cannot be
    started or exits non-zero. Returns the exit status.
    """
    output.mkdir(parents=True, exist_ok=True)
    configuration = {
        **options,
        "ray_tracing_backend": backend,
        "output_path": str(output),
    }
    if overrides is not None:
        configuration["overwrite_model_parameters"] = json.dumps(
            overrides, separators=(",", ":")
        )
    config_file = output / "simtools-config.json"
    config_file.write_text(
        json.dumps(
            {
                "applications": [
                    {"application": application, "configuration": configuration}
                ]
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    try:
        returncode = common.command(
            [application, "--config", config_file],
            output / "stderr.log",
            stdout_file=output / "stdout.log",
            check=False,
        )
    except OSError as exc:
        raise AdapterError(f"cannot run {application}: {exc}") from exc
    if returncode:
        raise AdapterError(
            f"{application} ({backend}) exited {returncode}; see {output}"
        )
    return returncode


def run_simtools(
    application: str,
    options: dict[str, Any],
    backend: str,
    output: Path,
    *,
    overrides: dict[str, Any] | None = None,
) -> int:
    """Run one simtools application with a ray-tracing backend in output (shared by the optics adapters).

    With SCRATCH_DIR set (the node-local scratch of an HTCondor job) the application runs there and
    everything but the ray-tracing photon lists is copied to output: the lists (60 MB compressed per
    offset) are too slow to write to the shared file system from a worker node, and no adapter reads
    them.
    """
    scratch = os.environ.get("SCRATCH_DIR")
    if not scratch:
        return _run_simtools_in(
            application, options, backend, output, overrides=overrides
        )
    with tempfile.TemporaryDirectory(dir=scratch) as local:
        try:
            return _run_simtools_in(
                application, options, backend, Path(local), overrides=overrides
            )
        finally:  # also after a failure: the logs explain it
            shutil.copytree(
                local,
                output,
                ignore=shutil.ignore_patterns("*photons*.lis*"),
                dirs_exist_ok=True,
            )


def gate_quantities(
    rows: list[dict[str, Any]], margins: dict[str, float]
) -> dict[str, float | None]:
    """Worst offset of each relative difference obdeect/sim_telarray - 1 by verdict.

    <name>_worst is the signed difference of the worst offset; for eff_flen, <name>_worst_se is its
    error (the only metric with an uncertainty; psf_cm and eff_area have none, so their rows are
    UNDERPOWERED in equivalence terms and the worst is the largest |difference| / margin).
    """
    out: dict[str, float | None] = {}
    for metric, name in GATE_NAMES.items():
        rows_metric = [
            {"value": row[metric]["delta"], "se": row[metric]["rel_se"]}
            for row in rows
            if row[metric] is not None
        ]
        if not rows_metric:
            continue
        worst = gates.worst_by_verdict(rows_metric, margins[metric])
        out[f"{name}_worst"] = worst["value"]
        if metric == "eff_flen":
            out[f"{name}_worst_se"] = worst["se"]
    return out


#: simulation_seed of the second sim_telarray run of a null test (the first run keeps the default).
NULL_SIMULATION_SEED = 2


def execute(
    config_path: Path,
    output: Path,
    *,
    margins: dict[str, float],
    null_reference: bool = False,
    inject_scale: float = 1.0,
    inject_psf_scale: float = 1.0,
) -> dict[str, float | int | None]:
    """Optics comparison per offset. Variants (see main):

    null_reference: the candidate is a second sim_telarray run with simulation_seed
    NULL_SIMULATION_SEED (reference vs reference). inject_scale: candidate effective area (optical
    efficiency) x scale; inject_psf_scale: candidate PSF D80 x scale (analysis level, injected error).
    margins: equivalence margin per metric (the case file holds the same values); used only to
    choose the worst offset.
    """
    config = _config(config_path)
    output.mkdir(parents=True, exist_ok=True)
    result_tables = {}
    backends: dict[str, Any] = {}
    for name, backend, options in _runs(config, null_reference):
        backend_dir = output / name
        returncode = run_simtools(
            "simtools-validate-optics",
            options,
            backend,
            backend_dir,
        )
        backends[name] = {"dir": str(backend_dir), "returncode": returncode}
        result_tables[name] = _table(backend_dir)
    return _finish(
        config,
        result_tables,
        output,
        backends,
        margins,
        null_reference,
        inject_scale,
        inject_psf_scale,
    )


def _runs(config: dict[str, Any], null_reference: bool) -> list[tuple[str, str, dict]]:
    """(run name, ray-tracing backend, simtools options) of the two sides of the comparison."""
    configuration = config["simtools_config"]["configuration"]
    if null_reference:
        # Reference (default seed) and candidate = sim_telarray with a second simulation seed.
        return [
            ("sim_telarray", "sim_telarray", configuration),
            (
                "sim_telarray-null",
                "sim_telarray",
                {**configuration, "simulation_seed": NULL_SIMULATION_SEED},
            ),
        ]
    return [
        ("sim_telarray", "sim_telarray", configuration),
        ("obdeect", "obdeect", configuration),
    ]


def _finish(
    config: dict[str, Any],
    tables: dict[str, dict[str, list[float | None]]],
    output: Path,
    backends: dict[str, Any],
    margins: dict[str, float],
    null_reference: bool,
    inject_scale: float,
    inject_psf_scale: float,
) -> dict[str, float | int | None]:
    """Compare the backend tables and write details, plots and metrics (single run and merge)."""
    metrics, rows = evaluate(
        config, tables, margins, null_reference, inject_scale, inject_psf_scale
    )
    details = {
        "margins": margins,
        "statistical_uncertainty": STAT_BASIS,
        "configuration": config["simtools_config"]["configuration"],
        "versions": _versions(),
        "backends": backends,
        "candidate": (
            "sim_telarray second simulation seed (null test)"
            if null_reference
            else "obdeect"
        ),
        "variant": {
            "null_reference": null_reference,
            "null_simulation_seed": NULL_SIMULATION_SEED if null_reference else None,
            "inject_effective_area_scale": inject_scale,
            "inject_psf_d80_scale": inject_psf_scale,
            "injection_level": "candidate optics table (analysis level, after simtools)",
        },
        "rows": rows,
    }
    (output / "details.json").write_text(
        json.dumps(details, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    telescope = config["simtools_config"]["configuration"].get("telescope", "optics")
    _plot(rows, margins, output / "optics_relative_difference.png", telescope)
    plot_values(rows, output / "optics_values.png", telescope)
    (output / "metrics.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return metrics


def evaluate(
    config: dict[str, Any],
    tables: dict[str, dict[str, list[float | None]]],
    margins: dict[str, float],
    null_reference: bool,
    inject_scale: float,
    inject_psf_scale: float,
) -> tuple[dict[str, float | int | None], list[dict[str, Any]]]:
    """Metrics and rows of the comparison of the backend tables (no I/O).

    tables maps run names (sim_telarray and the candidate, see _runs) to column dicts; the
    tables may come from one run or be pooled from offset chunks (merge_chunks).
    """
    sim = _sorted(tables["sim_telarray"])
    cand_key = "sim_telarray-null" if null_reference else "obdeect"
    obd = _sorted(tables[cand_key])
    if inject_scale != 1.0:
        obd["eff_area"] = [
            None if v is None else v * inject_scale for v in obd["eff_area"]
        ]
    if inject_psf_scale != 1.0:
        obd["psf_cm"] = [
            None if v is None else v * inject_psf_scale for v in obd["psf_cm"]
        ]
    if len(sim["off_x"]) != len(obd["off_x"]):
        raise AdapterError("backend offset rows do not align in length")
    for key in ("off_x", "off_y"):
        if any(
            not math.isclose(a, b, rel_tol=0, abs_tol=1e-10)
            for a, b in zip(sim[key], obd[key], strict=True)
        ):
            raise AdapterError("backend offset rows do not align")

    rows = _rows(sim, obd)
    metrics: dict[str, float | int | None] = {"n_offsets": len(rows)}
    # Gate quantities: worst offset by verdict of each relative difference obdeect/sim_telarray - 1.
    # <name>_worst_se exists only for eff_flen; psf_cm and eff_area have no uncertainty in the
    # simtools output (see details["statistical_uncertainty"]).
    metrics.update(gate_quantities(rows, margins))
    return metrics, rows


# Field directions of simtools-validate-optics (ray_tracing._CARDINAL_OFFSETS).
_CARDINAL = {"N": (0.0, 1.0), "S": (0.0, -1.0), "E": (1.0, 0.0), "W": (-1.0, 0.0)}


def offsets_of(configuration: dict[str, Any]) -> list[tuple[float, float]]:
    """Field offsets (x, y) in deg in the order simtools traces them without an offset file."""
    max_offset = float(configuration["max_offset"])
    steps = int(max_offset / float(configuration.get("offset_step", 1))) + 1
    angles = np.atleast_1d(np.around(np.linspace(0, max_offset, steps), 5))
    directions = [
        d.strip().upper()
        for d in str(configuration.get("offset_directions") or "N,S,E,W").split(",")
    ]
    offsets: list[tuple[float, float]] = []
    for angle in angles:
        if math.isclose(float(angle), 0.0, rel_tol=0.0, abs_tol=1e-12):
            offsets.append((0.0, 0.0))
            continue
        for direction in directions:
            if direction in _CARDINAL:
                dx, dy = _CARDINAL[direction]
                offsets.append((dx * float(angle), dy * float(angle)))
    return offsets


def _items(
    config: dict[str, Any], null_reference: bool
) -> list[tuple[str, str, dict, int]]:
    """One simtools run per (run name, offset): (name, backend, options, offset index)."""
    configuration = config["simtools_config"]["configuration"]
    count = len(offsets_of(configuration))
    return [
        (name, backend, options, index)
        for name, backend, options in _runs(config, null_reference)
        for index in range(count)
    ]


def _write_offset_file(path: Path, offsets: list[tuple[float, float]]) -> None:
    """ECSV offset file with columns x and y (deg), read by simtools (offset_file)."""
    lines = [
        "# %ECSV 1.0",
        "# ---",
        "# datatype:",
        "# - {name: x, unit: deg, datatype: float64}",
        "# - {name: y, unit: deg, datatype: float64}",
        "x y",
    ]
    lines += [f"{x!r} {y!r}" for x, y in offsets]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_chunk(
    config_path: Path,
    output: Path,
    chunk: int,
    chunk_count: int,
    *,
    null_reference: bool = False,
) -> int:
    """Run the simtools items of one chunk: items i with i % chunk_count == chunk (one offset each).

    Each item is one simtools run of one offset (its own offset file). The per-offset tables are
    written to output/CHUNK_TABLES for merge_chunks. Simulation seeds do not depend on the offset
    list, so an offset gives the same table in any chunk. Returns the number of items run.
    """
    config = _config(config_path)
    if chunk_count < 1 or not 0 <= chunk < chunk_count:
        raise AdapterError(f"chunk {chunk} is not in 0..{chunk_count - 1}")
    output = output.resolve()
    offsets = offsets_of(config["simtools_config"]["configuration"])
    output.mkdir(parents=True, exist_ok=True)
    records = []
    for position, (name, backend, options, index) in enumerate(
        _items(config, null_reference)
    ):
        if position % chunk_count != chunk:
            continue
        offset_file = output / f"offset-{name}-{index:02d}.ecsv"
        _write_offset_file(offset_file, [offsets[index]])
        run_dir = output / "runs" / f"{name}-{index:02d}"
        run_simtools(
            "simtools-validate-optics",
            {**options, "offset_file": str(offset_file)},
            backend,
            run_dir,
        )
        records.append({"name": name, "offset_index": index, "table": _table(run_dir)})
    (output / CHUNK_TABLES).write_text(
        json.dumps(
            {
                "chunk": chunk,
                "chunk_count": chunk_count,
                "null_reference": null_reference,
                "items": records,
            },
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return len(records)


def pool_items(
    config: dict[str, Any], records: list[dict[str, Any]], null_reference: bool
) -> dict[str, dict[str, list[float | None]]]:
    """Per run name, the offset tables of all items concatenated (offset order).

    Raises AdapterError unless every (run, offset) item of the comparison occurs exactly once and
    its offsets equal the configured ones.
    """
    offsets = offsets_of(config["simtools_config"]["configuration"])
    expected = {(name, index) for name, _, _, index in _items(config, null_reference)}
    seen: dict[tuple[str, int], dict[str, list[float | None]]] = {}
    for record in records:
        key = (record["name"], record["offset_index"])
        if key not in expected:
            raise AdapterError(f"unexpected chunk item {key}")
        if key in seen:
            raise AdapterError(f"chunk item {key} occurs in more than one chunk")
        table = record["table"]
        ex, ey = offsets[key[1]]
        if len(table["off_x"]) != 1 or any(
            not math.isclose(a, ex, rel_tol=0, abs_tol=1e-10)
            or not math.isclose(b, ey, rel_tol=0, abs_tol=1e-10)
            for a, b in zip(table["off_x"], table["off_y"], strict=True)
        ):
            raise AdapterError(
                f"chunk item {key} does not hold the offset ({ex}, {ey})"
            )
        seen[key] = table
    missing = expected - set(seen)
    if missing:
        raise AdapterError(f"chunk items missing: {sorted(missing)}")
    pooled: dict[str, dict[str, list[float | None]]] = {}
    for name in sorted({name for name, _ in expected}):
        keys = sorted((k for k in seen if k[0] == name), key=lambda k: k[1])
        columns = seen[keys[0]].keys()
        pooled[name] = {
            column: [value for key in keys for value in seen[key][column]]
            for column in columns
        }
    return pooled


def merge_chunks(
    config_path: Path,
    chunk_dirs: list[Path],
    output: Path,
    *,
    margins: dict[str, float],
    null_reference: bool = False,
    inject_scale: float = 1.0,
    inject_psf_scale: float = 1.0,
) -> dict[str, float | int | None]:
    """Pool the chunk tables and compare them: the metrics equal those of one run of all items."""
    config = _config(config_path)
    records: list[dict[str, Any]] = []
    counts: set[int] = set()
    indices: set[int] = set()
    for directory in chunk_dirs:
        path = Path(directory) / CHUNK_TABLES
        if not path.is_file():
            raise AdapterError(f"missing chunk result: {path}")
        data = json.loads(path.read_text(encoding="utf-8"))
        if bool(data.get("null_reference")) != null_reference:
            raise AdapterError(f"{path}: null_reference differs from the merge step")
        counts.add(int(data["chunk_count"]))
        indices.add(int(data["chunk"]))
        records.extend(data["items"])
    if counts != {len(chunk_dirs)} or indices != set(range(len(chunk_dirs))):
        raise AdapterError(
            f"chunks incomplete: {len(chunk_dirs)} directories, chunk counts {sorted(counts)}"
        )
    tables = pool_items(config, records, null_reference)
    return _finish(
        config,
        tables,
        output.resolve(),
        {"chunks": [str(d) for d in chunk_dirs]},
        margins,
        null_reference,
        inject_scale,
        inject_psf_scale,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path.cwd())
    parser.add_argument(
        "--margins",
        required=True,
        help='equivalence margins as JSON, e.g. {"psf_cm": 0.02, "eff_area": 0.02, "eff_flen": 0.0005}',
    )
    parser.add_argument(
        "--null-reference",
        action="store_true",
        help="null test: sim_telarray with a second simulation seed replaces obdeect",
    )
    parser.add_argument(
        "--inject-scale",
        type=float,
        default=1.0,
        help="injected error: obdeect effective area (optical efficiency) x scale",
    )
    parser.add_argument(
        "--inject-psf-scale",
        type=float,
        default=1.0,
        help="injected error: obdeect PSF D80 x scale",
    )
    parser.add_argument(
        "--chunk",
        type=int,
        default=None,
        help="run only the items of this chunk (0-based; needs --chunk-count)",
    )
    parser.add_argument("--chunk-count", type=int, default=None)
    parser.add_argument(
        "--merge-chunks",
        nargs="+",
        type=Path,
        default=None,
        help="merge step: chunk result directories (each holds chunk_tables.json)",
    )
    args = parser.parse_args(argv)
    try:
        if args.merge_chunks:
            result = merge_chunks(
                args.config,
                args.merge_chunks,
                args.output,
                margins=parse_margins(args.margins),
                null_reference=args.null_reference,
                inject_scale=args.inject_scale,
                inject_psf_scale=args.inject_psf_scale,
            )
        elif args.chunk is not None:
            if args.chunk_count is None:
                parser.error("--chunk needs --chunk-count")
            result = {
                "chunk": args.chunk,
                "items": run_chunk(
                    args.config,
                    args.output,
                    args.chunk,
                    args.chunk_count,
                    null_reference=args.null_reference,
                ),
            }
        else:
            result = execute(
                args.config,
                args.output,
                margins=parse_margins(args.margins),
                null_reference=args.null_reference,
                inject_scale=args.inject_scale,
                inject_psf_scale=args.inject_psf_scale,
            )
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    except (AdapterError, OSError, ValueError) as exc:
        print(f"simtools optics adapter: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
