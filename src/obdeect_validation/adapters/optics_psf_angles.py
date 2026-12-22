"""On-axis cumulative PSF (LSTN-01) and mean incidence angles (SSTS-01): simtools with both backends.

Both parts run the same simtools applications with ``ray_tracing_backend`` set to sim_telarray and
to obdeect, on K seeds (instrument and simulation seed equal, the same seed for both backends), and
compare per seed.

``psf``: ``simtools-validate-optics --type cumulative_psf`` with the measured LST PSF curve
(``PSFcurve_data_v2.ecsv``, simtools integration resource; zenith 20 deg). Quantity: on-axis D80
from the ray-tracing results table. The simtools application writes the cumulative curve only as a
figure, so the curve itself is not compared here (the D80 is its 80 % point).

``angles``: ``simtools-derive-incident-angle`` for SSTS-01 at 1 deg off axis, 10^6 photons per run.
Quantities: mean incidence angle on the focal surface, on the primary and on the secondary mirror
(photons that complete the optical path, unweighted; mean of the histogram that simtools writes:
1000 bins for the focal surface, 100 bins for the mirrors).

Output. For each seed k, d_k = obdeect_k - sim_telarray_k (angles: degrees; D80: relative,
obdeect/sim_telarray - 1). The value is the mean of d_k over the seeds, its standard error the
seed spread std / sqrt(K) (gates.cluster_mean_se), and dof = K - 1. The case compares the value and
its se with the margin (equivalence, Student t with dof). Metrics: psf_d80_rel(_se, _dof) and
angle_<mirror>_delta_deg(_se) with angle_<mirror>_dof.

The sim_telarray side needs the container; the obdeect side runs wherever simtools runs.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

from obdeect_validation import gates
from obdeect_validation.adapters import common
from obdeect_validation.adapters.simtools_validate_optics import (
    AdapterError,
    _table,
    run_simtools,
)

BACKENDS = ("sim_telarray", "obdeect")
MIRRORS = ("focal", "primary", "secondary")


StudyError = AdapterError


def _config(path: Path, part: str) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise StudyError(f"cannot read config {path}: {exc}") from exc
    if not isinstance(value, dict) or part not in value:
        raise StudyError(f"config must contain a '{part}' section")
    section = value[part]
    base = section.get("simtools_config")
    expected = {
        "psf": "simtools-validate-optics",
        "angles": "simtools-derive-incident-angle",
    }[part]
    if not isinstance(base, dict) or base.get("application") != expected:
        raise StudyError(f"{part}.simtools_config.application must be {expected}")
    options = base.get("configuration")
    if not isinstance(options, dict) or "ray_tracing_backend" in options:
        raise StudyError(
            f"{part}.simtools_config.configuration must omit ray_tracing_backend"
        )
    seeds = section.get("seeds")
    if not isinstance(seeds, list) or len(seeds) < 3:
        raise StudyError(f"{part}.seeds needs at least three seeds")
    return section


def _seed_options(options: dict[str, Any], seed: int) -> dict[str, Any]:
    return {**options, "instrument_seed": seed, "simulation_seed": [seed]}


def _paired_gate(
    obdeect: list[float], sim_telarray: list[float], relative: bool
) -> dict[str, float | int]:
    """Mean over seeds of the paired per-seed difference (obdeect - sim_telarray, or the ratio - 1).

    Seeds are paired: element k of both lists comes from the same instrument and simulation seed.
    """
    if len(obdeect) != len(sim_telarray) or len(obdeect) < 3:
        raise StudyError(
            "paired seed values need the same length and at least three seeds"
        )
    if relative:
        if any(s == 0 for s in sim_telarray):
            raise StudyError(
                "sim_telarray value is zero; relative difference undefined"
            )
        deltas = [o / s - 1.0 for o, s in zip(obdeect, sim_telarray, strict=True)]
    else:
        deltas = [o - s for o, s in zip(obdeect, sim_telarray, strict=True)]
    mean, se = gates.cluster_mean_se(deltas)
    if not math.isfinite(se):
        raise StudyError("standard error undefined")
    return {"value": mean, "se": se, "dof": len(deltas) - 1}


# --- psf -------------------------------------------------------------------------------------


def _on_axis_d80_cm(output: Path) -> float:
    table = _table(output)
    matches = [
        value
        for x, y, value in zip(
            table["off_x"], table["off_y"], table["psf_cm"], strict=True
        )
        if abs(x) < 1e-10 and abs(y) < 1e-10
    ]
    if len(matches) != 1 or matches[0] is None:
        raise StudyError(f"expected exactly one finite on-axis psf_cm in {output}")
    return float(matches[0])


def execute_psf(section: dict[str, Any], output: Path) -> dict[str, float | int]:
    options = section["simtools_config"]["configuration"]
    values: dict[str, list[float]] = {}
    for backend in BACKENDS:
        values[backend] = []
        for seed in section["seeds"]:
            run = output / backend / f"seed{seed}"
            run_simtools(
                "simtools-validate-optics",
                _seed_options(options, int(seed)),
                backend,
                run,
            )
            values[backend].append(_on_axis_d80_cm(run))
    gate = _paired_gate(values["obdeect"], values["sim_telarray"], relative=True)
    metrics: dict[str, float | int] = {
        "psf_d80_rel": gate["value"],
        "psf_d80_rel_se": gate["se"],
        "psf_d80_rel_dof": gate["dof"],
    }
    details = {
        "seeds": [int(s) for s in section["seeds"]],
        "d80_cm_per_seed": values,
        "gate": gate,
    }
    output.mkdir(parents=True, exist_ok=True)
    common.write_results(metrics, details, root=output)
    return metrics


# --- angles ----------------------------------------------------------------------------------


def _histogram_mean(path: Path) -> float:
    from astropy.table import QTable

    table = QTable.read(path, format="ascii.ecsv")
    angle = table["incidence_angle"].to_value("deg")
    weight = [float(w) for w in table["fraction"]]
    total = sum(weight)
    if not total > 0:
        raise StudyError(f"empty incidence-angle histogram {path}")
    return sum(a * w for a, w in zip(angle, weight, strict=True)) / total


def _angle_means(run: Path, telescope: str) -> dict[str, float]:
    focal = sorted(run.glob("incident_angles/*.ecsv"))
    if len(focal) != 1:
        raise StudyError(f"expected one incident_angles/*.ecsv under {run}")
    means = {"focal": _histogram_mean(focal[0])}
    for mirror in ("primary", "secondary"):
        path = run / telescope / f"{mirror}_mirror_incidence_angle.ecsv"
        if not path.is_file():
            raise StudyError(f"missing {path}")
        means[mirror] = _histogram_mean(path)
    return means


def execute_angles(section: dict[str, Any], output: Path) -> dict[str, float | int]:
    options = section["simtools_config"]["configuration"]
    telescope = options["telescope"]
    values: dict[str, dict[str, list[float]]] = {
        b: {m: [] for m in MIRRORS} for b in BACKENDS
    }
    for backend in BACKENDS:
        for seed in section["seeds"]:
            run = output / backend / f"seed{seed}"
            run_simtools(
                "simtools-derive-incident-angle",
                _seed_options(options, int(seed)),
                backend,
                run,
            )
            for mirror, mean in _angle_means(run, telescope).items():
                values[backend][mirror].append(mean)
    gates_out = {
        mirror: _paired_gate(
            values["obdeect"][mirror], values["sim_telarray"][mirror], relative=False
        )
        for mirror in MIRRORS
    }
    metrics: dict[str, float | int] = {}
    for mirror in MIRRORS:
        metrics[f"angle_{mirror}_delta_deg"] = gates_out[mirror]["value"]
        metrics[f"angle_{mirror}_delta_deg_se"] = gates_out[mirror]["se"]
        metrics[f"angle_{mirror}_dof"] = gates_out[mirror]["dof"]
    details = {
        "seeds": [int(s) for s in section["seeds"]],
        "values_deg": values,
        "gates": gates_out,
    }
    output.mkdir(parents=True, exist_ok=True)
    common.write_results(metrics, details, root=output)
    return metrics


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", choices=("psf", "angles"))
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path.cwd())
    args = parser.parse_args(common.consume_injection(argv))
    try:
        section = _config(args.config, args.part)
        run = execute_psf if args.part == "psf" else execute_angles
        print(json.dumps(run(section, args.output), indent=2, sort_keys=True))
        return 0
    except (StudyError, OSError, ValueError) as exc:
        print(f"optics PSF and angle study: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
