"""SITE-GEO-04: North vs South pointing, ratio of trigger-area ratios obdeect / sim_telarray.

The geomagnetic effect is in the CORSIKA showers, which both tools share. For each pointing the
optics chain (chain_optics) runs the same photons through sim_telarray and through obdeect +
sim_telarray camera, and counts the triggered events of LSTN-01. The throw area is the same, so
the trigger-area ratio is the ratio of counts. Value:

    (N_obdeect / N_simtel)_South-input / (N_obdeect / N_simtel)_North-input - 1

The CORSIKA input with PHIP 0 is observed at telescope azimuth 180 deg, the input with PHIP 180 at
azimuth 0 deg. Per pointing d = N_obdeect / N_simtel - 1 = (candidate only - reference only) /
N_simtel, with standard error sqrt(candidate only + reference only) / N_simtel (at least one
discordant event, so that a small sample cannot give a zero error).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from obdeect_validation.adapters import common, shower_differential, site_atmosphere

#: (label, CORSIKA input, telescope azimuth [deg]).
VARIANTS = (
    ("phip0", common.VALIDATION / "inputs/gamma-20deg-20-100GeV-n2800.iact", 180),
    ("phip180", common.VALIDATION / "inputs/gamma-20deg-az180-20-100GeV-n2800.iact", 0),
)


def trigger_bias(row: dict) -> tuple[float, float, int]:
    """(N_candidate / N_reference - 1, its standard error, N_reference) of one trigger row."""
    reference = row["both"] + row["reference_only"]
    if reference == 0:
        raise ValueError("no sim_telarray trigger: the pointing has no trigger area")
    discordant = row["candidate_only"] + row["reference_only"]
    return (
        (row["candidate_only"] - row["reference_only"]) / reference,
        math.sqrt(max(discordant, 1)) / reference,
        reference,
    )


def analyse(root: Path, args):
    config = Path(args.config).resolve()
    commands = []
    for _, input_file, azimuth in VARIANTS:
        command = shower_differential.chain_command(
            config, "LSTN-01", "North", "8.0.0", input_file.resolve()
        )
        commands.append([*command, "--azimuth", str(azimuth)])
    directories = site_atmosphere.run_variant_pair(*commands, root)
    rows = []
    for directory in directories:
        details = json.loads((directory / "details.json").read_text())
        row = next(iter(details["trigger_probability_per_telescope"].values()))
        rows.append(row)
    (bias_a, se_a, n_a), (bias_b, se_b, n_b) = (trigger_bias(row) for row in rows)
    result = shower_differential.response_difference(
        bias_a, se_a, bias_b, se_b, "ratio", 0.01
    )
    metrics = {
        "trigger_area_ratio_of_ratios_minus_one": result["value"],
        "trigger_area_ratio_of_ratios_minus_one_se": result["se"],
        "phip0_reference_triggers": n_a,
        "phip180_reference_triggers": n_b,
        "phip0_trigger_count_bias": bias_a,
        "phip180_trigger_count_bias": bias_b,
        "trigger_area_phip180_over_phip0_reference": n_b / n_a,
    }
    return metrics, {"rows": {v[0]: row for v, row in zip(VARIANTS, rows)}}


def _add_arguments(parser):
    parser.add_argument("--config", type=Path, required=True)


if __name__ == "__main__":
    common.results_main(analyse, "SITE-GEO-04: azimuth trigger area", _add_arguments)
