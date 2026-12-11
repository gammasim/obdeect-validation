"""Differential response at S5 (package showers, plan README section 2a).

The same chain case is run twice with a variant setting (A and B). What is gated is the change of
the tool-to-tool response between the two variants, not the response at one setting:

  absolute (atmosphere table A/B): value = bias_B - bias_A, margin 0.2 % (G-EQ, absolute);
  ratio  (pointing azimuth 0/180): value = (1 + bias_B) / (1 + bias_A) - 1, margin 1 % (ratio of ratios).

bias is a chain metric of chain_optics / shower_chain_params (candidate/reference - 1). The two
variant runs use independent inputs or seeds, so their standard errors are combined in
quadrature (delta method for the ratio). Verdicts come from gates.equivalence.
"""

import json
import math
import sys
from pathlib import Path

from obdeect_validation import gates
from obdeect_validation.adapters import common, site_atmosphere

#: Gate margins of the differential response (plan README 2a).
MARGINS = {"absolute": 0.002, "ratio": 0.01}
#: Metric pair: relative photoelectron bias and its event-cluster standard error.
BIAS_KEY, BIAS_SE_KEY = "chain_pe_bias", "chain_pe_bias_se"


def response_difference(bias_a, se_a, bias_b, se_b, mode, margin=None):
    """Differential response of two variants: value, se, margin and equivalence verdict.

    mode "absolute": difference of the biases; mode "ratio": ratio of the (1 + bias) responses - 1.
    """
    if mode not in MARGINS:
        raise ValueError(f"unknown mode {mode!r}; use absolute or ratio")
    margin = MARGINS[mode] if margin is None else margin
    if mode == "absolute":
        value = bias_b - bias_a
        se = math.hypot(se_a, se_b)
    else:
        ra, rb = 1.0 + bias_a, 1.0 + bias_b
        if ra <= 0:
            raise ValueError("variant A response (1 + bias) must be positive")
        value = rb / ra - 1.0
        se = math.hypot(se_b / ra, rb * se_a / ra**2)
    verdict = gates.equivalence(value, se, margin)
    return {
        "mode": mode,
        "margin": margin,
        "bias_a": bias_a,
        "bias_b": bias_b,
        **verdict,
    }


def compare_metrics(
    metrics_a, metrics_b, mode, key=BIAS_KEY, se_key=BIAS_SE_KEY, margin=None
):
    """response_difference from two metrics.json dicts (the chain bias and its se)."""
    return response_difference(
        float(metrics_a[key]),
        float(metrics_a[se_key]),
        float(metrics_b[key]),
        float(metrics_b[se_key]),
        mode,
        margin,
    )


def run_pair(
    command_a,
    command_b,
    cwd,
    mode,
    key=BIAS_KEY,
    se_key=BIAS_SE_KEY,
    margin=None,
    timeout=None,
):
    """Run the chain command of variant A and of variant B in separate directories (no shell), read
    their metrics.json and gate the differential response. Writes differential.json into cwd.

    command_a, command_b: argv lists (as in a case file, with the variant option appended).
    Raises CalledProcessError when a run fails; FileNotFoundError when a run wrote no metrics.
    """
    cwd = Path(cwd)
    dirs = site_atmosphere.run_variant_pair(command_a, command_b, cwd, timeout=timeout)
    metrics = [json.loads((d / "metrics.json").read_text()) for d in dirs]
    result = compare_metrics(metrics[0], metrics[1], mode, key, se_key, margin)
    result.update({"variant_a": str(dirs[0]), "variant_b": str(dirs[1]), "key": key})
    (cwd / "differential.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def chain_command(
    config, telescope, site, version, input_path, table=None, inject_scale=None
):
    """argv of one chain_optics run (variant of a differential case)."""
    argv = [
        sys.executable,
        "-m",
        "obdeect_validation.adapters.chain_optics",
        "--config",
        str(config),
        "--telescope",
        telescope,
        "--site",
        site,
        "--model-version",
        version,
        "--input",
        str(input_path),
    ]
    if table is not None:
        argv += ["--atmosphere-table", str(table)]
    if inject_scale is not None:
        argv += ["--inject-scale", str(inject_scale)]
    return argv


def analyse_case(root, args):
    """Differential case: two chain_optics runs (A, B) gated on the change of the tool response.

    Azimuth: --input-a and --input-b are the 0 and 180 deg inputs (mode ratio). Atmosphere: the
    same input with the aerosol/volcanic pair written here from the South atmosphere model (A is
    the reference table, B the aerosol table; mode absolute). --inject-scale-b perturbs variant B
    (injection test, expected FAIL). Returns (metrics, details) for results_main.
    """
    from obdeect_validation.adapters import site_atmosphere

    root = Path(root).resolve()
    config = Path(args.config).resolve()
    table_a = table_b = None
    input_a, input_b = args.input_a, args.input_b or args.input_a
    if args.mode == "absolute":
        base = site_atmosphere.read_ecsv_table(
            common.models_root()
            / "model_parameters"
            / "OBS-South"
            / "atmospheric_transmission"
            / "atmospheric_transmission-1.0.0.ecsv"
        )
        table_a, table_b, _ = site_atmosphere.make_aerosol_pair(
            base, root / "pair", delta_v_mag=args.delta_v_mag
        )
    command_a = chain_command(
        config,
        args.telescope,
        args.site,
        args.model_version,
        Path(input_a).resolve(),
        table_a,
    )
    command_b = chain_command(
        config,
        args.telescope,
        args.site,
        args.model_version,
        Path(input_b).resolve(),
        table_b,
        inject_scale=args.inject_scale_b,
    )
    result = run_pair(command_a, command_b, root, args.mode, margin=args.margin)
    metrics = {
        "differential_value": result["value"],
        "differential_se": result["se"],
        "differential_margin": result["margin"],
        "bias_a": result["bias_a"],
        "bias_b": result["bias_b"],
    }
    details = {
        "mode": args.mode,
        "variant_a": {
            "input": str(input_a),
            "atmosphere_table": str(table_a) if table_a else "unit",
        },
        "variant_b": {
            "input": str(input_b),
            "atmosphere_table": str(table_b) if table_b else "unit",
            "injection_scale": args.inject_scale_b,
        },
        "gate": "absolute difference of chain_pe_bias (margin 0.2 %)"
        if args.mode == "absolute"
        else "ratio of (1 + chain_pe_bias) responses - 1 (margin 1 %)",
        "reference_class": "sim_telarray",
        "obdeect_atmosphere_exercised": False,
        "verdict": result["verdict"],
        "differential_json": str(root / "differential.json"),
    }
    return metrics, details


def _add_case_arguments(parser):
    parser.add_argument("--mode", choices=("absolute", "ratio"), required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--telescope", default="LSTN-01")
    parser.add_argument("--site", default="North")
    parser.add_argument("--model-version", default="8.0.0")
    parser.add_argument("--input-a", type=Path, required=True)
    parser.add_argument("--input-b", type=Path, default=None)
    parser.add_argument("--margin", type=float, default=None)
    parser.add_argument("--delta-v-mag", type=float, default=0.065)
    parser.add_argument("--inject-scale-b", type=float, default=None)


def main_case():
    from obdeect_validation.adapters import common as _common

    _common.results_main(
        analyse_case, "differential response of two chain variants", _add_case_arguments
    )


def main(argv=None):
    """python -m obdeect_validation.adapters.shower_differential A/metrics.json B/metrics.json MODE"""
    import sys

    args = sys.argv[1:] if argv is None else argv
    if len(args) != 3:
        raise SystemExit(
            "usage: shower_differential metrics_a.json metrics_b.json absolute|ratio"
        )
    metrics_a = json.loads(Path(args[0]).read_text())
    metrics_b = json.loads(Path(args[1]).read_text())
    print(json.dumps(compare_metrics(metrics_a, metrics_b, args[2]), indent=2))


if __name__ == "__main__":
    main_case()
