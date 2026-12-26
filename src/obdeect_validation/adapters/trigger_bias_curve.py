"""NSB-only accidental trigger rate vs threshold (bias curve) and the safe threshold (plan S4, S2 REQ).

Analysis of two count tables of the same telescope, NSB only, zero signal photons:
the native obdeect camera and sim_telarray in camera-only mode (Bypass_Optics = 3). Per NSB level
(x1, x5, x20) and per threshold the number of accidental trigger events is counted over an exposure
time. The rate is counts / exposure with a Poisson error sqrt(counts) / exposure.

Metrics (plan LST-TRG-02, NC-TRG-04, FC-TRG-04, SST-TRG-03), per NSB level x:
- bias_worst_ratio_minus_1_x<x>, bias_worst_se_x<x>: the threshold with the worst equivalence verdict
  (gates.worst_by_verdict at --rate-margin) among thresholds whose reference rate is at least
  --min-rate-hz. A threshold with zero native counts enters with ratio -1.
- threshold_at_nominal_rate_x<x>: threshold where the reference rate crosses the nominal rate (log
  interpolation); record only.

Safe threshold (plan SST-REQ-07, LST-REQ-04, FC-REQ-03, NC-REQ-09): the threshold where the NSB rate at
twice the dark level equals 1.5 times the proton trigger rate (log-rate interpolation).
safe_threshold() needs the proton rate table of the science tests (science-tests.md). When that
input is missing the case records the value as None (record-only, not a gate).

The native and sim_telarray NSB-only runs themselves are not part of this module (they need the
simulation environment and are a separate run step). The module analyses count tables written by them.
"""

from __future__ import annotations

import argparse
import json
import math
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from obdeect_validation import gates

#: Safe-threshold rule: NSB rate at this multiple of the dark level versus the proton rate factor.
DARK_FACTOR = 2.0
PROTON_FACTOR = 1.5


def rate_with_error(
    counts: Sequence[float], exposure_s: float
) -> tuple[np.ndarray, np.ndarray]:
    """Rates (Hz) and Poisson errors (Hz) of counts over an exposure time (s)."""
    if exposure_s <= 0:
        raise ValueError("exposure_s must be positive")
    c = np.asarray(counts, dtype=float)
    if np.any(c < 0):
        raise ValueError("counts must be non-negative")
    return c / exposure_s, np.sqrt(c) / exposure_s


def bias_comparison(
    native_counts: Sequence[float],
    reference_counts: Sequence[float],
    thresholds: Sequence[float],
    exposure_s: float,
    *,
    min_rate: float,
    margin: float,
) -> dict:
    """Relative rate bias of the native camera vs the reference per threshold (rates >= min_rate).

    The relative difference r = native / reference - 1 has se^2 = (1 + r)^2 (1/n_native + 1/n_reference)
    for Poisson counts (independent streams). A threshold with zero native counts has r = -1; the
    linear error formula gives zero there, so its se is the relative error of the reference count,
    sqrt(1 / n_reference). The worst point is chosen by verdict (gates.worst_by_verdict at margin).
    """
    thr = np.asarray(thresholds, dtype=float)
    cn = np.asarray(native_counts, dtype=float)
    cr = np.asarray(reference_counts, dtype=float)
    if not (thr.size == cn.size == cr.size):
        raise ValueError(
            "thresholds, native and reference counts must have the same length"
        )
    rate_r, _ = rate_with_error(cr, exposure_s)
    rate_n, _ = rate_with_error(cn, exposure_s)
    used = rate_r >= min_rate
    rows = []
    for i in np.nonzero(used)[0]:
        if cn[i] > 0:
            r = cn[i] / cr[i] - 1.0
            se = abs(1.0 + r) * math.sqrt(1.0 / cn[i] + 1.0 / cr[i])
        else:
            r = -1.0
            se = math.sqrt(1.0 / cr[i])
        rows.append({"threshold": float(thr[i]), "value": float(r), "se": float(se)})
    if not rows:
        return {
            "bias_points": 0,
            "bias_worst_ratio_minus_1": float("nan"),
            "bias_worst_se": float("inf"),
            "bias_worst_threshold": float("nan"),
            "rows": [],
        }
    worst = gates.worst_by_verdict(rows, margin)
    return {
        "bias_points": len(rows),
        "bias_worst_ratio_minus_1": worst["value"],
        "bias_worst_se": worst["se"],
        "bias_worst_threshold": worst["threshold"],
        "rate_native_hz": rate_n.tolist(),
        "rate_reference_hz": rate_r.tolist(),
        "rows": rows,
    }


def equivalence_verdict(bias: dict, margin: float) -> dict:
    """Equivalence verdict of the worst-case relative rate bias (gates.equivalence)."""
    if bias["bias_points"] == 0:
        return {
            "verdict": "UNDERPOWERED",
            "reason": "no threshold with reference rate at or above min_rate",
        }
    return gates.equivalence(
        bias["bias_worst_ratio_minus_1"], bias["bias_worst_se"], margin
    )


def threshold_at_rate(
    thresholds: Sequence[float], rates: Sequence[float], target: float
) -> float | None:
    """Threshold where the rate crosses target, interpolating log(rate) linearly in threshold.

    Rates must not be negative and should decrease with threshold; a zero rate (no accidental
    trigger in the exposure) counts as log rate -inf. Returns None when the target is not bracketed.
    """
    thr = np.asarray(thresholds, dtype=float)
    r = np.asarray(rates, dtype=float)
    if np.any(r < 0) or target <= 0:
        raise ValueError("rates must be non-negative and target positive")
    order = np.argsort(thr)
    thr, r = thr[order], r[order]
    with np.errstate(divide="ignore"):
        logr = np.log(r)
    lt = math.log(target)
    for i in range(len(thr) - 1):
        a, b = logr[i] - lt, logr[i + 1] - lt
        if a >= 0 >= b:
            if a == b:
                return float(thr[i])
            frac = a / (a - b)
            return float(thr[i] + frac * (thr[i + 1] - thr[i]))
    return None


def safe_threshold(
    nsb_rates: Mapping[float, float],
    proton_rates: Mapping[float, float] | None,
    thresholds: Sequence[float],
) -> float | None:
    """Threshold where 2 x NSB rate (dark level) equals 1.5 x proton rate (log interpolation).

    nsb_rates and proton_rates map threshold -> rate (Hz) on the common thresholds. The difference of
    the logarithms log(2 nsb) - log(1.5 proton) changes sign at the safe threshold; it is found by
    linear interpolation between the two thresholds that bracket the sign change. Returns None when
    proton_rates is None (input missing: record-only) or when no sign change exists.
    """
    if proton_rates is None:
        return None
    thr = sorted(float(t) for t in thresholds)
    diff = []
    for t in thr:
        n = float(nsb_rates[t])
        p = float(proton_rates[t])
        if n <= 0 or p <= 0:
            raise ValueError(f"non-positive rate at threshold {t}")
        diff.append(math.log(DARK_FACTOR * n) - math.log(PROTON_FACTOR * p))
    for i in range(len(thr) - 1):
        a, b = diff[i], diff[i + 1]
        if a >= 0 >= b:
            if a == b:
                return thr[i]
            return thr[i] + (a / (a - b)) * (thr[i + 1] - thr[i])
    return None


def load_counts(path: Path) -> dict:
    """Count table JSON: {"thresholds": [...], "exposure_s": x, "nsb": {"1": {"native": [...], "reference": [...]}}}."""
    data = json.loads(Path(path).read_text())
    return data


def _strict(value):
    """None for NaN or infinite numbers (strict JSON; a metric with no data is null, not NaN)."""
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def analyse_table(
    table: dict,
    *,
    margin: float,
    min_rate: float,
    nominal_rate: float = 1000.0,
    proton_file: Path | None = None,
) -> dict:
    """Metrics and details of a count table (see load_counts). Used by main() and by the tests.

    margin (relative rate bias) and min_rate (Hz) come from the case file.
    """
    thresholds = table["thresholds"]
    exposure = float(table["exposure_s"])
    metrics: dict = {}
    details: dict = {"levels": {}}
    for level, data in table["nsb"].items():
        bias = bias_comparison(
            data["native"],
            data["reference"],
            thresholds,
            exposure,
            min_rate=min_rate,
            margin=margin,
        )
        verdict = equivalence_verdict(bias, margin)
        details["levels"][level] = {**bias, "equivalence": verdict}
        metrics[f"bias_worst_ratio_minus_1_x{level}"] = bias["bias_worst_ratio_minus_1"]
        metrics[f"bias_worst_se_x{level}"] = bias["bias_worst_se"]
        ref_rates, _ = rate_with_error(data["reference"], exposure)
        metrics[f"threshold_at_nominal_rate_x{level}"] = threshold_at_rate(
            thresholds, ref_rates, nominal_rate
        )
    metrics = {key: _strict(value) for key, value in metrics.items()}
    proton = None
    if proton_file is not None and Path(proton_file).is_file():
        proton_table = json.loads(Path(proton_file).read_text())
        proton = {float(k): float(v) for k, v in proton_table["rates_hz"].items()}
    safe = None  # defined with the dark-sky level (x1) only
    if "1" in table["nsb"]:
        rates = rate_with_error(table["nsb"]["1"]["reference"], exposure)[0]
        nsb_dark = {float(t): float(r) for t, r in zip(thresholds, rates)}
        safe = safe_threshold(nsb_dark, proton, thresholds)
    metrics["safe_threshold"] = safe
    details["safe_threshold_rule"] = (
        "2 x NSB (x1, reference) rate equals 1.5 x proton rate; log interpolation; "
        "record-only when the proton table is missing"
    )
    return {"metrics": metrics, "details": details}


def main(argv=None) -> int:
    from obdeect_validation.adapters import common

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--counts", type=Path, required=True, help="count table JSON (see load_counts)"
    )
    parser.add_argument(
        "--proton-rates",
        type=Path,
        default=None,
        help="proton trigger rate table from the science tests (threshold -> Hz)",
    )
    parser.add_argument(
        "--rate-margin",
        type=float,
        required=True,
        help="equivalence margin of the relative rate bias (case gate)",
    )
    parser.add_argument(
        "--min-rate-hz",
        type=float,
        required=True,
        help="reference rate (Hz) above which a threshold enters the bias comparison",
    )
    parser.add_argument(
        "--nominal-rate",
        type=float,
        default=1000.0,
        help="nominal accidental rate (Hz)",
    )
    args = parser.parse_args(argv)
    table = load_counts(args.counts)
    result = analyse_table(
        table,
        margin=args.rate_margin,
        min_rate=args.min_rate_hz,
        nominal_rate=args.nominal_rate,
        proton_file=args.proton_rates,
    )
    common.write_results(result["metrics"], result["details"], Path.cwd())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
