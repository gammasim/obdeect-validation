"""Statistical gates for the validation harness.

Pure functions: an equivalence (TOST-style) verdict with power check, sample-size
planning, cluster-level standard errors, paired relative differences, two-sample
distribution tests and Holm-Bonferroni multiplicity control. SciPy is imported lazily.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Sequence
from typing import Any

import numpy as np

# One-sided 95 % quantile: the two-sided 90 % interval used for equivalence.
Z90 = 1.6448536269514722


def _finite(value: float, where: str) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{where} must be finite, got {value!r}")
    return number


def equivalence(
    value: float | None, se: float | None, margin: float, power_factor: float = 4.0
) -> dict[str, Any]:
    """Equivalence verdict of ``value`` (difference to the reference) within ±margin.

    A missing or non-finite standard error (too few events) gives UNDERPOWERED.

    The 90 % interval ``value ± Z90 * se`` must lie inside ``[-margin, margin]``.
    FAIL if the interval lies entirely outside the margin, UNDERPOWERED if the
    standard error exceeds ``margin / power_factor``, PASS if the interval is inside,
    otherwise (straddling the margin) FAIL.
    """
    margin = _finite(margin, "margin")
    if se is None or value is None or not math.isfinite(float(se)):
        # Too few events for a standard error (or no value at all): not decidable.
        return {
            "value": None if value is None else float(value),
            "se": float("inf") if se is None else float(se),
            "margin": margin,
            "lower": None,
            "upper": None,
            "verdict": "UNDERPOWERED",
        }
    value = _finite(value, "value")
    se = _finite(se, "se")
    power_factor = _finite(power_factor, "power_factor")
    if se < 0:
        raise ValueError(f"se must be non-negative, got {se!r}")
    if margin <= 0:
        raise ValueError(f"margin must be positive, got {margin!r}")
    if power_factor <= 0:
        raise ValueError(f"power_factor must be positive, got {power_factor!r}")
    lower = value - Z90 * se
    upper = value + Z90 * se
    if lower > margin or upper < -margin:
        verdict = "FAIL"
    elif se > margin / power_factor:
        verdict = "UNDERPOWERED"
    elif -margin <= lower and upper <= margin:
        verdict = "PASS"
    else:
        verdict = "FAIL"
    return {
        "value": value,
        "se": se,
        "margin": margin,
        "lower": lower,
        "upper": upper,
        "verdict": verdict,
    }


def required_events(
    sigma_event: float, margin: float, power_factor: float = 4.0
) -> int:
    """Events needed so that the standard error is at most ``margin / power_factor``."""
    return math.ceil((power_factor * sigma_event / margin) ** 2)


def cluster_mean_se(per_event_values: Iterable[float]) -> tuple[float, float]:
    """Mean over events and its standard error (ddof=1); se is inf for fewer than 2 events."""
    values = np.asarray(list(per_event_values), dtype=float)
    n = values.size
    if n == 0:
        return float("nan"), float("inf")
    mean = float(np.mean(values))
    if n < 2:
        return mean, float("inf")
    se = float(np.std(values, ddof=1) / math.sqrt(n))
    return mean, se


def bootstrap_se(
    values: Iterable[float],
    statistic: Callable[[np.ndarray], float],
    n_boot: int = 1000,
    seed: int = 1,
) -> float:
    """Bootstrap standard error of ``statistic`` by resampling events with replacement."""
    data = np.asarray(list(values), dtype=float)
    if data.size < 2:
        return float("inf")
    rng = np.random.default_rng(seed)
    replicas = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        sample = data[rng.integers(0, data.size, size=data.size)]
        replicas[i] = float(statistic(sample))
    return float(np.std(replicas, ddof=1))


def paired_relative_difference(
    candidate: Sequence[float], reference: Sequence[float]
) -> tuple[float, float]:
    """Mean and standard error of the per-event relative difference ``c / r - 1``.

    Only events with a positive reference value contribute.
    """
    if len(candidate) != len(reference):
        raise ValueError("candidate and reference must have the same length")
    pairs = [(c, r) for c, r in zip(candidate, reference) if r > 0]
    return cluster_mean_se(c / r - 1.0 for c, r in pairs)


def anderson_darling_2samp(a: Sequence[float], b: Sequence[float]) -> float:
    """Anderson-Darling k-sample p-value (SciPy's significance level, bounded by SciPy)."""
    from scipy import stats

    samples = [np.asarray(a, dtype=float), np.asarray(b, dtype=float)]
    try:
        result = stats.anderson_ksamp(samples, variant="midrank")
    except TypeError:  # SciPy versions without the ``variant`` argument
        result = stats.anderson_ksamp(samples)
    return float(result.pvalue)


def ks_2samp(a: Sequence[float], b: Sequence[float]) -> tuple[float, float]:
    """Two-sample Kolmogorov-Smirnov statistic and p-value."""
    from scipy import stats

    result = stats.ks_2samp(np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    return float(result.statistic), float(result.pvalue)


def holm(pvalues: Sequence[float], alpha: float = 0.001) -> list[bool]:
    """Holm-Bonferroni step-down test; True marks a rejected hypothesis (original order)."""
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    rejected = [False] * m
    for rank, index in enumerate(order):
        if pvalues[index] <= alpha / (m - rank):
            rejected[index] = True
        else:
            break
    return rejected


def distribution_verdict(pvalues: Sequence[float], alpha: float = 0.001) -> str:
    """FAIL if any p-value is rejected by Holm-Bonferroni at ``alpha``, else PASS."""
    return "FAIL" if any(holm(pvalues, alpha)) else "PASS"
