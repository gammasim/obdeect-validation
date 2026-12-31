"""Statistical gates for the validation harness.

Pure functions: an equivalence (TOST-style) verdict with power check, sample-size
planning, cluster-level standard errors (means, ratios of sums, paired fractions), the worst of
several points by verdict, two-sample distribution tests and Holm-Bonferroni multiplicity
control. SciPy is imported lazily.

Adapters use these functions for every statistical comparison and write the value, its standard
error and the sample size; the case file holds the margin. Adapters do not decide pass or fail.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from typing import Any

import numpy as np

# One-sided 95 % quantile: the two-sided 90 % interval used for equivalence.
Z90 = 1.6448536269514722


def _finite(value: float, where: str) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{where} must be finite, got {value!r}")
    return number


def quantile90(dof: float | None = None) -> float:
    """One-sided 95 % quantile: normal (``dof`` None) or Student t with ``dof`` degrees of freedom.

    Use ``dof`` when the standard error comes from a few independent runs (seeds): with K runs,
    dof = K - 1, and the normal quantile would make the interval too narrow (t_4 = 2.13 vs 1.645).
    """
    if dof is None:
        return Z90
    dof = _finite(dof, "dof")
    if dof < 1:
        raise ValueError(f"dof must be at least 1, got {dof!r}")
    from scipy import stats

    return float(stats.t.ppf(0.95, dof))


def equivalence(
    value: float | None,
    se: float | None,
    margin: float,
    power_factor: float = 4.0,
    dof: float | None = None,
) -> dict[str, Any]:
    """Equivalence verdict of ``value`` (difference to the reference) within ±margin.

    A missing or non-finite standard error (too few events) gives UNDERPOWERED.

    The 90 % interval ``value ± q * se`` must lie inside ``[-margin, margin]``, with q the normal
    quantile Z90, or the Student t quantile for ``dof`` degrees of freedom (see quantile90).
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
    quantile = quantile90(dof)
    lower = value - quantile * se
    upper = value + quantile * se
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


VERDICT_ORDER = ("FAIL", "UNDERPOWERED", "PASS")


def worst_by_verdict(
    rows: Sequence[dict[str, Any]],
    margin: float,
    power_factor: float = 4.0,
    dof: float | None = None,
) -> dict[str, Any]:
    """The row that decides an equivalence over several points (offsets, levels, thresholds).

    Each row has ``value`` and ``se`` (other keys are kept). The verdict of every row is computed;
    the returned row is the one with the worst verdict (FAIL before UNDERPOWERED before PASS),
    ties broken by the larger ``|value| / margin``. Choosing by |value| alone would let a PASS point
    with a large, well-measured difference hide a FAIL or UNDERPOWERED point. The returned dict is
    the row plus ``verdict`` and ``index``; an empty list raises ValueError.
    """
    if not rows:
        raise ValueError("worst_by_verdict needs at least one row")
    judged = []
    for index, row in enumerate(rows):
        verdict = equivalence(
            row.get("value"), row.get("se"), margin, power_factor, dof
        )
        size = abs(row["value"]) / margin if row.get("value") is not None else math.inf
        judged.append((VERDICT_ORDER.index(verdict["verdict"]), -size, index, verdict))
    _, _, index, verdict = min(judged)
    return {**rows[index], "verdict": verdict["verdict"], "index": index}


def ratio_bias(
    numerator: Sequence[float], denominator: Sequence[float]
) -> tuple[float, float]:
    """Relative bias sum(num)/sum(den) - 1 and its cluster-robust standard error.

    One entry per cluster (event or shower: telescopes of one shower are correlated, so they
    belong to one cluster). residual_k = num_k - R den_k; se = sqrt(K/(K-1) sum residual_k^2) /
    sum(den), the linearised ratio-of-sums error.
    """
    num = np.asarray(numerator, dtype=float)
    den = np.asarray(denominator, dtype=float)
    if num.shape != den.shape:
        raise ValueError("numerator and denominator must have the same length")
    k = num.size
    if k < 2 or den.sum() <= 0:
        raise ValueError(
            "a ratio needs at least two clusters with a positive reference"
        )
    ratio = num.sum() / den.sum()
    residual = num - ratio * den
    se = math.sqrt(k / (k - 1) * float(np.sum(residual**2))) / float(den.sum())
    return float(ratio - 1.0), float(se)


def _ratio_residuals(
    num: Sequence[float], den: Sequence[float]
) -> tuple[float, np.ndarray]:
    n = np.asarray(num, dtype=float)
    d = np.asarray(den, dtype=float)
    if n.size < 2 or d.sum() <= 0:
        raise ValueError(
            "a ratio needs at least two clusters with a positive denominator"
        )
    ratio = float(n.sum() / d.sum())
    return ratio, (n - ratio * d) / d.sum()


def cluster_sum_se(z: np.ndarray) -> float:
    k = z.size
    return float(math.sqrt(k / (k - 1) * float(np.sum(z**2))))


def paired_ratio_difference(
    num_a: Sequence[float],
    den_a: Sequence[float],
    num_b: Sequence[float],
    den_b: Sequence[float],
) -> tuple[float, float]:
    """R_a / R_b - 1 of two ratios of sums over the same clusters, with a paired cluster se."""
    r_a, z_a = _ratio_residuals(num_a, den_a)
    r_b, z_b = _ratio_residuals(num_b, den_b)
    if r_b == 0:
        raise ValueError("reference ratio is zero")
    dz = z_a / r_b - r_a * z_b / r_b**2
    return float(r_a / r_b - 1.0), cluster_sum_se(dz)


def paired_fraction_difference(
    hits_a: Sequence[float],
    total_a: Sequence[float],
    hits_b: Sequence[float],
    total_b: Sequence[float],
) -> tuple[float, float]:
    """Fraction difference (a - b) over the same clusters, with a paired cluster se."""
    r_a, z_a = _ratio_residuals(hits_a, total_a)
    r_b, z_b = _ratio_residuals(hits_b, total_b)
    return float(r_a - r_b), cluster_sum_se(z_a - z_b)


def paired_flag_difference(
    reference: Sequence[bool], candidate: Sequence[bool]
) -> tuple[float, float]:
    """Candidate minus reference fraction of True flags over paired events, and its paired se.

    Clusters are events. se = sqrt(discordant - (c - r)^2 / n) / n (paired discordant formula,
    no K/(K-1) factor, unlike paired_fraction_difference).
    """
    ref = np.asarray(reference, dtype=bool)
    cand = np.asarray(candidate, dtype=bool)
    n = ref.size
    if n < 2 or cand.size != n:
        raise ValueError("a paired fraction needs at least two events on both sides")
    cand_only = int(np.sum(cand & ~ref))
    ref_only = int(np.sum(ref & ~cand))
    diff = (cand_only - ref_only) / n
    variance = max(cand_only + ref_only - (cand_only - ref_only) ** 2 / n, 0.0)
    return float(diff), float(math.sqrt(variance) / n)


def mcnemar_exact_p(first_only: int, second_only: int) -> float:
    """Two-sided exact McNemar (binomial) p-value on the discordant pairs (symmetric in its arguments)."""
    n = first_only + second_only
    if n == 0:
        return 1.0
    k = min(first_only, second_only)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / (1 << n)  # exact integers
    return min(1.0, 2.0 * tail)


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


def clustered_mean_se(values, clusters) -> tuple[float, float]:
    """Mean and its cluster-robust standard error: values of one cluster (a shower seen by
    several telescopes or reused core positions) are correlated. Equal to cluster_mean_se when
    every value is its own cluster; se is inf for fewer than 2 clusters."""
    values = np.asarray(list(values), dtype=float)
    _, index = np.unique(np.asarray(list(clusters)), return_inverse=True)
    n, groups = values.size, int(index.max()) + 1 if values.size else 0
    if groups < 2:
        return (float(values.mean()) if n else 0.0), math.inf
    mean = float(values.mean())
    sums = np.bincount(index, weights=values - mean)
    return mean, float(math.sqrt(groups / (groups - 1) * np.sum(sums**2)) / n)


def paired_symmetric_difference(
    candidate: Sequence[float], reference: Sequence[float], clusters=None
) -> tuple[float, float]:
    """Mean and standard error of the per-event difference ``2 (c - r) / (c + r)``.

    Unlike ``c / r - 1``, whose mean is positive when candidate and reference only scatter around
    the same value (mean of a ratio), this changes sign when the two samples are exchanged, so two
    equivalent samples give zero. Equal to the relative difference to first order. Only events
    with both values positive contribute.
    """
    if len(candidate) != len(reference):
        raise ValueError("candidate and reference must have the same length")
    groups = range(len(candidate)) if clusters is None else clusters
    used = [
        (c, r, g) for c, r, g in zip(candidate, reference, groups) if c > 0 and r > 0
    ]
    return clustered_mean_se(
        [2.0 * (c - r) / (c + r) for c, r, _ in used], [g for *_, g in used]
    )


#: SciPy clamps the Anderson-Darling p-value to [0.001, 0.25]; a value at the floor means "below 0.001".
AD_PVALUE_FLOOR = 0.001
AD_PVALUE_CAP = 0.25


def anderson_darling_2samp(a: Sequence[float], b: Sequence[float]) -> float:
    """Anderson-Darling k-sample p-value (SciPy's significance level, clamped to [0.001, 0.25])."""
    import warnings

    from scipy import stats

    samples = [np.asarray(a, dtype=float), np.asarray(b, dtype=float)]
    with warnings.catch_warnings():
        # SciPy warns when it floors or caps the p-value; the clamp is handled in
        # distribution_pvalue.
        warnings.filterwarnings("ignore", message=".*p-value (floored|capped).*")
        try:
            result = stats.anderson_ksamp(samples, variant="midrank")
        except TypeError:  # SciPy versions without the ``variant`` argument
            result = stats.anderson_ksamp(samples)
    return float(result.pvalue)


def distribution_pvalue(a: Sequence[float], b: Sequence[float]) -> dict[str, Any]:
    """The one distribution test of all gates: the k-sample Anderson-Darling test.

    Returns ``test`` ("ad"), ``pvalue`` (the value that enters :func:`holm`), ``pvalue_scipy``
    (as SciPy reports it) and ``floored`` (True when SciPy clamped it to its 0.001 floor).
    A floored p-value counts as "p <= 0.001": ``pvalue`` is then 0.0, since Holm at alpha = 0.001
    could otherwise never reject it. Record ``floored`` next to the p-value in the results.
    """
    raw = anderson_darling_2samp(a, b)
    floored = raw <= AD_PVALUE_FLOOR + 1e-12
    return {
        "test": "ad",
        "pvalue": 0.0 if floored else raw,
        "pvalue_scipy": raw,
        "floored": bool(floored),
    }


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
