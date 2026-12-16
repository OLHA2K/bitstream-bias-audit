"""Exact two-sided tests under a fair, independent-bit null hypothesis."""
from functools import lru_cache
from random import Random
from typing import Iterable


@lru_cache(maxsize=16)
def _lower_tail_counts(n: int) -> tuple[int, ...]:
    """Cumulative binomial coefficient sums through floor(n/2)."""
    if n < 1:
        raise ValueError("n must be positive")
    coefficient = 1
    total = 1
    counts = [total]
    for k in range(1, n // 2 + 1):
        coefficient = coefficient * (n - k + 1) // k
        total += coefficient
        counts.append(total)
    return tuple(counts)


def exact_fair_binomial_pvalue(k: int, n: int) -> float:
    """Two-sided exact p-value for Binomial(n, 1/2), by symmetry."""
    if not (isinstance(n, int) and isinstance(k, int) and n >= 1 and 0 <= k <= n):
        raise ValueError("require integer 0 <= k <= n and n >= 1")
    tail = _lower_tail_counts(n)[min(k, n - k)]
    return min(1.0, (2 * tail) / (1 << n))


def audit(bits: Iterable[int], alpha: float = 0.05) -> dict:
    """Test marginal frequency and agreement of non-overlapping pairs.

    The two tests share observations, so their p-values need not be
    independent. Bonferroni controls the family-wise false-positive rate
    under the joint IID fair-bit null without assuming test independence.
    """
    data = tuple(bits)
    if len(data) < 2 or any(b not in (0, 1) for b in data):
        raise ValueError("provide at least two binary observations")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be in (0, 1)")
    n = len(data)
    pairs = n // 2
    ones = sum(data)
    agreements = sum(data[i] == data[i + 1] for i in range(0, 2 * pairs, 2))
    p_frequency = exact_fair_binomial_pvalue(ones, n)
    p_agreement = exact_fair_binomial_pvalue(agreements, pairs)
    cutoff = alpha / 2
    return {
        "n": n, "ones": ones, "one_rate": ones / n,
        "pairs": pairs, "agreements": agreements,
        "agreement_rate": agreements / pairs,
        "p_frequency": p_frequency, "p_agreement": p_agreement,
        "frequency_flag": p_frequency <= cutoff,
        "agreement_flag": p_agreement <= cutoff,
        "any_flag": min(p_frequency, p_agreement) <= cutoff,
    }


def generate(source: str, n: int, seed: int, strength: float | None = None) -> list[int]:
    """Generate toy streams; Python Random is for simulation, not security."""
    if n < 2:
        raise ValueError("n must be at least two")
    rng = Random(seed)
    if source == "iid_fair":
        if strength is not None:
            raise ValueError("fair source has no strength parameter")
        return [int(rng.random() < 0.5) for _ in range(n)]
    if source == "iid_biased":
        p = 0.56 if strength is None else strength
        if not 0 <= p <= 1:
            raise ValueError("strength must be a probability")
        return [int(rng.random() < p) for _ in range(n)]
    if source == "markov_sticky":
        stay = 0.62 if strength is None else strength
        if not 0 <= stay <= 1:
            raise ValueError("strength must be a probability")
        bits = [int(rng.random() < 0.5)]
        for _ in range(n - 1):
            bits.append(bits[-1] if rng.random() < stay else 1 - bits[-1])
        return bits
    raise ValueError(f"unknown source: {source}")
