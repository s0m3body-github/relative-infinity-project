"""Exact single-observable certificate for binary probes of a normalized fuzzy sphere."""

from fractions import Fraction
from math import ceil, comb

from .membrane import casimir


def record_distance(rank, trials):
    """Maximum total variation for fresh binary probes with full outcomes retained."""
    casimir(rank)
    if not isinstance(trials, int) or trials < 1:
        raise ValueError("The trial count must be a positive integer.")
    # Common denominator for Binomial(trials, 1/2 + 1/(rank+1)) and the fair law.
    scale = rank + 1
    fair = scale**trials
    difference = sum(
        comb(trials, k) * abs((scale + 2) ** k * (scale - 2) ** (trials - k) - fair)
        for k in range(trials + 1)
    )
    return Fraction(difference, 2 * (2 * scale) ** trials)


def minimum_rank(trials, tolerance):
    if not isinstance(tolerance, Fraction) or not 0 < tolerance < 1:
        raise ValueError("Supply a rational tolerance strictly between zero and one.")
    lo, hi = 1, max(2, ceil(trials / tolerance) - 1)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if record_distance(mid, trials) <= tolerance:
            hi = mid
        else:
            lo = mid
    assert record_distance(hi, trials) <= tolerance
    assert hi == 2 or record_distance(hi - 1, trials) > tolerance
    return hi


if __name__ == "__main__":
    eps = Fraction(1, 100)
    for n in (198, 199):
        c = casimir(n)
        assert sum(Fraction(2 * k - n + 1, 2) ** 2 for k in range(n)) / (
            n * c
        ) == Fraction(1, 3)
        assert (Fraction(2, n + 1) <= eps) == (n == 199)
    for m in (1, 10, 100):
        size = minimum_rank(m, eps)
        print(m, size, format(float(record_distance(199, m)), ".8f"))
