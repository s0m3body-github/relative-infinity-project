"""Exact two-sided sign-test design at 5% size and 80% target power."""
from fractions import Fraction
from functools import lru_cache
from math import comb

GRID = 10_000


@lru_cache(None)
def critical(n):
    if n < 1:
        raise ValueError("need a positive number of independent untied people")
    tail = 0
    for k in range(n, n//2, -1):
        tail += comb(n, k)
        if 40 * tail > 2**n:
            return k + 1
    raise AssertionError("invalid tail")


def power(n, p):
    if not 0 <= p <= 1:
        raise ValueError("invalid sign probability")
    a, d = p.numerator, p.denominator
    b = d - a
    return Fraction(sum(comb(n, k) * (a**k * b**(n-k) + b**k * a**(n-k))
                        for k in range(critical(n), n+1)), d**n)


def design(n):
    goal = Fraction(4, 5)
    upper = None
    if critical(n) <= n:
        lo, hi = GRID//2, GRID
        while hi - lo > 1:
            mid = (lo + hi)//2
            if power(n, Fraction(mid, GRID)) >= goal:
                hi = mid
            else:
                lo = mid
        if not power(n, Fraction(lo, GRID)) < goal <= power(n, Fraction(hi, GRID)):
            raise ArithmeticError("power bracket")
        upper = hi
    return dict(n=n, reject_at=critical(n) if upper else None, p80_units=upper,
                power65=float(power(n, Fraction(13, 20))),
                power75=float(power(n, Fraction(3, 4))))


def plan(rows):
    if sorted(r["n"] for r in rows) != list(range(1, 161)):
        raise ValueError("incomplete count grid")
    rows = sorted(rows, key=lambda r: r["n"])
    crossings = {}
    for p in (6500, 7000, 7500):
        hits = [r["n"] for r in rows if r["p80_units"] and r["p80_units"] <= p]
        crossings[str(p)] = dict(first=min(hits), sustained_through_160=1 + max(
            n for n in range(1, 161) if n not in hits))
    return dict(units_per_one=GRID, crossings=crossings, sizes=rows)
