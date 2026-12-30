"""Backward rewards and readout. Independent of cap's state propagation."""
from fractions import Fraction as F
from functools import lru_cache

SCALE = 1 << 96


def check(k, seq, record):
    def inc(s):
        return min(s+1, k)

    def dec(s):
        return max(s-1, -k)

    states = range(-k, k+1)
    odds = {s: F(7)**s for s in states}
    rate = {s: (1+7*x)/(8*(1+x)) for s, x in odds.items()}

    @lru_cache(None)
    def read(s, n=9, need=5):
        if not n:
            return F(need <= 0)
        return rate[s]*read(inc(s), n-1, need-1)+(1-rate[s])*read(dec(s), n-1, need)

    # Signed count need not encode the majority when the stops are reached.
    val = {s: (int(SCALE*read(s)), 0, 0) for s in states}
    for r in reversed(seq):
        old, val = val, {}
        for s in states:
            p = (1-r)*rate[s]
            numer, denom = p.numerator, p.denominator
            hi, lo = old[inc(s)], old[dec(s)]
            change = int(SCALE*r*rate[s])
            travel = int(SCALE*(p*(s < k)+(1-p)*(s > -k)))
            val[s] = tuple(b+(numer*(a-b))//denom+cost
                           for a, b, cost in zip(hi, lo, (0, change, travel)))

    @lru_cache(None)
    def start(s, n, need):
        if not n:
            return val[s if need <= 0 else -s]
        x, y = start(inc(s), n-1, need-1), start(dec(s), n-1, need)
        return tuple(v+int((rate[s]*(u-v))//1) for u, v in zip(x, y))

    # Each step floors the mean and at most one reward.
    for key, lower in zip(("agree0", "changed", "steps"), start(0, 9, 5)):
        if abs(F(lower, SCALE)-F(record[key], 10**12)) > F(1, 10**12):
            raise ArithmeticError("backward "+key)
    return 3
