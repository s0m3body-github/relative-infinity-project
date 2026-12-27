"""All real speeds modulo twice the common time denominator."""
from collections import defaultdict, Counter
from fractions import Fraction as F
from . import motion as m


def endpoints():
    jumps = defaultdict(int)
    for begin, end, pos, u, mask in m.segments():
        for t in (begin, end):
            jumps[t, (pos+t*u) % m.T] ^= mask & 7
    return sorted((t, a, mask) for (t, a), mask in jumps.items() if mask)


WALLS = endpoints()


def candidates(lo, hi):
    # A nonzero jump at t=0, x=0 must be cancelled by another wall.
    assert WALLS[0] == (0, 0, 3)
    return {F(a+m.T*k, t) for t, a, _ in WALLS if t
            for k in range((lo*t-a+m.T-1)//m.T, (hi*t-a+m.T-1)//m.T)}


def constant(v):
    n, d = v.numerator, v.denominator
    old = defaultdict(int)
    for t, a, mask in WALLS:
        old[(a*d-t*n) % (m.T*d)] ^= mask
    return not any(old.values())


def sweep(lo, hi):
    vs = candidates(lo, hi)
    constant_bad = 0
    survivors = []
    for v in sorted(vs):
        if not constant(v):
            continue
        if not m.silent(next(m.cells(v))[3]):
            constant_bad += 1
            continue
        assert all(m.silent(z) for _, _, _, z in m.cells(v))
        survivors.append(str(v))
    return dict(lo=lo, hi=hi, candidates=len(vs), constant_bad=constant_bad,
                denominators=dict(Counter(F(s).denominator for s in survivors)),
                survivors=survivors, flags=[])
