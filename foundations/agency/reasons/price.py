"""Classify actual receiver records and optimize arbitrary address blocks."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

HALF = F(1, 2)


def records(q, pi, f0, f1, e=0, s=0):
    """Split a uniform probe coin into its observable threshold intervals."""
    cuts = sorted({F(0), F(1), f0, f1})
    bins = [Counter() for _ in range(4)]
    moves = Counter()
    for r, live in product((0, 1), repeat=2):
        for lo, hi in zip(cuts, cuts[1:]):
            flip = int(lo < (f0, f1)[r])
            mass = HALF*(pi if r else 1-pi)*(hi-lo)
            p = q*(r ^ (live & flip))
            moves[1 if p > q*r else -1] += mass*abs(p-q*r)
            observed = e+(1-2*e)*p
            next_line = s+(1-2*s)*live
            for y in (0, 1):
                diff = mass*(observed if y else 1-observed)*(2*next_line-1)
                for table, key in zip(bins, (y, (y,r), (y,flip), (y,lo))):
                    table[key] += diff
    best = [HALF+sum(map(abs, c.values()))/2 for c in bins]
    return (sum(moves.values()), abs(moves[1]-moves[-1]), *best)


def disturbance(q, pi):
    flags, checked = set(), 0
    frontier = Counter()
    for a, b in product(range(9), repeat=2):
        f0, f1 = F(a,8), F(b,8)
        up, down = q*(1-pi)*f0/2, q*pi*f1/2
        for e, s in product((0, F(1,8), HALF, 1), (0, F(1,4), HALF, F(3,4), 1)):
            scale = abs((1-2*e)*(1-2*s))
            d, delta, erased, kept, flip, coin = records(q, pi, f0, f1, e, s)
            if (d, delta) != (up+down, abs(up-down)):
                flags.add("disturbance")
            if (erased, kept) != (HALF+delta*scale, HALF+d*scale):
                flags.add("response")
            if flip != erased or not erased <= coin <= kept:
                flags.add("leak")
            if not (e or s):
                frontier[d] = max(frontier[d], erased)
            checked += 1
    if pi == HALF and any(p != HALF + min(d, q/2-d) for d,p in frontier.items()):
        flags.add("frontier")
    return dict(flags=sorted(flags), cases=checked,
                frontier={str(d): str(x) for d,x in sorted(frontier.items())},
                leak=[str(x) for x in records(q, F(3,4), 1, F(1,3))])


def values(q, h, block):
    """Exact optimal earnings, charging the first probe separately.

    Values are homogeneous in the two remaining line masses. Once a block
    succeeds, all further uses should keep its address. Before that event
    the maximization compares both choices at every block boundary.
    """
    miss = 1-q

    @lru_cache(None)
    def solve(n, a, b):
        if not n:
            return 0
        length = min(block, n)
        k = n-length
        failure = miss**length
        best = []
        for active, passive in ((a,b), (b,a)):
            earned = active*length*q
            revealed = active*(1-failure)*k*q
            undecided = solve(k, active*failure, passive)
            best.append(earned+revealed+undecided)
        return max(best)

    without = solve(h, HALF, HALF)
    with_probe = HALF*q*h*q + solve(h, HALF*miss, HALF)
    return without, with_probe, with_probe-without


def predicted(q, h, block):
    return q*q*sum(min(block, h-k)*(1-q)**(k//2)
                   for k in range(0, h, 2*block))/2


def block_check(q, h, blocks):
    gains, flags = {}, []
    for length in blocks:
        base, paid, gain = values(q, h, length)
        if gain != predicted(q, h, length):
            flags.append(length)
        if length == 1 and gain != q*(1-(1-q)**((h+1)//2))/2:
            flags.append("adaptive")
        if length >= h and gain != h*q*q/2:
            flags.append("fixed")
        if q == F(7,8) and (gain > 1) != (length >= 3 and h >= 3):
            flags.append("price")
        if length in (1, 2, 3, 4, h):
            gains[str(length)] = [str(x) for x in (base, paid, gain)]
    return dict(flags=flags, q=str(q), h=h, cases=len(blocks), gains=gains)
