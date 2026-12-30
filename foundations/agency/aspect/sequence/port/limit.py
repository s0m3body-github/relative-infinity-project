"""A common component for arbitrary policies. A separate constructive time bound."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json

from . import wire as w

REGULAR = {"sharp": (3, 4, 5), "mid": (4, 5), "soft": (7,)}
INDEP = {"sharp": (F(1, 10), F(1, 4), F(2, 5), F(3, 7)-F(1, 1000)),
         "mid": (F(1, 4), F(3, 10)), "soft": (F(1, 10),)}
PARTS = ([f"cycle-{key}-{size}-{j}" for key in REGULAR for size in REGULAR[key] for j in range(size)]
         +[f"iid-{key}-{j}" for key in INDEP for j in range(len(INDEP[key]))]
         +[f"passage-{key}-{kind}" for key in w.RATES for kind in ("edge", "half", "full")])


def match(a, r, s):
    q = w.prob(a, s)
    return (1-r)*q, a+r*q


def certificate(a, rates):
    size = len(rates)
    drift = sum(2*(1-a)*(1-r)-1 for r in rates)
    if drift <= 0:
        raise ValueError("need strictly outward drift")
    x = a/(1-a)
    # Choose any t in (x,1) with the required exponential moment below one.
    t = (1+x)/2
    while True:
        g = F(1)
        for r in rates:
            p = (1-a)*(1-r)
            g *= p*t+(1-p)/t
        if g < 1:
            break
        t = (t+1)/2
    radius = max(0, size-2)
    while size*(1-2*a)*x**(radius+2-size) > t*(1-g):
        radius += 1
    return t, radius


def barrier(t, radius, s):
    return 1-t**(s-radius) if s > radius else F(0)


def extend(a, seq, start, terminal):
    @lru_cache(None)
    def visit(i, s):
        if i == len(seq):
            return terminal(s)
        up, down = match(a, seq[i], s)
        return up*visit(i+1, s+1)+down*visit(i+1, s-1)
    return visit(0, start)


@lru_cache(None)
def kernel(a, r, s):
    up, down = match(a, r, s)
    return up.numerator*down.denominator, down.numerator*up.denominator, up.denominator*down.denominator


def iterate(a, seq, t, radius, bits):
    # At most one unit per step of backward rounding. Missing mass is disagreement.
    scale = 1 << bits
    k = len(seq)
    law = {s: int(scale*barrier(t, radius, s)) for s in range(-k, k+1, 2)}
    for j in range(k-1, -1, -1):
        prev = {}
        for s in range(-j, j+1, 2):
            u, d, denom = kernel(a, seq[j], s)
            prev[s] = (u*law[s+1]+d*law[s-1])//denom
        law = prev
    return F(law[0], scale), F(k+1, scale)


def unhit(x, k, p):
    """Probability of avoiding zero to step k, starting at x>0."""
    if k < x:
        return F(1)
    lower = (k-x)//2+1
    if p == w.HALF:
        return F(sum(comb(k, j) for j in range(lower, lower+x)), 2**k)
    i, j = p.numerator, p.denominator-p.numerator
    if not i:
        return F(0)
    if not j:
        return F(1)
    # Subtract reflected bad paths at the same endpoint, keeping original path weights.
    weight = i**lower*j**(k-lower)
    total = 0
    left, right = comb(k, lower), comb(k, lower+x)
    for u in range(lower, k+1):
        total += (left-right)*weight
        left = left*(k-u)//(u+1)
        right = right*(k-u-x)//(u+x+1)
        weight = (weight//j)*i
    return F(total, p.denominator**k)


def floor(a, r, n, k, m, h):
    # Every aligned prefix starts at s <= n. Stop the posterior estimate at -h.
    missed = unhit(n+h, k, (1-r)*(1-a))
    upper = missed+(1-missed)*w.z(a, -h)
    return max(w.HALF, w.score(a, n, m, 2*upper-1))


def passage(a, r):
    # Round down for presentation, keep conservative bounds as decimal integers.
    rows = {}
    for n, k in ((3, 32), (5, 128), (7, 512), (9, 2048), (11, 8192)):
        v = floor(a, r, n, k, n, n)
        rows[str(k)] = dict(n=n, total=2*n+k, lower_1e9=int(v*10**9))
    return dict(a=str(a), delivery=str(r), rows=rows)


def trial(part):
    kind, key, *args = part.split("-")
    a = w.RATES[key]
    if kind == "passage":
        return passage(a, w.delivery(a, args[0]))
    if kind == "cycle":
        size, j = map(int, args)
        rates = tuple(int(i == j) for i in range(size))
    else:
        rates = (INDEP[key][int(args[0])],)
    t, radius = certificate(a, rates)
    lower = lambda s: barrier(t, radius, s)
    for s in range(radius-1, radius+7):
        if extend(a, rates, s, lower) < lower(s):
            raise ArithmeticError("barrier direction")
    rows = {}
    for steps in (16, 64, 256):
        seq = rates*(steps//len(rates))
        lo, eps = iterate(a, seq, t, radius, 128)
        small, slack = iterate(a, seq, t, radius, 64)
        if small > lo+eps or lo > small+slack:
            raise ArithmeticError("rounding")
        rows[str(len(seq))] = dict(error_at_least=str(lo/2), upper_1e9=10**9-int(lo*10**9/2))
    if not lo:
        raise ArithmeticError("no positive certificate")
    return dict(a=str(a), rates=list(map(str, rates)), t=str(t), radius=radius, rows=rows,
                upper_1e9=10**9-int(lo*10**9/2))


def review(rows):
    results = {}
    for key, sizes in REGULAR.items():
        for size in sizes:
            values = [rows[f"cycle-{key}-{size}-{j}"]["upper_1e9"] for j in range(size)]
            results[key+"-"+str(size)] = dict(phases=values, upper_1e9=(sum(values)+size-1)//size)
    return results


if __name__ == "__main__":
    data = {part: trial(part) for part in PARTS}
    print(json.dumps(dict(results=data, audit=review(data)), indent=2))
