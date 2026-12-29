"""Certify a finite cut by strict likelihood witnesses. Price small losses separately."""
from bisect import bisect_right
from fractions import Fraction as F
from math import gcd

from .continuation import groups, observations
from .rates import EVENT, LIVE


def independent(ratios):
    """Sufficient arithmetic test for two log increments with irrational ratio."""
    for x in ratios:
        for y in ratios:
            if x < 1 < y and gcd(x.denominator, y.numerator) == 1:
                return x, y
    return None


def separating(lo, hi, left, right):
    """Check all products without storing the full Cartesian product."""
    for x in left:
        j = bisect_right(right, 1/(hi*x))
        if j != len(right) and lo*x*right[j] < 1:
            return x, right[j]
    return None


def depth(example):
    ratios = sorted(example)
    words = [{F(1): ()}, {k: (w,) for k, w in example.items()}]
    ordered = [list(words[0]), ratios]
    counts, certs = [], []
    def add_size():
        ext = dict(words[-1])
        for r, seq in words[-1].items():
            for s, w in example.items():
                ext.setdefault(r*s, seq+(w,))
        words.append(ext)
        ordered.append(sorted(ext))
    seen = {}
    for n in range(7):
        a, b = n//2, (n+1)//2
        if b >= len(words):
            add_size()
        starts = [0]
        witnesses = []
        for j in range(1, len(ratios)):
            i = starts[-1]
            if (i, j) not in seen:
                v = separating(ratios[i], ratios[j], ordered[a], ordered[b])
                if v:
                    x, y = v
                    if not ratios[i]*x*y < 1 < ratios[j]*x*y:
                        raise ArithmeticError("invalid suffix")
                    seen[i, j] = words[a][x]+words[b][y]
            if (i, j) in seen:
                starts.append(j)
                witnesses.append(seen[i, j])
        counts.append(len(starts))
        certs.append(dict(starts=starts, tails=witnesses))
        if len(starts) == len(ratios):
            break
    return counts, certs


def frontier(vectors, arrival):
    """Best probability with at most k contiguous groups for each k, given first survival."""
    n = len(vectors)
    costs = {}
    for j in range(1, n+1):
        a = b = F(0)
        for i in range(j-1, -1, -1):
            x, y = vectors[i]
            a, b = a+x, b+y
            later = sum(max(a*u, b*v) for u, v in vectors)
            costs[i, j] = (max(a, b)*(1-arrival)+arrival*later)/2
    exact = sum(costs[i, i+1] for i in range(n))
    level = {0: F(0)}
    best = []
    for k in range(1, n+1):
        level = {j: max(s+costs[i, j] for i, s in level.items() if i < j)
                 for j in range(k, n+1)}
        best.append(level[n])
        if level[n] == exact:
            break
    return best


def price(world, reference, detailed):
    raw = observations(world)
    ratios = {k: b/a for k, (a, b) in raw.items()}
    example = {r: k for k, r in ratios.items()}
    merged = groups(raw, ratios.get)
    ordered = sorted(example)
    vectors = [merged[r] for r in ordered]
    counts, records = depth(example)
    pair = independent(ordered)
    flags = []
    if (counts+[counts[-1]]*3)[:4] != reference["counts"]:
        flags.append("depth")
    if len(ordered) != reference["distinct"]:
        flags.append("ratios")
    saturated = counts[-1] == len(ordered)
    if not saturated and not pair:
        flags.append("unresolved")
    prob = EVENT*LIVE**4
    curves = {}
    for label, chance in (("complete", F(1)), ("optional", prob)):
        values = frontier(vectors, chance)
        old = reference[label]
        full = values[-1]
        if (len(values) != counts[1] or values[1] != F(old["binary"])
                or full != F(old["full"]) or values != sorted(values)):
            flags.append(label)
        curves[label] = dict(loss=[prob*(full-v) for v in values], setup=1-values[1]/full)
    out = dict(flags=flags, counts=counts, distinct=len(ordered), saturated=saturated,
               independent=None if not pair else [example[v] for v in pair], curves=curves)
    if detailed:
        out.update(order=[example[v] for v in ordered], certificates=records[4:])
    return out
