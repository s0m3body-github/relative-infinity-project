"""A lower bound for blind interventions using paired histories."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..finite.blind import base, TARGET, RATE

PARTS = [f"{n}-{i}" for n in (16, 24, 32, 40)
         for i in range(1 if n == 32 else 4, 33, 1 if n == 32 else 4)]
LIMIT = 2400


def support(n, p, a, b):
    """Integer counts. Maximize a*active - b*blind, tie toward greater active."""
    x, y = p.numerator, p.denominator-p.numerator
    pays = [b*x**k*y**(n-k) for k in range(n+1)]
    weights = [x**k*y**(n-k) for k in range(n+1)]
    powers = [3**j for j in range(n+1)]

    @lru_cache(None)
    def visit(t, k, j):
        if t == n:
            active = powers[j] << (2*(n-j-k))
            score = a*active-pays[k]
            return (score, active, weights[k]) if score >= 0 else (0, 0, 0)
        hold = visit(t+1, k, j)
        lo = visit(t+1, k, j+1)
        hi = visit(t+1, k+1, j)
        attempt = (lo[0]+hi[0], lo[1]+hi[1], lo[2]+hi[2])
        return max(hold, attempt)

    _, active, blind = visit(0, 0, 0)
    visit.cache_clear()
    return active, blind


def minimum(n, p, target):
    if not (0 < target < 1 and 0 < p < 1):
        raise ValueError("use nondegenerate probabilities")
    na, nb = 4**n, p.denominator**n
    lo = (0, 0)
    hi = (na, (p.denominator-p.numerator)**n)
    for it in range(128):
        b, a = hi[0]-lo[0], hi[1]-lo[1]
        point = support(n, p, a, b)
        gap = a*(point[0]-lo[0])-b*(point[1]-lo[1])
        if gap < 0:
            raise ArithmeticError("invalid supporting line")
        if gap == 0:
            slope = F(a*na, b*nb)
            floor = F(lo[1], nb)+slope*(target-F(lo[0], na))
            return dict(floor=floor, slope=slope, left=lo, right=hi, iterations=it+1)
        if point[0] < target*na:
            lo = point
        else:
            hi = point
    raise ArithmeticError("no certified intersection")


def value(n, p, slope):
    # Independent backward support evaluation in absolute masses, with no argmax.
    # A(t,k,j) = 3^j / 4^(j+k), B(t,k) = x^k*y^(t-k) / den^t.
    x, y = p.numerator, p.denominator-p.numerator
    na, nb = 4**n, p.denominator**n
    a = slope.numerator*nb
    b = slope.denominator*na
    v = {}
    for k in range(n+1):
        cost = b*x**k*y**(n-k)
        for j in range(n+1-k):
            v[k, j] = max(0, a*3**j*4**(n-k-j)-cost)
    for t in range(n-1, -1, -1):
        v = {(k, j): max(v[k, j], v[k+1, j]+v[k, j+1])
             for k in range(t+1) for j in range(t+1-k)}
    return F(v[0, 0], b*nb)


def exhaust(n, p, slope):
    # All policies on each binary history. Accept any subset of the leaves.
    words = list(product((0, 1), repeat=n))
    blind = [p**sum(w)*(1-p)**(n-sum(w)) for w in words]
    best = F(0)
    for tree in range(1 << (2**n-1)):
        score = 0
        for word, cost in zip(words, blind):
            node, mass = 0, F(1)
            for x in word:
                q = RATE*((tree >> node) & 1)
                mass *= q if x else 1-q
                node = 2*node+1+x
            score += max(0, slope*mass-cost)
        best = max(best, score)
    return best


def budget(prob):
    # Stop when even the fixed-reference false alarm budget would be exceeded.
    lo, hi = 0, 1
    while (1-prob)**hi > F(1, 20):
        if hi >= LIMIT:
            return None
        lo, hi = hi, min(LIMIT, 2*hi)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if (1-prob)**mid > F(1, 20):
            lo = mid
        else:
            hi = mid
    return hi


def trial(part):
    n, i = map(int, part.split("-"))
    p = F(i, 256)
    result = minimum(n, p, TARGET)
    slope, floor = result["slope"], result["floor"]
    if slope*TARGET-value(n, p, slope) != floor or floor <= 0:
        raise ArithmeticError("dual mismatch")
    # Use a smaller decimal lower bound only to bracket the exact run count.
    lower = F(int(floor*10**12), 10**12)
    runs = budget(lower)
    if runs:
        while runs > 1 and (1-floor)**(runs-1) <= F(1, 20):
            runs -= 1
    return dict(bound=float(floor), exact=str(floor), slope=str(slope), iterations=result["iterations"],
                runs=runs, false_alarm=float(1-(1-base(25))**runs) if runs else None)


def review(rows):
    results = {}
    for n in (16, 24, 32, 40):
        best = max((key for key in PARTS if key.startswith(f"{n}-")), key=lambda key: F(rows[key]["exact"]))
        i = int(best.split("-")[1])
        prob = F(rows[best]["exact"])
        runs = rows[best]["runs"]
        row = dict(best=best, attempt=str(F(i, 32)), effective=str(F(i, 256)))
        if runs:
            row.update(slots=(50+n)*runs, power=float(1-(1-prob)**runs), fewer=float(1-(1-prob)**(runs-1)),
                       requests=float(F(i, 32)*n*runs))
        results[str(n)] = row
    if rows[results["32"]["best"]]["false_alarm"] > 0.01:
        raise ArithmeticError("false alarm budget")
    return results
