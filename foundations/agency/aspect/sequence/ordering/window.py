"""A matched pair of responsive devices and a single schedule tag."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, lcm

from ..finite.blind import RATE, TARGET, observed, base

N, M = 32, 25
FAIR = RATE/2
HALF = F(1, 2)
PARTS = [f"window-{k}" for k in range(1, N)]


def visible(k):
    return observed(1-(1-RATE)**k, M)


def ack(k):
    # Stop on the first discrepancy, without any information about its eligibility.
    return F(k, N)*(1-(1-RATE)**N)


def weights(k, j, n=N):
    return {i: F(comb(k, i)*comb(n-k, j-i), comb(n, j))
            for i in range(max(0, j+k-n), min(k, j)+1)}


def chance(j, i, r):
    return (1-r)**(j-i)-(1-r)**j


def response(k, j, r, n=N):
    return sum(w*chance(j, i, r) for i, w in weights(k, j, n).items())


def independent(k, j, r, n=N):
    # First choose the total number of actual discrepancies. Then place them.
    return sum(comb(j, d)*r**d*(1-r)**(j-d)*F(comb(k, d), comb(n, d))
               for d in range(1, min(k, j)+1))


def exhaust(n, k, j):
    # Direct enumeration at short lengths. Each solicited position has eight
    # equally weighted sign and gate states, one of which changes the sign.
    wins = 0
    for attempt in combinations(range(n), j):
        for d in range(1, j+1):
            for actual in combinations(attempt, d):
                if max(actual) < k:
                    wins += 7**(j-d)
    return F(wins, comb(n, j)*8**j)


def all_tags(values):
    # A tag groups overlap categories. Search all groups by exact subset sums.
    scale = lcm(*(x.denominator for x in values))
    totals = [0]
    for v in values:
        delta = int(v*scale)
        totals += [x+delta for x in totals]
    return F(max(map(abs, totals)), scale), len(totals)


def compare(k, j, exhaustive=False):
    ref = response(k, j, FAIR)
    if ref != independent(k, j, FAIR):
        raise ArithmeticError("order and count")
    pairs = weights(k, j)
    if pairs != weights(j, k):
        raise ArithmeticError("overlap law")
    differences = {i: w*(chance(j, i, FAIR)-ref) for i, w in pairs.items()}
    positive = sum(v for v in differences.values() if v > 0)
    full = sum(abs(v) for v in differences.values())/2
    tags = 0
    if exhaustive:
        optimum, tags = all_tags(differences.values())
        if optimum != positive:
            raise ArithmeticError("tag optimum")
    if positive != full or sum(differences.values()):
        raise ArithmeticError("lost observations")
    factor = 1-2*base(M)
    return dict(blind=HALF, trigger=ref, reversal=observed(ref, M),
                tag=HALF+factor*positive/2, full=HALF+factor*full/2,
                threshold=min((i for i, v in differences.items() if v > 0), default=None), tags=tags)


def trial(part):
    k = int(part.split("-")[1])
    direct = [response(k, j, RATE) for j in range(N+1)]
    if direct != [independent(k, j, RATE) for j in range(N+1)] or max(direct) > ack(k):
        raise ArithmeticError("hidden control")
    rows = [compare(k, j, k == 17) for j in range(N+1)]
    best = max(range(N+1), key=lambda j: rows[j]["tag"])
    data = dict(visible=float(visible(k)), hidden=float(observed(max(direct), M)),
                attempts=direct.index(max(direct)), acknowledged=float(observed(ack(k), M)),
                best=best, tag=float(rows[best]["tag"]), partitions=sum(r["tags"] for r in rows))
    if k == 17:
        data["by_count"] = [{name: float(v) if isinstance(v, F) else v for name, v in r.items()}
                            for r in rows]
    return data


def review(rows):
    x = rows["window-17"]
    if not (x["visible"] > TARGET > x["acknowledged"] >= x["hidden"]):
        raise ArithmeticError("window forecast")
    return dict(first=min(k for k in range(1, 32) if rows[f"window-{k}"]["visible"] >= TARGET),
                best_count=x["best"], partitions=x["partitions"])
