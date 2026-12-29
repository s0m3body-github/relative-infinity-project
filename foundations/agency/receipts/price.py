"""Certify a fee across the whole prior interval, including ties on mortality."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations

from .bridge import transit, lifetime, STATION
from .use import menu, replay, training, crossings


@lru_cache(None)
def lines(a, h, p, copy, trusted):
    # Score each terminal program using chance tickets, not its design estimate.
    return set(replay(a, h, p, trusted, row[-1]) for row in menu(a, h, p, copy, trusted))


def best(rows, u, v):
    scores = [(u*x+v*y, (u+v)*s) for x, y, s in rows]
    top = max(x for x, s in scores)
    live = [s for x, s in scores if x == top]
    return top, min(live), max(live)


def outcomes(a, h, p, copy, trusted, fee, w):
    result = {}
    ordinary = [(1-w, w)]
    information = [((1-w)*lo*STATION, w*hi*STATION) for _, lo, hi in training(p)]
    information.append(((1-w)*(1-STATION), w*(1-STATION)))
    for mode, price, signals in (("skip", 0, ordinary), ("matched", fee, ordinary),
                                 ("oracle", fee, [(1-w, F(0)), (F(0), w)]),
                                 ("learn", fee, information)):
        total = [F(0)]*3
        for state, weight in transit(a, price).items():
            rules = lines(state, h, p, copy, trusted)
            for u, v in signals:
                for i, x in enumerate(best(rules, u, v)):
                    total[i] += weight*x
        result[mode] = tuple(total)
    return result


@lru_cache(None)
def active(a, h, p, copy, trusted):
    """Retain the exposed graph for direct use and at both posterior odds."""
    candidates = {(x, y) for x, y, _ in lines(a, h, p, copy, trusted)}
    knots = {F(0), F(1)}
    for (x,y), (u,v) in combinations(candidates, 2):
        if (x-u)*(y-v) >= 0:
            continue
        w = (u-x)/(y-x-v+u)
        if all((1-w)*(x-i)+w*(y-j) >= 0 for i,j in candidates):
            knots.add(w)
    return knots


def certificate(a, h, p, copy, trusted, fee):
    context = a, h, p, copy, trusted, fee
    base = {F(0), F(1)}
    for state in transit(a, 0):
        base.update(crossings(state, h, p, copy, trusted))
    grid = set(base)
    for state in transit(a, fee):
        for q in active(state, h, p, copy, trusted):
            grid.add(q)
            for _, x, y in training(p):
                grid.add(q*x/((1-q)*y+q*x))
    knots = sorted(grid)
    table = {w: outcomes(*context, w) for w in knots}

    def excess(w, label):
        return table[w][label][0]-table[w]["skip"][0]

    alternative = [lifetime(a, h, p, copy, trusted, w, fee) for w in base]
    for label in ("learn", "oracle"):
        bound = max((z["learn"][0] if label == "learn" else z["revealed"])-z["skip"][0]
                    for z in alternative)
        if bound != max(excess(w, label) for w in knots):
            raise ArithmeticError("prior supremum")

    cuts, intervals = [], []
    for w in knots:
        z = table[w]
        x, y, b = (z[k][0] for k in ("matched", "learn", "skip"))
        if y > x:
            cuts.append(STATION*(b-x)/(y-x))
    for u, v in zip(knots, knots[1:]):
        x, y = excess(u, "learn"), excess(v, "learn")
        if max(x,y) <= 0:
            continue
        if min(x,y) < 0:
            zero = u-x*(v-u)/(y-x)
            u, v = (u, zero) if x > 0 else (zero, v)
        if intervals and intervals[-1][1] == u and x > 0:
            intervals[-1] = intervals[-1][0], v
        else:
            intervals.append((u, v))
    for i in range(9):
        w = F(i, 8)
        z = lifetime(a, h, p, copy, trusted, w, fee)
        low, high = max(q for q in knots if q <= w), min(q for q in knots if q >= w)
        for label, target in (("learn", z["learn"][0]), ("skip", z["skip"][0]),
                              ("oracle", z["revealed"]), ("matched", z["matched"])):
            x, y = table[low][label][0], table[high][label][0]
            if target != (x if low == high else x+(w-low)*(y-x)/(high-low)):
                raise ArithmeticError("interpolation")
        if (z["improvement"] > 0) != any(x < w < y for x,y in intervals):
            raise ArithmeticError("open interval")
    def peak(label):
        w = max(knots, key=lambda x: excess(x, label))
        return w, excess(w, label)
    w, value = peak("learn")
    return dict(wins=intervals, peak=(w,value), oracle=peak("oracle"),
                station_cut=min(cuts, default=None), at_peak=table[w],
                vertices=[(q,table[q]) for q in knots if excess(q, "learn") > 0])
