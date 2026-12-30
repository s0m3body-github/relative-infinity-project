"""Exchange two physical count registers, then read the output with one retained bit."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import comb
import json

from .swap import emit, like, mass, tv, words

RATES = dict(sharp=(F(1, 8), F(7, 8), F(1, 2)), mild=(F(1, 3), F(2, 3), F(1, 2)),
             close=(F(49, 100), F(51, 100), F(1, 2)), fair=(F(1, 2),)*3,
             perfect=(F(0), F(1), F(1, 2)), biased=(F(1, 8), F(7, 8), F(1, 4)),
             offset=(F(1, 4), F(1, 2), F(1, 2)))
SYMMETRIC = ("sharp", "mild", "close", "fair", "perfect")
PARTS = [s+"-trace" for s in RATES]+[s+"-timing" for s in SYMMETRIC]


def delta(name, n):
    a, b, _ = RATES[name]
    return sum(comb(n, r)*abs(like(a, n, r)-like(b, n, r)) for r in range(n+1))/2


def direct(name, n, m):
    cfg = RATES[name]
    original, control, crossed = Counter(), Counter(), Counter()
    before = [Counter(), Counter()]
    after = [Counter(), Counter()]
    labels = [Counter(), Counter()]
    for x in words(n):
        prior = emit(*cfg, "", x)
        if not prior:
            continue
        zero, one = x.count("0"), x.count("1")
        # Only the counts are delivered. The receiver separately latches a majority bit.
        changed = "0"*one+"1"*zero
        first = int(one > zero)
        for y in words(m):
            original[x, y] = mass(*cfg, x+y)
            control[x, y] = prior*emit(*cfg, x, y)
            crossed[x, y] = prior*emit(*cfg, changed, y)
            same = first == int(y.count("1") > y.count("0"))
            for k, law in enumerate((original, crossed)):
                before[k][x] += law[x, y]
                after[k][y] += law[x, y]
                labels[k][same] += law[x, y]
    if any(sum(row.values()) != 1 for row in (original, control, crossed)):
        raise ArithmeticError("trace mass")
    return dict(ordinary=tv(original, control), history=tv(original, crossed), prefix=tv(*before),
                suffix=tv(*after), majority=labels[0][True]-labels[1][True])


def rearrange(name, n):
    # On a finite positive support a deterministic law-preserving map must be onto.
    a, b, w = RATES[name]
    prob = {i: comb(n, i)*((1-w)*like(a, n, i)+w*like(b, n, i)) for i in range(n+1)}
    support = tuple(i for i, p in prob.items() if p)
    post = {i: w*comb(n, i)*like(b, n, i)/prob[i] for i in support}
    valid, best = 0, F(0)
    for perm in permutations(support):
        if all(prob[i] == prob[j] for i, j in zip(support, perm)):
            valid += 1
            best = max(best, sum(prob[i]*abs(post[i]-post[j]) for i, j in zip(support, perm)))
    if best != delta(name, n):
        raise ArithmeticError("a permitted permutation beats the exchange")
    return valid


def trial(part):
    name, kind = part.split("-")
    if kind == "trace":
        out = {}
        for n in range(9):
            d = direct(name, n, 8-n)
            if d["ordinary"] or d["prefix"]:
                raise ArithmeticError("baseline changed")
            if name in SYMMETRIC:
                if d["history"] != delta(name, n)*delta(name, 8-n) or d["suffix"] or d["history"] != d["majority"]:
                    raise ArithmeticError("symmetric prediction")
            out[str(n)] = {k: str(v) for k, v in d.items()}
        return out
    d = [delta(name, n) for n in range(65)]
    probes, table = 0, {}
    for budget in range(1, 65):
        values = [(1+d[j]*d[budget-j])/2 for j in range(budget+1)]
        winners = [j for j, x in enumerate(values) if x == max(values)]
        probes += len(values)
        r = (budget//2-1)//2 if budget > 1 else 0
        if budget > 1 and 2*r+1 not in winners:
            raise ArithmeticError("odd split prediction")
        if budget in (1, 2, 4, 6, 8, 10, 12, 16, 32, 64):
            table[str(budget)] = dict(first=winners[0], best_exact=str(max(values)), best=float(max(values)),
                                      midpoint=float(values[budget//2]))
    return dict(budget_checks=probes, legal_maps=[rearrange(name, n) for n in range(1, 8)], table=table)


if __name__ == "__main__":
    print(json.dumps({s: trial(s) for s in PARTS}, indent=2))
