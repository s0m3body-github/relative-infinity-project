"""Two local counters, one physical exchange, and a labelled external receiver."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
import json

EXAMPLES = {
    "symmetric": (F(1, 8), F(7, 8), F(1, 2)),
    "rare": (F(1, 20), F(2, 5), F(1, 9)),
    "near": (F(3, 10), F(31, 100), F(1, 2)),
    "fixed": (F(0), F(1), F(1, 2)),
    "same": (F(3, 5), F(3, 5), F(1, 3)),
    "known": (F(1, 10), F(5, 6), F(0)),
}
PARTS = [s+"-"+mode for s in EXAMPLES for mode in ("full", "budget", "walk")]


def words(k):
    return ["".join(w) for w in product("01", repeat=k)]


def like(p, k, r):
    return p**r*(1-p)**(k-r)


@lru_cache(None)
def mass(a, b, w, word):
    # Fixed box, sum over two inaccessible preparations. No write affects its rate.
    k, r = len(word), word.count("1")
    return (1-w)*like(a, k, r)+w*like(b, k, r)


@lru_cache(None)
def emit(a, b, w, incoming, word):
    # Updating box receives only a local clock and the physical count.
    k, r = len(incoming), incoming.count("1")
    out = F(1)
    for bit in word:
        low, high = (1-w)*like(a, k, r), w*like(b, k, r)
        if not low+high:
            return F(0)
        q = (a*low+b*high)/(low+high)
        out *= q if bit == "1" else 1-q
        k, r = k+1, r+int(bit)
    return out


def tv(p, q):
    return sum(abs(p[x]-q[x]) for x in set(p)|set(q))/2


def exhaust(config, n, m):
    # Each possible trace is read from the emissions only. Reattach counts once at n.
    law = [Counter() for _ in range(3)]
    unlabelled = [Counter() for _ in range(3)]
    for left, right in product(words(n), repeat=2):
        prior = emit(*config, "", left)*emit(*config, "", right)
        if not prior:
            continue
        for u, v in product(words(m), repeat=2):
            fixed = mass(*config, left+u)*mass(*config, right+v)
            straight = prior*emit(*config, left, u)*emit(*config, right, v)
            crossed = prior*emit(*config, right, u)*emit(*config, left, v)
            for i, z in enumerate((fixed, straight, crossed)):
                law[i][left, right, u, v] += z
                unlabelled[i][left, right, tuple(sorted((u, v)))] += z
    if any(sum(row.values()) != 1 for row in law):
        raise ArithmeticError("lost probability")
    return dict(ordinary=tv(law[0], law[1]), crossed=tv(law[0], law[2]),
                unlabelled=tv(unlabelled[0], unlabelled[2]))


def distance(a, b, k):
    # TV between high/low and low/high sequences. All permutations given counts are uniform.
    x = [comb(k, r)*like(a, k, r) for r in range(k+1)]
    y = [comb(k, r)*like(b, k, r) for r in range(k+1)]
    return sum(abs(y[i]*x[j]-x[i]*y[j]) for i in range(k+1) for j in range(i))


def walk(a, b, size):
    # Increment predicted by the probability of a tie in the previous block.
    plus, minus = b*(1-a), a*(1-b)
    tie = 1-plus-minus
    result, law = [F(0)], Counter({0: F(1)})
    for _ in range(size):
        result.append(result[-1]+(b-a)*law[0])
        nxt = Counter()
        for j, p in law.items():
            nxt[j+1] += p*plus
            nxt[j-1] += p*minus
            nxt[j] += p*tie
        law = nxt
        if sum(law.values()) != 1 or sum(v*(int(j > 0)-int(j < 0)) for j, v in law.items()) != result[-1]:
            raise ArithmeticError("walk increment")
    return result


def prediction(config, n, m):
    a, b, w = config
    return 2*w*(1-w)*distance(a, b, n)*distance(a, b, m)


def trial(part):
    name, mode = part.split("-")
    cfg = EXAMPLES[name]
    a, b, w = cfg
    if mode == "full":
        out = {}
        for n in range(7):
            d = exhaust(cfg, n, 6-n)
            if d["ordinary"] or d["unlabelled"] or d["crossed"] != prediction(cfg, n, 6-n):
                raise ArithmeticError("visible path mismatch")
            out[str(n)] = {k: str(v) for k, v in d.items()}
        return out
    if mode == "walk":
        d = walk(a, b, 96)
        if any(x+z > 2*y for x, y, z in zip(d, d[1:], d[2:])):
            raise ArithmeticError("concavity")
        for j in (0, 1, 2, 3, 7, 15, 31, 48, 96):
            if d[j] != distance(a, b, j):
                raise ArithmeticError("binomial distance")
        return {"D": [str(y) for y in d[:7]], "at96": float(d[-1])}
    d = walk(a, b, 64)
    totals, out = 0, {}
    for budget in range(1, 65):
        values = [2*w*(1-w)*d[k]*d[budget-k] for k in range(budget+1)]
        totals += len(values)
        if values[budget//2] != max(values):
            raise ArithmeticError("timing")
        if budget in (1, 2, 4, 6, 8, 16, 32, 64):
            out[str(budget)] = dict(best=float((1+max(values))/2), early=float((1+values[1])/2))
    return dict(checks=totals, ceiling=float(F(1, 2)+(w*(1-w) if a != b else 0)), accuracy=out)


if __name__ == "__main__":
    print(json.dumps({k: trial(k) for k in PARTS}, indent=2))
