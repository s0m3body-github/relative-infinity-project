"""Messages after commitment, with no access to the emitter's counters."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json

from .. import mirror, swap

RATES = {"sharp": F(1, 8), "mid": F(1, 4), "soft": F(2, 5)}
DELIVERY = {"off": F(0), "tenth": F(1, 10), "quarter": F(1, 4), "twofifths": F(2, 5),
            "half": F(1, 2), "threequarters": F(3, 4), "full": F(1)}
TRACES = ("trace-off", "trace-half", "trace-full", "trace-edge")
PARTS = [s+"-"+r for s in RATES for r in (*DELIVERY, "edge")]+list(TRACES)
BUDGETS = (4, 6, 8, 12, 16, 24)
HALF = F(1, 2)


def threshold(a):
    return 1-1/(2*(1-a))


def delivery(a, name):
    return threshold(a) if name == "edge" else DELIVERY[name]


@lru_cache(None)
def z(a, s):
    return 1/(1+(a/(1-a))**s)


@lru_cache(None)
def prob(a, s):
    return a+(1-2*a)*z(a, s)


def up(a, s, r, sign):
    return (1-r)*prob(a, s)+r*int(sign > 0)


@lru_cache(None)
def start(a, n):
    # Align to the first majority. The output law up to the first command is common.
    if n < 1 or n % 2 != 1:
        raise ValueError("use an odd, nonempty block")
    return {2*i-n: comb(n, i)*(swap.like(a, n, i)+swap.like(1-a, n, i))
            for i in range(n//2+1, n+1)}


def move(law, a, r, sign):
    out = Counter()
    for s, weight in law.items():
        p = up(a, s, r, sign)
        if p:
            out[s+1] += weight*p
        if p != 1:
            out[s-1] += weight*(1-p)
    return out


def mean(law, a):
    return sum(weight*(2*z(a, s)-1) for s, weight in law.items())


@lru_cache(None)
def delta(a, n):
    return mean(start(a, n), a)


def score(a, n, m, aligned):
    return HALF+(delta(a, n)-aligned)*delta(a, m)/4


def accuracy(a, r, n, k, m, sign=-1):
    law = start(a, n)
    for _ in range(k):
        law = move(law, a, r, sign)
    return score(a, n, m, mean(law, a))


def direct(a, r, n, k, m, mode="opposite"):
    """Explicitly branch on the actual emitted report and the independent selector.

    Only the external receiver's first and last words enter the decision.
    """
    if n % 2 != 1 or m % 2 != 1:
        raise ValueError("odd blocks")
    joint = [Counter(), Counter()]
    prefix, suffix = [Counter(), Counter()], [Counter(), Counter()]
    same = [F(0), F(0)]

    def read(device, x, y, p):
        joint[device][x, y] += p
        prefix[device][x] += p
        suffix[device][y] += p
        if (x.count("1") > n//2) == (y.count("1") > m//2):
            same[device] += p

    def visit(x, y, s, t, p):
        if not p:
            return
        if t == n+k+m:
            read(1, x, y, p)
            return
        q = prob(a, s)
        for word, bit, mass in (("1", 1, p*q), ("0", -1, p*(1-q))):
            if t < n:
                visit(x+word, y, s+bit, t+1, mass)
            elif t < n+k:
                latch = 1 if x.count("1") > n//2 else -1
                cmd = {"opposite": -latch, "confirm": latch, "display": bit}[mode]
                visit(x, y, s+bit, t+1, mass*(1-r))
                visit(x, y, s+cmd, t+1, mass*r)
            else:
                visit(x, y+word, s+bit, t+1, mass)

    # Fixed emitter ignores all writes. Summing out the hidden block gives unity.
    for x in swap.words(n):
        for y in swap.words(m):
            read(0, x, y, swap.mass(a, 1-a, HALF, x+y))
    visit("", "", 0, 0, F(1))
    if any(sum(row.values()) != 1 for row in joint):
        raise ArithmeticError("lost a path")
    return dict(majority=(1+same[0]-same[1])/2, optimal=(1+swap.tv(*joint))/2,
                prefix=swap.tv(*prefix), suffix=swap.tv(*suffix))


def grid(a, r):
    # Share intermediate physical distributions, compare every allowed allocation.
    cells = {t: [] for t in BUDGETS}
    for n in range(1, max(BUDGETS)-1, 2):
        law = start(a, n)
        for k in range(1, max(BUDGETS)-n):
            law = move(law, a, r, -1)
            if sum(law.values()) != 1:
                raise ArithmeticError("mass")
            if k % 2 == 0:
                value = mean(law, a)
                for t in BUDGETS:
                    m = t-n-k
                    if m >= 1:
                        cells[t].append((score(a, n, m, value), (n, k, m)))
    out = {}
    for budget, table in cells.items():
        best = max(v for v, _ in table)
        wins = [triple for v, triple in table if v == best]
        n, k, m = wins[0]
        direct = max((1+delta(a, j)*delta(a, budget-j))/2 for j in range(1, budget, 2))
        persistent = HALF+r*(accuracy(a, F(1), n, k, m)-HALF)
        out[str(budget)] = dict(best=float(best), exact=str(best), schedule=[n, k, m], ties=len(wins),
                                searched=len(table), swap=float(direct), latched_delivery=float(persistent))
    return dict(a=str(a), delivery=str(r), threshold=str(threshold(a)), budgets=out)


def trial(part):
    name, level = part.split("-")
    if name != "trace":
        a = RATES[name]
        return grid(a, delivery(a, level))
    out = {}
    for key, a in RATES.items():
        r = delivery(a, level)
        for mode, sign in (("opposite", -1), ("confirm", 1), ("display", 0)):
            d = direct(a, r, 3, 2, 3, mode)
            expected = accuracy(a, r if sign else F(0), 3, 2, 3, sign)
            if d["prefix"] or d["suffix"] or d["majority"] != expected:
                raise ArithmeticError("trace disagreement")
            if mode != "confirm" and d["majority"] != d["optimal"]:
                raise ArithmeticError("majority lost information")
            out[key+"-"+mode] = {k: str(v) for k, v in d.items()}
    return out


if __name__ == "__main__":
    print(json.dumps({key: trial(key) for key in PARTS}, indent=2))
