"""An optional stream of local reference comparisons before the individual commits."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from .offer import options

MODES = ("task", "restricted", "compulsory", "optional")
TASKS = MODES[:2]


def regimes(mode):
    return (F(3,4), F(1)) if mode in TASKS else (F(0), F(1))


@lru_cache(None)
def signal(mode, x, shuffled=False):
    """Enumerate the two answers. Only equality is observed. No organism K is used."""
    probability = F(0)
    for u, other, a, b in product((0, 1), repeat=4):
        target = other if shuffled else u
        first = (1-x)/2 + x*(u==a) if mode in TASKS else F(u==a)
        second = (1-x)/2 + x*(target==b)
        if a==b:
            probability += first*second/4
    return probability


@lru_cache(None)
def lines(mode):
    """(Decision, intercept, slope) from the two-round or one-delivery experiment."""
    if mode in TASKS:
        case = json.loads(Path(__file__).with_name("demand.json").read_text())["results"]["c25"]
        if (case["q"], case["h"], case["flags"]) != (14, 2, []):
            raise ValueError("unverified controller")
        return [(action, F(a), F(b))
                for action, access in (("skip", "skip"), ("test", "full" if mode=="task" else "old"))
                for a, b in case["lines"][access]]
    ends = [options(14, F(7,8), F(b), F(3,4), F(1)) for b in (0, 1)]
    actions = [("test-own", "own"), ("test-send", "send")]
    if mode=="optional":
        actions.extend([("skip-own", "skip_own"), ("skip-send", "skip_send")])
    return [(action, ends[0][key], ends[1][key]-ends[0][key]) for action, key in actions]


def stop(mode, x):
    return max((a+b*x, (action, a, b)) for action, a, b in lines(mode))


def solve(mode, budget, risk, shuffled=False):
    """Stop or observe again. Fold posterior histories only by visits and matches."""
    lo, hi = regimes(mode)
    p, q = (signal(mode, x, shuffled) for x in (lo, hi))

    @lru_cache(None)
    def visit(n, hits):
        low = p**hits*(1-p)**(n-hits)
        high = q**hits*(1-q)**(n-hits)
        value, tree = stop(mode, (lo*low+hi*high)/(low+high))
        value *= low+high
        if n<budget and high and low:
            a, miss = visit(n+1, hits)
            b, hit = visit(n+1, hits+1)
            continuation = (1-risk)*(a+b)
            if continuation>value:
                return continuation, (miss, hit)
        return value, tree

    total, tree = visit(0, 0)
    return total/2, tree


def forward(tree, mode, x, risk, shuffled=False):
    """Propagate each birth through a frozen policy, including every calibration loss."""
    live, uses, score = F(0), F(0), F(0)
    p = signal(mode, x, shuffled)
    pending = [(tree, F(1))]
    while pending:
        node, mass = pending.pop()
        if len(node)==3:
            _, a, b = node
            live += mass
            score += mass*(a+b*x)
        else:
            uses += mass
            pending.append((node[0], mass*(1-risk)*(1-p)))
            pending.append((node[1], mass*(1-risk)*p))
    return score, uses, live


def trace(tree):
    if len(tree)==3:
        return tree[0]
    return [trace(node) for node in tree]
