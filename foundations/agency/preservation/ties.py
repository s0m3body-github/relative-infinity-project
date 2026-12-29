"""Identify the full range of survival rates under optimal external performance."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from .custody import execute, SLOTS
from .line import HALF, BLANK, joint, match, worlds
from ..diagnosis.rates import observation, FOUR


@lru_cache(None)
def terminal(a, b, h, n, copy, burn):
    """Reward increments in bad and good regimes, personal survival under that action."""
    result = {}
    for name in ("drop", "keep", "send", "copy"):
        if name == "copy" and not copy:
            continue
        write, send = name in ("keep", "copy"), name in ("send", "copy")
        e = a[0]-n-int(write)-2*int(send)
        if e < int(not burn) or b[0]-send < int(not burn):
            continue
        x = execute(e, a[1], h)
        y = execute(b[0]-send, b[1], h)
        local = x*write
        result[name] = (local, local+(1-local)*send*y, x)
    return result


def maximize(choices):
    value = max(x[0] for x in choices)
    return (value, min(v[1] for v in choices if v[0] == value),
            max(v[2] for v in choices if v[0] == value))


def band(a, b, h, p, copy, burn, capacity=SLOTS):
    """Do not resolve ties by order. Even a policy doing useless checks is in the menu."""
    limit = min(capacity, a[0]-int(not burn))

    @lru_cache(None)
    def visit(n, good, bad):
        mass = good+bad
        choices = [(good*y+bad*x, mass*s, mass*s)
                   for x,y,s in terminal(a, b, h, n, copy, burn).values()]
        if n < limit and mass:
            fail = visit(n+1, F(0), bad/2)
            hit = visit(n+1, good, bad/2)
            choices.append(tuple(x+y for x, y in zip(fail, hit)))
        return maximize(choices)
    return visit(0, p, 1-p)


def effects(a, b, h, p, copy, burn):
    fixed = band(a, b, h, p, copy, burn, 0)
    tested = band(a, b, h, p, copy, burn)
    return dict(fixed=fixed, tested=tested, buy=tested[0] > fixed[0],
                change="gain" if tested[1] > fixed[2] else
                       "loss" if tested[2] < fixed[1] else "overlap")


def envelope(a, b, h, copy, burn):
    """Lines for n successive matches followed by each feasible destination."""
    lines = {}
    loss = F(0)
    for n in range(1+min(SLOTS, a[0]-int(not burn))):
        actions = terminal(a, b, h, n, copy, burn)
        if n:
            loss += max(v[0] for v in actions.values())/2**n
        for name, (bad, good, _) in actions.items():
            lines[n, name] = (loss+bad/2**n, good)
    knots = {F(0), F(1)}
    for active in (lines, {k: v for k, v in lines.items() if not k[0]}):
        for (x,y), (u,v) in combinations(set(active.values()), 2):
            if y-x == v-u:
                continue
            p = (u-x)/(y-x-v+u)
            if 0 < p < 1 and (1-p)*x+p*y == max((1-p)*l+p*r for l,r in active.values()):
                knots.add(p)
    ordered = sorted(knots)
    sections = []
    for lo, hi in zip(ordered, ordered[1:]):
        p = (lo+hi)/2
        scores = {key: (1-p)*x+p*y for key, (x,y) in lines.items()}
        result = effects(a, b, h, p, copy, burn)
        winners = [k for k, v in scores.items() if v == max(scores.values())]
        blind = [k for k,v in scores.items() if not k[0] and v == max(
            x for s, x in scores.items() if not s[0])]
        if scores[winners[0]] != result["tested"][0] or scores[blind[0]] != result["fixed"][0]:
            raise ArithmeticError("support")
        sections.append(dict(lo=lo, hi=hi, winners=winners, blind=blind,
                             midpoint=result, endpoints=lines[winners[0]]))
    return dict(sections=sections,
                ties={x: effects(a, b, h, x, copy, burn) for x in ordered})


@lru_cache(None)
def endpoint():
    """Pass the actual parity signal and a fair replacement through the common sign."""
    a,d,r,u = worlds()["a0"]
    means = []
    for parameters in ((a,d,r/2,u), (a/4,d,r,u)):
        x, y = observation(parameters, FOUR, "D", preset=True)
        means.append((x-y)/(x+y))
    return match(joint(BLANK, means, 1)), match(joint((F(0), F(0)), means, 1))


def operation(a, b, h, p, node):
    """Forward through all leaves, including a bad-link contact delivering a fresh sign."""
    aligned, lost = endpoint()
    def leaf(n, rule, good, bad):
        if not isinstance(rule, str):
            miss = leaf(n+1, rule[0], F(0), bad/2)
            hit = leaf(n+1, rule[1], good, bad/2)
            return tuple(x+y for x, y in zip(miss, hit))
        x, y, s = terminal(a, b, h, n, True, True)[rule]
        chance = good*y+bad*x
        mass = good+bad
        return chance*aligned+(mass-chance)*lost, mass*lost, mass*s
    return leaf(0, node, p, 1-p)
