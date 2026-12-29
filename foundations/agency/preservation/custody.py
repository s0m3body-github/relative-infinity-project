"""Policy for a fleeting reference. Optimize its destination before the sign arrives."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..lifetime.planner import passive
from ..lifetime.cell import D, WAIT
from ..lifetime.forward import visible
from .reserves import BENEFIT, ADMIT, HALF

FEE = {"drop": 0, "keep": 1, "send": 2, "copy": 3}
SLOTS = 4


@lru_cache(None)
def live(e, m, h):
    if e <= 0 or m <= 0:
        return F(0)
    return passive(6, e, m, h)


@lru_cache(None)
def execute(e, m, h):
    """Propagate the independent pulse and shock tickets in forward time."""
    if e <= 0 or m <= 0:
        return F(0)
    current = {(e, m): 1}
    for _ in range(h):
        nxt = {}
        for (x, y), mass in current.items():
            for pair, n in visible(6, x, y, 0, 14, (-1, 0, 0, WAIT)).items():
                nxt[pair] = nxt.get(pair, 0)+mass*n
        current = nxt
    return F(sum(current.values()), D**h)


def alternatives(a, b, h, count, copy, transmit=2):
    """Yield a route, its transmitted contrast on a bad line and the reliable increment."""
    for name in FEE:
        if name == "copy" and not copy:
            continue
        send = name in ("copy", "send")
        keep = name in ("copy", "keep")
        cost = transmit*int(send)+int(keep)
        if count+cost > a[0] or (send and b[0] < 1):
            continue
        local = live(a[0]-count-cost, a[1], h) if keep else F(0)
        remote = live(b[0]-1, b[1], h) if send else F(0)
        yield name, local, (1-local)*remote


def choose(a, b, h, count, copy, reliable, bad, transmit=2):
    rows = [(x*(reliable+bad)+y*reliable, name)
            for name, x, y in alternatives(a, b, h, count, copy, transmit)]
    return max(rows, key=lambda row: row[0])


def solve(a, b, h, p, copy, transmit=2):
    """Evaluate every planned length. Once refuted, another test cannot improve a live body."""
    limit = min(SLOTS, a[0])
    fixed = []
    adaptive = []
    total_lost = F(0)
    failures = []
    for n in range(limit+1):
        mass = (1-p)/2**n
        best, action = choose(a, b, h, n, copy, p, mass, transmit)
        fail, on_fail = choose(a, b, h, n, copy, F(0), 1-p-mass, transmit)
        fixed.append(best+fail)
        node = action
        for past in reversed(failures):
            node = past, node
        adaptive.append((best+total_lost, node))
        if n < limit:
            value, miss = choose(a, b, h, n+1, copy, F(0), mass/2, transmit)
            failures.append(miss)
            total_lost += value
    return fixed, max(adaptive, key=lambda x: x[0])


def bellman(a, b, h, p, copy, transmit=2):
    """Independent exhaustive recursion. Permit another pilot even after a contradiction."""
    def value(good, bad, n):
        base, _ = choose(a, b, h, n, copy, good, bad, transmit)
        if n == min(SLOTS, a[0]) or not good+bad:
            return base
        return max(base, value(F(0), bad/2, n+1)+value(good, bad/2, n+1))
    return value(p, 1-p, 0)


def replay(a, b, h, p, tree, transmit=2, redraw=False):
    """Feed the local program pilot tickets. Both bodies face mortality even after handoff."""
    live_a = live_b = strength = tests = spent = F(0)
    routes = {k: F(0) for k in FEE}
    # A reliable trial matches. The broken link emits a new fair sample on each contact.
    if redraw:
        law = [(F(1), (1+p)/2, p)]
    else:
        law = [(p, F(1), F(1)), (1-p, HALF, F(0))]
    for prior, chance, quality in law:
        for inputs in product((0, 1), repeat=SLOTS):
            mass = prior * chance**sum(inputs) * (1-chance)**(SLOTS-sum(inputs))
            if not mass:
                continue
            node = tree
            n = 0
            while not isinstance(node, str):
                node = node[inputs[n]]
                n += 1
            keep, send = node in ("keep", "copy"), node in ("send", "copy")
            debit = n+transmit*send+keep
            if debit > a[0]:
                raise ArithmeticError("overspend")
            x = execute(a[0]-debit, a[1], h)
            y = execute(b[0]-send, b[1], h)
            # If no record arrives the endpoint tosses a fair coin. The original wins all ties.
            strength += mass*(x*keep+(1-x*keep)*y*send*quality)
            live_a += mass*x
            live_b += mass*y
            routes[node] += mass
            tests += mass*n
            spent += mass*(debit+send)
    if sum(routes.values()) != 1:
        raise ArithmeticError("population")
    return dict(strength=strength, tests=tests, spent=spent, live=live_a, other=live_b,
                routes=routes, score=HALF+BENEFIT*strength,
                all_births=HALF+ADMIT**2*BENEFIT*strength,
                erased=HALF, tree=tree)


def plan(a, b, h, p, copy, transmit=2):
    fixed, (value, node) = solve(a, b, h, p, copy, transmit)
    raw, blind = choose(a, b, h, 0, copy, p, 1-p, transmit)
    told = choose(a, b, h, 0, copy, p, F(0), transmit)[0]+choose(
        a, b, h, 0, copy, F(0), 1-p, transmit)[0]
    z = replay(a, b, h, p, node, transmit)
    frozen = replay(a, b, h, p, blind, transmit)
    redrawn = replay(a, b, h, p, node, transmit, True)
    if not told >= value >= max(fixed) >= fixed[0] == raw == frozen["strength"]:
        raise ArithmeticError("menu")
    if value != z["strength"] or value != bellman(a, b, h, p, copy, transmit):
        raise ArithmeticError("stopping")
    if redrawn["strength"] > raw:
        raise ArithmeticError("independent line")
    return dict(**z, told=told, skip=raw, blind=blind, original=frozen["live"],
                fixed=max(fixed), broken=redrawn["strength"])
