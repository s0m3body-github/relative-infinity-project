"""One hidden change between pilot observations and transfer. All scores are contrasts."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from .custody import SLOTS
from .ties import band, terminal


def optimum(a, b, h, p, copy, burn, persistence, slots=SLOTS):
    """Support point of the (reset, persistent) payoff polygon, on pre-switch histories."""
    limit = min(slots, a[0]-int(not burn))

    def credit(row):
        return row[0]*(1-persistence)+row[1]*persistence

    @lru_cache(None)
    def visit(n, good, bad):
        mass = good+bad
        choices = [(mass*(x+p*(y-x)), good*y+bad*x, name)
                   for name, (x, y, _) in terminal(a, b, h, n, copy, burn).items()]
        if n < limit and mass:
            miss = visit(n+1, F(0), bad/2)
            hit = visit(n+1, good, bad/2)
            choices.append((miss[0]+hit[0], miss[1]+hit[1], (miss[2], hit[2])))
        return max(choices, key=credit)
    return visit(0, p, 1-p)


def tickets(a, b, h, p, copy, burn, tree, late=False):
    """Independent forward test of a frozen tree at both endpoints, with identical pilots."""
    masses = {}
    for inputs in product((0, 1), repeat=1 if late else SLOTS):
        node = tree
        n = 0
        while not isinstance(node, str):
            node = node[inputs[n]]
            n += 1
        key = n, node
        # A bad line supplies a fair tape. The good line supplies the all-match tape.
        good, bad = masses.get(key, (F(0), F(0)))
        masses[key] = good+p*all(inputs), bad+(1-p)/2**len(inputs)
    reset = persistent = alive = F(0)
    for (n, route), (good, bad) in masses.items():
        x, y, s = terminal(a, b, h, n, copy, burn)[route]
        alive += (good+bad)*s
        persistent += good*y+bad*x
        reset += good*y+bad*x if late else (good+bad)*(p*y+(1-p)*x)
    return reset, persistent, alive


def cutoff(args, baseline, row):
    """First strict advantage is immediately above the final supporting intersection."""
    if row[1] == baseline:
        return None
    last = F(1)
    while True:
        x, y, _ = row
        at = (baseline-x)/(y-x)
        if not 0 <= at < last:
            raise ArithmeticError("non-decreasing intersections")
        row = optimum(*args, at)
        if row[0]*(1-at)+row[1]*at == baseline:
            return at
        last = at


def experiment(a, b, h, p, copy, burn):
    args = a, b, h, p, copy, burn
    skip, intact, late = (band(*args, slots) for slots in (0, SLOTS, 1))
    row = optimum(*args, F(1))
    frozen = tickets(*args, row[2])
    if (frozen[:2] != row[:2] or row[1] != intact[0]
            or not intact[1] <= frozen[2] <= intact[2]):
        raise ArithmeticError("persistent")
    if optimum(*args, F(0))[0] != skip[0] or row[0] > skip[0]:
        raise ArithmeticError("reset")
    # At full reset even a free choice among all past expenditures cannot improve the late test.
    for n in range(1, min(SLOTS-1, a[0]-int(not burn))+1):
        if band((a[0]-n, a[1]), b, h, p, copy, burn, 1)[0] > late[0]:
            raise ArithmeticError("early spending")
    moved = optimum(*args, F(1), 1)[2]
    deployed = tickets(*args, moved, late=True)
    if deployed[:2] != (late[0], late[0]) or not late[1] <= deployed[2] <= late[2]:
        raise ArithmeticError("deployed")
    root = cutoff(args, skip[0], row)
    return dict(skip=skip, intact=intact, cut=root, tree=row[2], frozen=frozen,
                late=late, moved=moved, deployed=deployed)
