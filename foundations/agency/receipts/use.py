"""One physical receipt, one later opportunity to change the carrier's policy."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations

from ..preservation.ties import terminal
from ..preservation.custody import live
from ..preservation.switch import experiment
from .contacts import H, SIGNS, remote

FULL = (8, 8)
BASE = list(product((1, 3, 5), (F(1, 8), H), (False, True), (False, True)))
SETTINGS = [(*k, F(i, 8)) for k in BASE for i in range(9)]
PARTS = [str(x)+str(y) for x, y in product(range(1, 9), repeat=2)]


def original():
    """Recompute the preceding four-slot controls without using the new controller."""
    for p, copy, cut, tree in ((H, True, F(7969, 13345), ("keep", "copy")),
                               (F(1, 8), True, F(73431, 93415), ("keep", "copy")),
                               (H, False, F(35, 314), ("keep", ("keep", "send")))):
        row = experiment((5, 4), FULL, 3, p, copy, False)
        if (row["cut"], row["tree"]) != (cut, tree):
            return False
    return True


@lru_cache(None)
def menu(a, h, p, copy, trusted):
    """Return scores at reset and permanence, survival, test flag and circuit."""
    out = [(x+p*(y-x), x+p*(y-x), s, 0, rule)
           for rule, (x, y, s) in terminal(a, FULL, h, 0, copy, False).items()]
    if a[0] == 1:
        return out
    paths = terminal(a, FULL, h, 1, copy, False)
    r = F(1) if trusted else p
    for pair in product(paths, repeat=2):
        reset = persist = survival = F(0)
        for z, rule in zip(SIGNS, pair):
            x, y, s = paths[rule]
            mass = (1+z*r*p)/2
            reset += mass*(x+p*(y-x))
            persist += mass*x+p*(1+z*r)*(y-x)/2
            survival += mass*s
        out.append((reset, persist, survival, 1, pair))
    return out


def select(rows, low, high):
    # For exact score ties prefer skipping. No survival reward.
    return max(rows, key=lambda row: low*row[0]+high*row[1])


@lru_cache(None)
def pilot(p, trusted, persist):
    """A second calculation from a private tape of types and replacement signs."""
    inputs = defaultdict(F)
    for old, fresh in product((False, True), repeat=2):
        mass = (p if old else 1-p)*(p if fresh else 1-p)
        deployed = old if persist else fresh
        for forward, echoed in product(SIGNS, repeat=2):
            flag = (1 if old else forward)*(1 if trusted else echoed)
            inputs[flag, deployed] += mass*(1+p*echoed)/4
    return inputs


@lru_cache(None)
def replay(a, h, p, trusted, rule):
    check = not isinstance(rule, str)
    values = []
    for env in (0, 1):
        credit = survivor = F(0)
        for (z, good), mass in pilot(p, trusted, env).items():
            route = rule[int(z > 0)] if check else rule
            keep, send = route in ("keep", "copy"), route in ("send", "copy")
            energy = a[0]-check-keep-2*send
            if energy < 1:
                raise ArithmeticError("unfunded")
            x, y = live(energy, a[1], h), live(8-send, 8, h)
            survivor += mass*x
            credit += mass*(x*keep+(1-x*keep)*y*send*good)
        values.append((credit, survivor))
    if values[0][1] != values[1][1]:
        raise ArithmeticError("pilot marginal")
    return values[0][0], values[1][0], values[0][1]


@lru_cache(None)
def training(p):
    # One fresh return from the station. No type can be read by the observer.
    return [(v, remote(p, F(0), H)[v], remote(p, F(1), H)[v]) for v in SIGNS]


@lru_cache(None)
def task(a, h, p, copy, trusted, w):
    rows = menu(a, h, p, copy, trusted)
    default = select(rows, 1-w, w)
    prior = ((1-w)*default[0]+w*default[1], default[2], default[3])
    known = (1-w)*max(z[0] for z in rows)+w*max(z[1] for z in rows)
    score = live_a = checks = redraw = F(0)
    choices = []
    for _, low, high in training(p):
        u, v = (1-w)*low, w*high
        decision = select(rows, u, v)
        x, y, s = replay(a, h, p, trusted, decision[4])
        if (x, y, s) != decision[:3]:
            raise ArithmeticError("ticket replay")
        choices.append(decision[4])
        score += u*x+v*y
        live_a += (u+v)*s
        checks += (u+v)*decision[3]
        redraw += (u+v)*((1-w)*x+w*y)
    if not redraw <= prior[0] <= score <= known:
        raise ArithmeticError("information order")
    return dict(prior=prior, learn=(score, live_a, checks), known=known, redraw=redraw,
                default=default[4], choices=choices)


def crossings(a, h, p, copy, trusted):
    lines = set(z[:2] for z in menu(a, h, p, copy, trusted))
    vertices = {F(0), F(1)}
    for (x,y), (u,v) in combinations(lines, 2):
        if y-x == v-u:
            continue
        w = (u-x)/(y-x-v+u)
        if 0 < w < 1 and x*(1-w)+w*y == max(i*(1-w)+j*w for i,j in lines):
            vertices.add(w)
    return sorted(vertices)
