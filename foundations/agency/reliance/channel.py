"""Round law in tickets and by separate propagation through the previous apparatus."""
from fractions import Fraction as F
from functools import lru_cache

from ..lifetime.cell import D
from ..lifetime.forward import visible
from ..lifetime.mark import RULES
from ..retrieval.flag import source
from ..retrieval.line import Route

EVENT = F(9,1024)
CORRECT = F(121,144)
UNIT = 256
# Each pair counts tickets for a correct and incorrect initial guess out of 16
# with positive orientation. Passive has no guess and only one action.
LETTERS = {0:((8,8),),2:((8,1),(7,0)),3:((1,1),(14,0))}
WAIT = -1


def actions(route):
    return (WAIT,0,1) if route else (WAIT,)


@lru_cache(None)
def counts(route,d):
    out = {}
    for y,pair in enumerate(LETTERS[route]):
        mass = sum(pair)
        out[y,WAIT] = (14*mass,0)
        if route:
            for a in (0,1):
                good = pair[d^a]
                out[y,a] = (8*good+(mass-good),7*good)
    return out


@lru_cache(None)
def terminal(guess,b,m,energy):
    if guess==WAIT:
        rule = RULES[0]
    else:
        rule = tuple((r,1,j,guess^r^j) for r in (0,1) for j in (0,1))
        if rule not in RULES:
            raise ValueError("outside terminal menu")
    events = [0,0]
    for op in rule:
        events[op[2] if guess!=WAIT else 0] += sum(visible(6,energy,m,b,14,op).values())
    return tuple(F(v,D) for v in events)


def physical(route,d,m=5,sign=0,b=0):
    """Count survival AND final movement, keeping the terminal actuation physical."""
    if not route:
        packets = {(b,0,0):F(1)}
    else:
        packets = source(Route(1,1,retention=F(1)),F(1-2*d),sign,b)
    out = {}
    for (actuator,r,letter),mass in packets.items():
        y = int(letter!=0) if route==3 else int(letter==2)
        for choice in actions(route):
            guess = WAIT if choice==WAIT else choice^r^int(letter==2)
            result = terminal(guess,actuator,m,3 if route else 4)
            slot = out.setdefault((y,choice),[F(0),F(0)])
            for j in (0,1):
                slot[j] += mass*result[j]*UNIT
    return {key:tuple(v) for key,v in out.items()}
