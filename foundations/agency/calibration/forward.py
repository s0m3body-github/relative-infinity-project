"""Operate the transition table on the previous actuator, or on independent preset tickets."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

from ..reliance.channel import physical, UNIT
from ..reliance.edge import tape
from .policy import DEN, WAIT, ACT, TEST


@lru_cache(None)
def contacts(kind,sense,keep,mode,preset=False):
    """Assemble local observations and live counts independently of the Bellman rows."""
    columns = []
    for d in (0,1):
        port = tape(d) if preset else physical(3,d,5+d,1-d,d)
        passive = sum(physical(0,d,5+d)[0,-1])
        if kind==WAIT:
            rows = {"-":passive}
        else:
            miss,hit = port[1,sense]
            closed = sum(port[0,-1])
            if kind==ACT:
                rows = {"C":closed}
                rows.update({"M":miss,"J":hit} if keep else {"L":miss+hit})
            else:
                shut = closed*UNIT/passive
                death = UNIT-shut-miss-hit
                messages = {"full":"MJD","life":"LLD","hit":"NJN","mute":"NNN"}[mode]
                rows = defaultdict(int,C=shut)
                for label,n in zip(messages,(miss,hit,death)):
                    rows[label] += n
                rows = {s:n*passive/UNIT for s,n in rows.items()}
        columns.append(rows)
    def tickets(x):
        n = F(x)*DEN/UNIT
        if n.denominator!=1:
            raise ArithmeticError("rounding")
        return int(n)
    return tuple((s,(tickets(x),tickets(y),tickets((x+y)*F(1,2))))
                 for s,x in columns[0].items() for y in [columns[1][s]])


def operate(levels,keep,mode="full",preset=False,flip=False):
    vectors = []
    for source in range(3):
        live = {0:1}
        fuel = used = F(0)
        for t,level in enumerate(levels):
            out = defaultdict(int)
            for cell,n in live.items():
                action,sense,write = level[cell]
                fuel += F(3*n*(action!=WAIT),DEN**t)
                used += F(n*(action==TEST),DEN**t)
                for label,weights in contacts(action,sense^flip,keep,mode,preset):
                    out[write[label]] += n*weights[source]
            live = out
        vectors.append((F(sum(live.values()),DEN**len(levels)),fuel,used))
    return dict(zip(("score","fuel","used"),zip(*vectors)))
