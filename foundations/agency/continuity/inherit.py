"""Keep a local memory, replace it, or replay a conditional duplicate of the same law."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..lifetime.forward import visible
from ..lifetime.cell import D
from .frontier import programs, at, BASE, MODES


def partitions(seq=(0,)):
    if len(seq)==4:
        yield seq
        return
    for i in range(max(seq)+2):
        yield from partitions(seq+(i,))


CODES = list(partitions())


@lru_cache(None)
def first(k, r, l):
    # Both maintenance outcomes allow exactly the same final program cloud.
    returns = visible(6,5,8,k,14,(r,1,l,0))
    return sum(t for (e,m),t in returns.items() if e==4 and m in (5,6))


def incoming(z):
    rows = {}
    for answer,r,l in product(range(2),repeat=3):
        live,good = [0,0],[0,0]
        for k,b in product(range(2),repeat=2):
            weight = z.numerator if k!=b else z.denominator-z.numerator
            tickets = weight*first(k,answer,0)*first(b,r,l)
            live[b] += tickets
            good[b] += tickets*(15 if k==answer else 1)
        rows[answer,2*r+l] = live+good
    return rows


def replay(rows):
    # Preserve the receiver's history law conditional on the donor bit.
    # Decouple it from both wirings and from actual task correctness.
    result = {}
    for a in range(2):
        pool = [sum(x) for x in zip(*(rows[a,u] for u in range(4)))]
        for u in range(4):
            w = F(sum(rows[a,u][:2]),sum(pool[:2]))
            result[a,u] = [w*v for v in pool]
    return result


@lru_cache(None)
def actions():
    if programs(5)!=programs(6):
        raise ArithmeticError("different continuation at the two maintenance readings")
    return {(int(a*D),int(b*D)) for a,b in programs(5)}


def outcome(rows,code,total):
    # A code is fixed before the latch arrives. A later rule sees only latch and label.
    goals = alive = 0
    for a,label in product(range(2),set(code)):
        i,j,x,y = [sum(w) for w in zip(*(rows[a,u] for u,t in enumerate(code) if t==label))]
        task,life = max((x*v+y*w,i*v+j*w) for v,w in actions())
        goals += task
        alive += life
    return F(goals,16*total*D), F(alive,total*D)


def compare(z):
    rows = incoming(z)
    total = sum(i+j for i,j,_,_ in rows.values())
    event = F(total,2*D*D*z.denominator)
    best = [max((*outcome(rows,c,total),c) for c in CODES if max(c)==k) for k in range(4)]
    scores = [p for p,_,_ in best]
    erased = outcome(replay(rows), (0,1,2,3),total)[0]
    estimate = outcome(rows,(0,1,1,0),total)[0]
    baseline = max(at(BASE,min(z,1-z),mode)[1] for mode in MODES)
    flags = []
    if event!=F(9,1024) or baseline!=scores[0] or erased!=baseline:
        flags.append("conditioning")
    if scores!=sorted(scores) or estimate>scores[1]:
        flags.append("refinement")
    if z==F(1,2) and (len(set(scores))<4 or estimate<=scores[0]):
        flags.append("independent")
    return dict(flags=flags,z=z,event=event,scores=scores,births=[s*event for s in scores],
                best=best,estimate=estimate,replay=erased)
