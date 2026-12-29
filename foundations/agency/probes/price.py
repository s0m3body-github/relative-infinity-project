"""Two paid questions. Move each permissible choice across the first-receipt cut."""
from fractions import Fraction as F
from functools import lru_cache

from ..odds.finance import SCALE, outcomes, terminal, mix, scale, sum_front
from .station import BASE, LOCK, SELECT
from .questions import ask, union

LEVELS = (4,8,9,10,12,14,15,16)
DEN = SCALE*(32*BASE)**2


def payments(a,labels,fee):
    return "-"+labels if a[0]>fee else "-"


@lru_cache(None)
def last(z,key,fee,copy,trust,b):
    # Choose the terminal rule after both the final reserve and receipt arrive.
    prior = sum_front(scale(terminal(v,copy,trust),r,r)
                      for v,r in outcomes(z,fee*int(key!="-")))
    return ask(b,key,prior)


@lru_cache(None)
def at_cut(z,first,fee,copy,trust,b,labels):
    plans = [last(z,j,fee,copy,trust,b) for j in payments(z,labels,fee)]
    def see(curve):
        return ask(b,first,curve)
    full = see(union(plans))
    if first=="-" or len(plans)==1:
        return (full,)*4
    pooled = union(see(x) for x in plans)
    # Decide a sensor before the first receipt, then optionally skip using it.
    timing = union(see(union((plans[0],x))) for x in plans[1:])
    # Commit to a second payment without the receipt. Only its polarity/gate can react.
    routing = union((see(plans[0]),see(union(plans[1:]))))
    return full,pooled,timing,routing


def game(a,fee,copy,trust,b,labels):
    options = []
    for first in payments(a,labels,fee):
        branches = [(r,at_cut(z,first,fee,copy,trust,b,labels))
                    for z,r in outcomes(a,fee*int(first!="-"))]
        options.append([sum_front(scale(curves[i],r,r) for r,curves in branches)
                        for i in range(4)])
    return tuple(union(x) for x in zip(*options))


def compare(a,fee,copy,trust,b):
    def play(labels):
        return game(a,fee,copy,trust,b,labels)
    skip = play("")[0]
    oracle = skip[0][0],skip[-1][1]
    equal = play("E")
    locked = play(LOCK)
    fixed = [union(x) for x in zip(equal,locked)]
    groups = {"":play(SELECT),"lock_":locked,"fixed_":fixed}
    z = {}
    def record(name,row):
        gap,q,_,_,_ = mix(row,oracle)
        z[name] = F(gap,DEN)
        if name.endswith("free") or name.endswith("pool"):
            z[name+"_q"] = q
    record("skip",skip)
    record("equal",equal[0])
    record("reserve",equal[1])
    for prefix,group in groups.items():
        for label,row in zip(("free","pool","time","route"),group):
            record(prefix+label,row)
        low,pool,time,route = [z[prefix+k] for k in ("free","pool","time","route")]
        if not (0<=low<=min(time,route) and max(time,route)<=pool<=z["skip"]):
            raise ArithmeticError("cut")
    for label in ("free","pool"):
        if not z[label]<=z["fixed_"+label]<=min(z["lock_"+label],z["equal" if label=="free" else "reserve"]):
            raise ArithmeticError("selector")
    if b<=F(1,2) and (z["free"]!=z["equal"] or z["pool"]!=z["reserve"]):
        raise ArithmeticError("simulation")
    return z
