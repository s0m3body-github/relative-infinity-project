"""Recompute the use of one preceding sign by summing joint tape moments."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import product

from ..drift.latch import live
from .channel import PAIR, R, printed
from .body import forward

HEADS = (-1,0,1)


@lru_cache(None)
def possibilities(laws,marks):
    # Final output mark times actuator sign, summed separately for each alternative.
    obs = [i for i,t in enumerate(marks) if t]
    x = tuple(marks[i] for i in obs)
    a,b = (sum(printed(v,obs+[3],x+(k,)) for v in laws)/len(laws) for k in (-1,1))
    return a+b,b-a


@lru_cache(None)
def split(z,laws=PAIR):
    w,o = live(z,"-"),live(z,"O")

    def decide(p,q):
        return (1 if q>=0 else -1) if o*(p+R*abs(q))>w*p else 0

    def apply(p,q,a):
        return o*(p+R*a*q)/2 if a else w*p/2

    outcomes = defaultdict(F)
    masks = {s:F(0) for s in ("00","01","10","11")}
    for x,y in product(HEADS,repeat=2):
        prob = (R if x else 1-R)*(R if y else 1-R)
        p,q = possibilities(laws,(0,x,y))
        fallback = decide(p,q)
        base = apply(p,q,fallback)
        for key in ("intact","donor","invert","backup","unread"):
            outcomes[key] += prob*(1-R)*base
        acts = {s:decide(*possibilities(laws,(s,x,y))) for s in (-1,1)}
        for s in acts:
            p,q = possibilities(laws,(s,x,y))
            aligned = apply(p,q,acts[s])
            opposite = apply(p,q,acts[-s])
            lost = apply(p,q,fallback)
            mass = prob*R
            outcomes["intact"] += mass*aligned
            outcomes["invert"] += mass*opposite
            outcomes["donor"] += mass*(aligned+opposite)/2
            outcomes["unread"] += mass*lost
            outcomes["backup"] += mass*(lost if x or y else aligned)
            masks[str(abs(x))+str(abs(y))] += mass*(aligned-lost)
    if sum(masks.values())!=outcomes["intact"]-outcomes["unread"] or min(masks.values())<0:
        raise ArithmeticError("mask discrepancy")
    return dict(outcomes,masks=masks)


def check(z,laws):
    free,_ = forward(z,"-II",1)
    paid,_ = forward(z,"III",1)
    scores = {key:F(0) for key in ("intact","donor","invert","backup","unread")}
    masks = {s:F(0) for s in ("00","01","10","11")}
    for cell,p in paid.items():
        row = split(cell,laws)
        for k in scores:
            scores[k] += p*row[k]
        for k in masks:
            masks[k] += p*row["masks"][k]
    scores["wait"] = sum((p*split(cell,laws)["unread"] for cell,p in free.items()),F(0))
    return dict(scores,masks=masks,same=paid==free)
