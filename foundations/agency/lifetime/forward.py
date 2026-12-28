"""Independently propagate all births. Only the scorer can condition on true K and q."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from .cell import D, WAIT


@lru_cache(None)
def visible(p,e,m,k,q,op):
    """Enumerate a concrete apparatus with a fixed hidden line convention."""
    r,flip,y,c = op
    out = Counter()
    for switch,report,open_gate,coin in product((0,1),repeat=4):
        if r>=0:
            lines = [report, report ^ flip]
            if report!=r or y!=lines[switch]*open_gate:
                continue
        energy = e-int(r>=0)-int(c!=WAIT)
        if energy<=0:
            continue
        bins = [energy,m]
        direction = coin if c==WAIT else (c+switch+k)%2
        bins[direction] = min(8,bins[direction]+p)
        for drain,age in product((0,1),repeat=2):
            end = (bins[0]-2-2*drain,bins[1]-2-age)
            weight = (q if open_gate else 16-q)*(1 if drain else 3)*(3 if age else 1)
            if min(end)>0 and weight:
                out[end] += weight
    return dict(out)


def limit(posterior,levels):
    """Quantize a 14-ticket posterior. Certainty is stored separately from finite odds."""
    if not levels:
        return posterior
    x,z = posterior
    if levels==1 or x==z:
        return (1,1)
    if levels==3:
        return (8,1) if x>z else (1,8)
    if not x*z:
        return posterior
    # Saturation at birth can make both pulse types yield the same pair.
    # Compare squared ratios to geometric midpoints without logarithms.
    high,low = max(x,z),min(x,z)
    rung = 1
    for _ in range((levels-3)//2):
        if high*high < 8*(low*rung)**2:
            break
        rung *= 8
    return (rung,1) if x>z else (1,rung)


def play(cell,start,h,q,*,force=None,known=False,renew=False,levels=0,
         bill=False,reverse=False,forget_first=False):
    """Forward counts on the hidden states. No exposure of k or q to a decision."""
    initial = (1,1)*len(cell.gates)
    active = Counter()
    for k in (0,1):
        p = (1-k,k) if known else initial
        active[(*start,k,p)] += 1
    total = 2
    survival,states,initial_choice = [],[],[]
    for left in range(h,0,-1):
        after = Counter()
        states.append(len({p for *_,p in active}))
        for (e,m,k,p),weight in active.items():
            (skip,buy),free,paid = cell.decide(e,m,left,p)
            test = (buy>skip) if left!=h or force is None else force
            if left==h:
                initial_choice.append(int(test))
            for op in paid if test else free:
                for (u,v),freq in visible(cell.pulse,e,m,k,q,op).items():
                    if left==1:
                        after[(u,v,k,p)] += weight*freq
                        continue
                    if cell.fresh or (forget_first and left==h) or levels==1:
                        nxt = initial
                    else:
                        nxt = limit(cell.posterior(e,m,p,op,u,v),levels)
                    if reverse and left==h:
                        nxt = nxt[::-1]
                    x = u - int(bill and nxt!=initial)
                    if x>0:
                        for who in ((0,1) if renew else (k,)):
                            after[x,v,who,nxt] += weight*freq
        active = after
        total *= D*(2 if renew and left>1 else 1)
        survival.append(F(sum(active.values()),total))
    return dict(first=initial_choice,live=list(map(str,survival)),end=str(survival[-1]),
                mean=str(sum(survival)),beliefs=states)
