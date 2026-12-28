"""An installed two-step rule. Only the scorer indexes hidden orientation."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from .channel import UNIT, WAIT, physical, EVENT, CORRECT


def bounds(w):
    f = max(0,1-14*w)
    hit = F(208,224+7*f)
    merged = F(220+f,236+16*f)
    return min(hit,merged),min(F(13,14),merged)


def advantage(w,p,keep):
    if not F(1,2)<=p<=F(13,14):
        raise ValueError("outside the immediate loss region")
    f = 1-14*w
    hit = 7*p*f
    miss = 8*p*f-(1-p)*(12+f)
    later = max(0,hit)+max(0,miss) if keep else max(0,hit+miss)
    return F(49,16384)*max(0,16*(14*p-13)+later)


@lru_cache(None)
def tape(d):
    """Two private four-bit tickets fixed in advance. Compare on the accessible alphabet."""
    cells = defaultdict(lambda:[0,0])
    for digit,word in product(range(16),repeat=2):
        y = int(digit>=2)
        error = d^int(digit==1)
        relative = word&1
        movement = relative*int(word<14)
        cells[y,WAIT][0] += word<14
        for a in (0,1):
            cells[y,a][movement] += (a^error^relative^movement)==0
    return {k:tuple(v) for k,v in cells.items()}


def experiment(p,w,slip=F(0),sense=0,prepared=False):
    """One memory cell, written only on an attempt. Replay matches each live gate."""
    kernel = tape if prepared else lambda d:physical(3,d,5+d,1-d,d)
    live = defaultdict(F)
    for d,y,t,flip in product((0,1),repeat=4):
        row = kernel(d)[y,sense if y else WAIT]
        mass = (1-p if d else p)*(w if t else 1-w)*(slip if flip else 1-slip)
        for j,count in enumerate(row):
            live[y,(j^flip)*y,d^t] += mass*count/UNIT
    def final(mark,d):
        if not mark:
            return F(7,8)
        return F(sum(kernel(d)[0,WAIT])+sum(kernel(d)[1,sense]),UNIT)
    def score(data):
        return sum(mass*final(mark,d) for (_,mark,d),mass in data.items())
    matched = {}
    for y in (0,1):
        block = sum(live[y,u,k] for u,k in product((0,1),repeat=2))
        for m,d in product((0,1),repeat=2):
            by_mark = live[y,m,0]+live[y,m,1]
            by_sign = live[y,0,d]+live[y,1,d]
            matched[y,m,d] = by_mark*by_sign/block
    launched = sum(n for (_,m,_),n in live.items() if m)
    return dict(live=sum(live.values()),score=score(live),replay=score(matched),
                birth=score(live)*EVENT*CORRECT,launch=launched,fuel=3*(1+launched))
