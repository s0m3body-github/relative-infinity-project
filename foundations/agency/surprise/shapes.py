"""Check first-boundary control reductions and a separate two-round enumeration."""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from math import gcd

from . import demand as d
from ..lifetime.cell import branch

TIMES = ((0,1),(1,3),(1,1),(5,1),(1,0))


def two(r,energy=3):
    """Integer policy enumeration with the original joint ticket kernel."""
    def answer(a,b):
        return r.denominator*(a+b)+r.numerator*abs(a-b)

    @lru_cache(None)
    def possibilities(e,m,op):
        return branch(6,e,m,14,*op)

    @lru_cache(None)
    def last(e,m,i,j):
        return max(sum(answer(i*a,j*b) for op in rule
                       for _,_,a,b in possibilities(e,m,op)) for rule in d.RULES)

    def follow(rows):
        value = 0
        for (x,y,_),(a,b) in rows.items():
            factor = gcd(a,b)
            value += answer(a,b)*d.D+factor*last(x,y,a//factor,b//factor)
        return value

    scores = [0,0,0]
    for rule in d.RULES:
        paid = int(len(rule)>1)
        for retain in (True,False) if paid else (True,):
            groups = {}
            for op in rule:
                for x,y,a,b in possibilities(energy,8,op):
                    pair = groups.setdefault((x,y,op if retain else None),[0,0])
                    pair[0] += a
                    pair[1] += b
            site = paid+int(not retain)
            scores[site] = max(scores[site],follow(groups))
    return [F(x,8*r.denominator*d.D**2) for x in scores]


def reduced(groups):
    # Pool records at the stipulated boundary, then group symmetric future values.
    out = Counter()
    for x,y,i,j in groups:
        g = gcd(i,j)
        out[x,y,min(i,j)//g,max(i,j)//g] += g
    return tuple(sorted((x,y,g*i,g*j) for (x,y,i,j),g in out.items()))


def challenge(q,h):
    law = d.Plans(q)

    def collect(rule,read):
        if read=="full":
            rows = [z for op in rule for z in law.transition(3,8,op)]
            return reduced(rows),0
        rows,bonus = law.close([rule],read if read=="bit" else "old")
        return reduced(rows),bonus if read=="later" else 0

    @lru_cache(None)
    def weighted(record,first,later):
        rows,bonus = record
        x0 = sum(x+y for _,_,x,y in rows)*d.D**(h-1)
        y0 = (sum(abs(x-y) for _,_,x,y in rows)+bonus)*d.D**(h-1)
        if not later:
            return ((first*x0,first*y0),)
        return tuple((later*x+(first-later)*x0,later*y+(first-later)*y0)
                     for x,y in unweighted(record))

    @lru_cache(None)
    def unweighted(record):
        return law.contribute(h,*record)

    def simple(use,store):
        return tuple((r,1,l,(r if store else r^l) if l in use else -1)
                     for r in (0,1) for l in (0,1))

    full,old,late = [set(collect(rule,read) for rule in d.RULES[3:])
                     for read in ("full","old","later")]
    bit = [collect(simple(l,True),"bit") for l in ((),(0,),(1,),(0,1))]
    three = [collect(simple(l,False),"old") for l in ((),(1,),(0,1))]
    flags,examples = [],[]
    for first,later in TIMES:
        def best(states):
            return d.choose(weighted(record,first,later) for record in states)
        if best(full)!=best(bit):
            flags.append(["bit",first,later])
        if best(old)!=best(late) or best(old)!=best(three):
            flags.append(["pool",first,later])
        if best(full)!=best([bit[-1]]):
            examples.append([first,later])
    return dict(flags=flags,q=q,h=h,times=TIMES,conditional=examples,
                records=[len(full),len(old),len(late)])
