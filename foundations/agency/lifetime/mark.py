"""Optimize the physical code by choosing decoders first, then local debits."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import product

from .cell import branch, COMMANDS, D, WAIT

# One tuple (report,flip,movement,command) for every possible diagnostic record.
SKIP = ((-1,0,0,WAIT),)
RULES = [((-1,0,0,c),) for c in COMMANDS] + [
    tuple((r,f[r],y,c[2*r+y]) for r,y in product(range(2),repeat=2))
    for f in product(range(2),repeat=2) for c in product(COMMANDS,repeat=4)]
FIRST = tuple((r,1,y,1-r if y else WAIT) for r,y in product(range(2),repeat=2))
FINAL = tuple((r,1,y,1^r^y) for r,y in product(range(2),repeat=2))


@lru_cache(None)
def history(rule):
    return tuple((e,m,y,(x,z)) for r,f,y,c in rule
                 for e,m,x,z in branch(3,8,4,14,r,f,y,c))


@lru_cache(None)
def vector(e,m,rule):
    rows = [v for op in rule for v in branch(3,e,m,14,*op)]
    return sum(v[2] for v in rows), sum(v[3] for v in rows)


@lru_cache(None)
def decoders(e,m):
    points = {vector(e,m,r) for r in RULES}
    best = -1
    out = []
    for x,z in sorted(points,reverse=True):
        if z > best:
            out.append((x,z))
            best = z
    return out


def drift(pair,s):
    x,z = pair
    delta = (z-x)*s.numerator
    return x*s.denominator+delta,z*s.denominator-delta


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]


def frozen(rate,s):
    out = dict(charged=F(0), marked=F(0), protected=F(0), bit=F(0))
    for e,m,hit,pair in history(FIRST):
        mark = int(not hit and e == 6 and m <= 2)
        out["charged"] += F(mark*sum(pair),2*D)
        for key in ("marked","protected","bit"):
            charge = 0 if key=="bit" else mark
            for restore,p in ((0,1-rate),(1,rate)):
                read = e-charge*(1-restore)
                use = (read == 6 and m <= 2) or (read == 4 and m >= 4)
                if key != "marked":
                    use &= bool(hit)
                score = dot(drift(pair,s),vector(read,m,FINAL if use else SKIP))
                out[key] += p*F(score,2*D*D*s.denominator)
    return out


def optimize(rate,s):
    """All allowed policies. Tie break for the debit policy is least writing."""
    d = rate.denominator
    a = rate.numerator
    high = dict(full=0, bit=0, reserves=0)
    candidate = (0,0)
    for rule in RULES:
        pools = defaultdict(list)
        for e,m,hit,pair in history(rule):
            pools[e,m].append((hit,drift(pair,s)))
        totals = dict.fromkeys(high,0)
        coded = bill = 0
        for (e,m),data in pools.items():
            options = decoders(e,m)
            score = [[dot(w,v) for _,w in data] for v in options]
            plain = max(map(sum,score))
            totals["full"] += sum(max(col) for col in zip(*score))
            totals["reserves"] += plain
            totals["bit"] += sum(max(sum(n for n,(h,_) in zip(row,data) if h==y)
                                     for row in score) for y in (0,1))
            if e != 6 or m > 2:
                coded += plain*d
                continue
            # E=5 never occurs naturally at these m. Decode each E separately.
            best = (plain*d,0)
            for original,v in product(score,decoders(5,m)):
                value = expense = 0
                for before,(_,w) in zip(original,data):
                    after = a*before+(d-a)*dot(w,v)
                    value += max(before*d,after)
                    if after > before*d:
                        expense += sum(w)
                best = max(best,(value,-expense))
            coded += best[0]
            bill += best[1]
        candidate = max(candidate,(coded,bill))
        for key,val in totals.items():
            high[key] = max(high[key],val)
    denom = 2*D*D*s.denominator
    return dict(**{k:F(x,denom) for k,x in high.items()},
                debit=F(candidate[0],denom*d), expense=F(-candidate[1],2*D*s.denominator))
