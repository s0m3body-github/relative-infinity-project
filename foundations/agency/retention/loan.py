"""Compile six-state observers. The design optimizer never runs in the executing controller."""
from fractions import Fraction as F
from functools import lru_cache

from ..continuity.inherit import CODES, incoming
from ..lifetime.mark import RULES
from ..lifetime.cell import D, branch

BITS = (0,1)


def pack(code):
    return tuple(2*c+code[:i].count(c) for i,c in enumerate(code))


ENCODERS = [pack(c) for c in CODES if max(c)<3 and max(c.count(v) for v in c)<=2]
RESERVED = [tuple(2*x for x in c) for c in CODES if max(c)<3]


def matchings(states):
    if not states:
        yield ()
    else:
        for i,b in enumerate(states[1:],1):
            for rest in matchings(states[1:i]+states[i+1:]):
                yield ((states[0],b),)+rest


PAIRS = list(matchings(tuple(range(6))))
SWAP = ((0,1),(2,3),(4,5))


@lru_cache(None)
def totals(e,m):
    out = []
    for rule in RULES:
        left = right = 0
        for op in rule:
            for _,_,x,y in branch(6,e,m,14,*op):
                left += x
                right += y
        out.append((left,right))
    return tuple(out)


@lru_cache(None)
def catalog(e):
    # Keep upper hull vertices. A chord tie can be implemented at an endpoint.
    order = totals(e,5)
    if order!=totals(e,6):
        raise ValueError("maintenance must be included in the decision")
    keep = []
    for x,y in sorted(set(order)):
        if any(u>=x and v>=y and (u,v)!=(x,y) for u,v in set(order)):
            continue
        while len(keep)>1:
            (a,b,_),(c,d,_) = keep[-2:]
            if (d-b)*(x-c)>(y-d)*(c-a):
                break
            keep.pop()
        keep.append((x,y,order.index((x,y))))
    return keep


@lru_cache(None)
def probe(h):
    # Conditional on the original zero command and energy receipt, T initially equals K_B.
    n,d = h.numerator,h.denominator
    return tuple(tuple(7*(d+(n if k!=r else -n)) if l else
                       16*d-7*(d+(n if k!=r else -n)) for k in BITS)
                 for r in BITS for l in BITS)


def action(e,weights):
    i,j,x,y = weights
    goal,live,negative = max((x*a+y*b,i*a+j*b,-index) for a,b,index in catalog(e))
    return goal,live,-negative


def choose(weights,h,price):
    # Compare programs at an actual retained memory, pooling before maximizing.
    den = 32*h.denominator
    i,j,x,y = weights
    score,alive,rule = action(4,weights)
    free = ((score*den,0,alive*den),(rule,))
    if price=="none":
        return free
    paid = [action(3,(u*i,v*j,u*x,v*y)) for u,v in probe(h)]
    extra = ((sum(t[0] for t in paid),-(i+j)*den,sum(t[1] for t in paid)),
             tuple(t[2] for t in paid))
    return extra if price=="force" or extra[0]>free[0] else free


def cells(rows,a,encoding,p):
    bank = [[0]*4 for _ in range(6)]
    for record,w in enumerate(encoding):
        for slot,weight in ((w,p.denominator-p.numerator),(w^1,p.numerator)):
            for idx,n in enumerate(rows[a,record]):
                bank[slot][idx] += weight*n
    return bank


def read(bank,match,h,price):
    # The less common item in each pair leaves a one on the spent carrier.
    mass = [x+y for x,y,_,_ in bank]
    pairs = [tuple(sorted(pair,key=lambda j:-mass[j])) for pair in match]
    programs = [choose(tuple(map(sum,zip(bank[u],bank[v]))),h,price) for u,v in pairs]
    goal,expense,live = map(sum,zip(*(v for v,_ in programs)))
    return (goal,expense,live,-sum(mass[v] for u,v in pairs)),pairs,[ids for _,ids in programs]


def permutation(policy):
    table = [None]*12
    for a,decoder in enumerate(policy["maps"]):
        for c,pair in enumerate(decoder):
            for g,w in enumerate(pair):
                table[2*w+a] = 4*c+2*a+g
    return table


def optimize(z,p=F(0),h=F(0),kind="borrow",price="none",fixed=None):
    if price not in ("none","force","optional"):
        raise ValueError(price)
    codes = {"reserve":RESERVED, "overwrite":ENCODERS, "borrow":ENCODERS,
             "empty":[(0,0,0,0)]}[kind]
    if fixed is not None:
        codes = [fixed]
    matches = PAIRS if kind=="borrow" else [SWAP]
    rows = incoming(z)
    total = sum(sum(v[:2]) for v in rows.values())
    best = None
    for code in codes:
        pair = []
        for a in BITS:
            bank = cells(rows,a,code,p)
            pair.append(max((read(bank,m,h,price) for m in matches),key=lambda t:t[0]))
        scores = tuple(map(sum,zip(*(q[0] for q in pair))))
        if best is None or scores>best[0]:
            best = scores,code,pair
    (goal,cost,alive,export),code,policy = best
    scale = total*p.denominator*32*h.denominator
    event = F(total,2*D*D*z.denominator)
    out = dict(event=event,score=F(goal,16*scale*D),alive=F(alive,scale*D),
               paid=F(-cost,scale),export=F(-export,total*p.denominator),code=code,
               maps=[q[1] for q in policy],rules=[q[2] for q in policy])
    out["births"] = event*out["score"]
    if sorted(permutation(out))!=list(range(12)):
        raise ValueError("receipt is not reversible")
    return out
