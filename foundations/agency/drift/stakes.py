"""Optimal terminal fallback value as a piecewise linear function on [1/2,1]."""
from fractions import Fraction as F
from functools import lru_cache

from .design import start,routes
from .channel import D,margin

HALF = F(1,2)
TARGET = F(7,8)


def line(curve,t):
    return curve[max(x for x in curve if x<=t)]


def value(curve,t):
    u,v = line(curve,t)
    return u+v*t


def insert(out,t,row):
    if not out or out[next(reversed(out))]!=row:
        out[t] = row


def add(pieces):
    out = {}
    for t in sorted(set().union(*(curve.keys() for scale,curve in pieces))):
        pair = [0,0]
        for scale,curve in pieces:
            u,v = line(curve,t)
            pair[0] += scale*u
            pair[1] += scale*v
        insert(out,t,tuple(pair))
    return out


def upper(f,g):
    xs = sorted(set(f)|set(g)|{F(1)})
    out = {}
    for u,v in zip(xs,xs[1:]):
        p,q = line(f,u),line(g,u)
        row = max((p,q),key=lambda a:(a[0]+u*a[1],a[1]))
        insert(out,u,row)
        if p[1]!=q[1]:
            cross = F(q[0]-p[0],p[1]-q[1])
            if u<cross<v:
                insert(out,cross,max((p,q),key=lambda a:a[1]))
    return out


def opposite(first,second,sign):
    if sign==0:
        return []
    xs = sorted(set(first)|set(second)|set(upper(first,second))|{F(1)})
    ranges = []
    def diff(t):
        return sign*(value(first,t)-value(second,t))
    for u,v in zip(xs,xs[1:]):
        if diff((u+v)/2)<0:
            if ranges and ranges[-1][1]==u and diff(u)<0:
                ranges[-1][1] = v
            else:
                ranges.append([u,v])
    return ranges


def solve(law,h):
    advance = routes(law)

    @lru_cache(None)
    def visit(t,b):
        if not t:
            (w,_), = b
            n = sum(w)
            hit = (n+abs(margin(w)))//2
            safe = upper({HALF:(hit,0)},{HALF:(0,n)})
            return safe,add([(1,safe),(1,{HALF:(hit,0)})])
        i,o = forced(t,b,"I"),forced(t,b,"O")
        return tuple(upper(x,y) for x,y in zip(i,o))

    def forced(t,b,act):
        rows = [(f,visit(t-1,new)) for new,f in advance(b,act,"signed")]
        return tuple(add([(f,row[i]) for f,row in rows]) for i in range(2))

    initial = start(h)
    den = sum(initial[0][0])*D**4
    i,o = (forced(4,initial,a)[0] for a in "IO")
    safe,joint = visit(4,initial)
    hit = value(safe,HALF)
    loss = add([(1,safe),(1,{HALF:(hit,0)}),(-1,joint)])
    xs = sorted(set(loss)|{F(1)})
    if min(value(loss,x) for x in xs)<0 or value(loss,1) or value(loss,HALF):
        raise ArithmeticError("order")
    def delta(t):
        return (value(i,t)-value(o,t))/den
    first,second = delta(HALF),delta(TARGET)
    target = dict(ordinary_I_minus_O=first,safe_I_minus_O=second,ordinary=hit/den,
                  fallback=value(safe,TARGET)/den,loss=value(loss,TARGET)/(2*den))
    # Coupling: four ticks times (da/2+dg/2+dc/2+dr) plus one prior mismatch.
    radius = min(abs(first),abs(second))/22 if first*second<0 else F(0)
    return dict(target=target,radius=radius,opposite=opposite(i,o,first),
                peak=max((value(loss,t)/(2*den),t) for t in xs),
                knots=[(t,value(loss,t)/(2*den)) for t in xs])
