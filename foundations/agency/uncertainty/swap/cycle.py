"""Exact integer likelihood scores for the two-mode permutation experiment."""
from fractions import Fraction as F
from math import prod


def floor(cycles,w):
    return prod(w**m+(1-w)**m for m in cycles)/2


def model(w,n):
    scale = 1<<n
    a,b = w.numerator,w.denominator-w.numerator
    j00 = b*(scale-1)**2
    j01 = b*(scale-1)
    j11 = a*scale**2+b
    return (a+b)*scale**2,j00*j11,j01*j01


def combine(left,right):
    out = {}
    for i,x in left.items():
        for j,y in right.items():
            out[i+j] = out.get(i+j,0)+x*y
    return out


def traces(d,a,b):
    # Scaled trace of each power. The score counts agreements on all-pass pairs.
    older,last = {0:2},{0:d}
    yield last
    while True:
        t = combine(older,{-1:b,0:-a-b,1:a})
        for i,z in last.items():
            t[i] = t.get(i,0)+d*z
        yield t
        older,last = last,t


def twice(t):
    return t[0]+2*sum(v for k,v in t.items() if k<0)


def risk(cycles,w,n):
    d,a,b = model(w,n)
    stream = traces(d,a,b)
    basis = [None]+[next(stream) for _ in range(max(cycles))]
    t = {0:1}
    for size in cycles:
        t = combine(t,basis[size])
    return F(twice(t),2*d**sum(cycles))


def thresholds(w,n,ceiling):
    d,a,b = model(w,n)
    flags = []
    data = {}
    pair = {0:d*d-2*(a+b),1:2*a,-1:2*b}
    disjoint = {0:1}
    stream = traces(d,a,b)
    scale = 1
    earlier = {}
    for m in range(1,ceiling+1):
        scale *= d
        one = next(stream)
        items = {"cycle":one}
        if not m%2:
            disjoint = combine(disjoint,pair)
            items["pairs"] = disjoint
        for label,t in items.items():
            if sum(t.values())!=scale or min(t.values())<0:
                flags.append([m,label,"mass"])
            num = twice(t)
            old = earlier.get(label)
            if old and num>old[0]*d**(m-old[1]):
                flags.append([m,label,"increase"])
            if 50*num<=scale and label not in data:
                if not old or 50*old[0]<=old[2]:
                    flags.append("border")
                data[label] = dict(m=m,n=n,cost=2*n*m,at=num/(2*scale),
                                   previous=old[0]/(2*old[2]) if old else None)
            earlier[label] = (num,m,scale)
        if "pairs" in items and twice(disjoint)<twice(one):
            flags.append([m,"pair beats cycle"])
        if len(data)==2:
            break
    return dict(flags=flags,through=m,**data)
