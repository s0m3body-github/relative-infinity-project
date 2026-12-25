"""Standalone referee check. Python 3.10+ standard library, no project imports.

Run python3 check.py next to witnesses.json. All comparisons use integers.
The witness intervals and separator indices are untrusted hints.
"""
from functools import lru_cache
from fractions import Fraction as F
import json
from math import gcd, isqrt
from pathlib import Path

Z = 10**120
N = 72
PIECES = json.loads(Path(__file__).with_name("witnesses.json").read_text())
SIZES = (128,216,256,512,1024)
TIMES = (0,2,4,6,8,10,12)


def require(ok):
    if not ok:
        raise ArithmeticError("unresolved enclosure or false certificate")


def ceil(x,d):
    return -((-x)//d)


def box(x,y):
    return int(x*Z//1),int(-((-y*Z)//1))


def arc(d):
    # alternating arctan(1/d) after an even number of terms
    a = sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(90))
    return a,a+F(1,181*d**181)


a,b = arc(5)
c,d = arc(239)
PI = box(16*a-4*d,16*b-4*c)


def mul(a,b):
    require(0<=a[0]<=a[1] and 0<=b[0]<=b[1])
    return a[0]*b[0]//Z,ceil(a[1]*b[1],Z)


def diff(a,b):
    return a[0]-b[1],a[1]-b[0]


def div(a,b):
    require(b[0]>0)
    vals = [x*Z//y for x in a for y in b]
    return min(vals),max(vals)+1


def root(a):
    require(a[0]>=0)
    return isqrt(a[0]*Z),isqrt(a[1]*Z)+1


def scale(a,n,d=1):
    return a[0]*n//d,ceil(a[1]*n,d)


def square(a):
    return mul(a,a)


@lru_cache(None)
def power(s):
    x = scale(PI,s.numerator,6*s.denominator)
    require(0<x[0]<=x[1]<Z)
    term = x
    y = x
    for j in range(1,45):
        term = scale(mul(term,square(x)),1,2*j*(2*j+1))
        if j%2:
            y = diff(y,term)
        else:
            y = (y[0]+term[0],y[1]+term[1])
    return square((y[0]-term[1],y[1]))


def speed(g):
    return root(scale(power(g),8,3))


def observe(g,s,t):
    """Return rigorous probe velocity bounds in units of 10^-120 and exit status."""
    if t==0:
        return 0,0,False
    require(s!=g and 0<t<=24)
    speed0 = speed(g)
    m = div(power(s),power(g))
    u = scale(mul(PI,speed0),t,2**(N+1))
    require(0<m[0]<=m[1]<2*Z and 0<u[0]<=u[1]<Z//10)
    one = (Z,Z)
    sn = u[0]-mul(square(u),u)[1],u[1]
    cn = root(diff(one,square(sn)))
    dn = root(diff(one,mul(m,square(sn))))
    for step in range(N):
        # Propagate the three Jacobi components, without inversion near a turn.
        x,h,q = square(sn),square(cn),square(dn)
        den = diff(one,mul(m,square(x)))
        sn,cn,dn = (div(scale(mul(sn,mul(cn,dn)),2),den),
                    div(diff(h,mul(x,q)),den),
                    div(diff(q,mul(m,mul(x,h))),den))
        if step==N-1:
            val = scale(mul(speed0,diff(one,dn)),1,2)
            return val[0],val[1],False
        half = cn if s<g else dn
        if half[1]<0:
            return (0,0,True) if s<g else (*speed0,True)
        require(half[0]>0)


@lru_cache(None)
def grid(q):
    gs = sorted(F(18*i,j) for j in range(1,q+1)
                for i in range(ceil(11*j,200),101*j//1800+1) if gcd(i,j)==1)
    cuts = [(x+y)/2 for x,y in zip(gs,gs[1:])]
    gap,index = min((b-a,j) for j,(a,b) in enumerate(zip(gs,gs[1:])))
    return gs,cuts,gap/4,index


def counts(q):
    gs,_,delta,_ = grid(q)
    return dict(gains=len(gs),states=sum((g/18).denominator for g in gs),gap=str(delta*4))


def certificate(q,t,k):
    gs,cuts,e,_ = grid(q)
    h = PIECES[f"{q}-{t}-{k}"]
    i,j = h["block"]
    n = j-i+1
    require(0<=i<=j<len(gs) and len(h["axes"])==len(gs)-n)
    low,high = 0,None
    if n>1:
        for g in cuts:
            low = max(low,observe(g,gs[j]-e*k,t)[1]-observe(g,gs[i]+e*k,t)[0])
        require(5*low<=Z)
    for r,axis in enumerate(h["axes"]):
        require(0<=axis<len(cuts))
        g = cuts[axis]
        v = observe(g,gs[r+n]-e*k,t)[0]-observe(g,gs[r]+e*k,t)[1]
        require(5*v>Z)
        high = v if high is None else min(high,v)
    return n


def tight():
    gs,cuts,e,j = grid(1024)
    left = gs[j]+e
    right = gs[j+1]-e
    a,b = [observe(cuts[j],x,10) for x in (left,right)]
    require(not a[2] and not b[2] and (b[0]-a[1])*5>Z)
    return dict(station=j+1,quarter=str(e),timescale=Z,low=a,high=b)


def hardware(r,t):
    gs,cuts,e,j = grid(1024)
    assert_margin = True
    lower = Z
    width = 0
    d = F(r,10**7)  # integer tenths of a ppm
    for i,g in enumerate(cuts):
        a,b = g-d,g+d
        l,h = gs[i]+e,gs[i+1]-e
        assert_margin &= l<a and b<h
        pad = (1+2*t)*(speed(b)[1]-speed(a)[0])
        lower = min(lower,observe(b,h,t)[0]-observe(a,l,t)[1]-2*pad)
        # One admissible common-record challenge per time. For r>=45
        # first reuse the 4.5-ppm example. A negative result there is
        # conclusive at larger radii as well.
        e0 = min(d,F(45,10**7)) if i==j else 0
        x,y = observe(g-e0,gs[j]+e,t),observe(g+e0,gs[j+1]-e,t)
        width = max(width,y[1]-x[0],x[1]-y[0])
    fixed = 0
    if d>e:
        for i,g in enumerate(cuts):
            z = g-d if i==j else g
            x,y = observe(z,gs[j]+e,t),observe(z,gs[j+1]-e,t)
            fixed = max(fixed,y[1]-x[0],x[1]-y[0])
    lost = 5*width<=Z or (d>e and 5*fixed<=Z)
    require((5*lower>Z)!=lost)
    return dict(settled=assert_margin,early=not lost,lower=lower,witness=width,
                static=fixed if d>e else None)


if __name__=="__main__":
    for q in SIZES:
        print(q,counts(q),flush=True)
        for k in (0,1):
            print("sample",k,[certificate(q,t,k) for t in TIMES],flush=True)
    print("unfinished",tight(),flush=True)
    for r in (0,20,40,45,50,100):
        row = [hardware(r,t) for t in (10,12,14,16,20,24)]
        print("tenths ppm",r,"settled",row[0]["settled"],"early",[x["early"] for x in row],flush=True)
