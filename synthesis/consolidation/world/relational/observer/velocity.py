"""Early-time certificates. Floating values propose witnesses and have no vote."""
from functools import lru_cache
from fractions import Fraction as F
import json
from math import isqrt
import numpy as np
from ..reflector.batch import run, tests
from . import deadline, supplement

HERE = deadline.HERE
FILES = supplement.FILES+[HERE/f for f in ("supplement.py","test_velocity.py",
    "velocity-protocol.md","velocity-push.json","observer-supplement.json")]
PARTS = ["tests"]+[f"{q}-{t}-{k}" for q in deadline.SIZES for t in supplement.TIMES for k in (0,1)]
U = 10**80
R = U**2
B = U**3
STEPS = 48


def up(a,b):
    return -((-a)//b)


@lru_cache(None)
def pi_box():
    def arc(d):
        a = sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(64))
        return a,a+F(1,129*d**129)
    a,b = arc(5)
    c,d = arc(239)
    l,h = (16*a-4*d)*U,(16*b-4*c)*U
    return l.numerator//l.denominator,up(h.numerator,h.denominator)


@lru_cache(None)
def population(s):
    if not F(98,100)<=s<=F(102,100):
        raise ValueError("outside the calibrated interval")
    p,q = s.numerator,6*s.denominator
    a,b = pi_box()
    x,y = a*p//q,up(b*p,q)
    low,l = x,x
    high,h = y,y
    for j in range(1,33):
        den = R*(2*j)*(2*j+1)
        l,h = l*x*x//den,up(h*y*y,den)
        if j%2:
            low,high = low-h,high-l
        else:
            low,high = low+l,high+h
    low -= up(h*y*y,R*66*67)
    if low<=0 or high>=U:
        raise ArithmeticError("sine")
    return low*low//U,up(high*high,U)


@lru_cache(None)
def speed(g):
    a,b = population(g)
    return isqrt(8*a*U//3),isqrt(8*b*U//3)+1


def bound(g,s,t):
    """Integer velocity endpoints, plus physical separation at this time."""
    if g==s or not isinstance(t,int) or not 0<=t<=16:
        raise ValueError("need a strictly off-critical contact and integer deadline")
    if t==0:
        return 0,0,False
    a,b = population(s)
    c,d = population(g)
    m,M = a*U//d,up(b*U,c)
    v,V = speed(g)
    p,P = pi_box()
    den = (2<<STEPS)*U
    u,h = t*p*v//den,up(t*P*V,den)
    if not (0<u<=h<U//10 and 0<m<=M<2*U):
        raise ArithmeticError("initial argument")
    # y = sn^2(u|m). Enclose u-u^3 <= sn(u|m) <= u, then double.
    l = (u-up(h**3,R))**2//U
    r = up(h*h,U)
    for k in range(STEPS):
        if not (0<l<=r<U and M*r<R):
            raise ArithmeticError(("square",k,l,r))
        lo,hi = B-M*r*r,B-m*l*l
        if k==STEPS-1:
            return v*m*l*(U-r)//hi,up(V*M*r*(U-l),lo),False
        # The sign of cn(2u) for a pass, dn(2u) for a turn.
        if s<g:
            f,Fmax = B-2*r*R+m*l*l,B-2*l*R+M*r*r
        else:
            f,Fmax = B-2*M*r*U+m*l*l,B-2*m*l*U+M*r*r
        if Fmax<=0:
            # At least one doubling remains. Free velocity then persists.
            return (0,0,True) if s<g else (v,V,True)
        if f<=0:
            raise ArithmeticError(("half time",k,f,Fmax))
        l,r = (4*l*(U-r)*(R-M*r)*B//(hi*hi),
               up(4*r*(U-l)*(R-m*l)*B,lo*lo))
    raise AssertionError("doubling")


def proposal(gs,cuts,delta,t):
    def matrix(d):
        return np.array([[supplement.velocity(g,w,t) for g in cuts] for w in map(float,(a+d for a in gs))])
    lower = matrix(-delta)
    upper = lower if not delta else matrix(delta)
    left = start = 0
    size = 1
    for j in range(len(gs)):
        while np.max(lower[j]-upper[left])>.2:
            left += 1
        if j-left+1>size:
            start,size = left,j-left+1
    axes = [] if size==len(gs) else np.argmax(lower[size:]-upper[:-size],axis=1).tolist()
    return start,size,axes


def compute(q,t,k):
    gs,cuts,gap,j = deadline.config(q)
    dx = k*gap/4
    first,n,axes = proposal(gs,cuts,dx,t)
    last = first+n-1
    assert 1<=n<=len(gs) and 0<=first<=last<len(gs) and len(axes)==len(gs)-n
    flags = []
    # The noise boxes of these two admissible endpoint samples must meet.
    spread = 0
    if n>1:
        for g in cuts:
            a = bound(g,gs[first]+dx,t)[0]
            b = bound(g,gs[last]-dx,t)[1]
            spread = max(spread,b-a)
    if spread>U//5:
        flags.append("common record")
    # Every pair n ranks apart must differ on the indicated probe.
    least = None
    for i,axis in enumerate(axes):
        g = cuts[axis]
        a = bound(g,gs[i]+dx,t)[1]
        b = bound(g,gs[i+n]-dx,t)[0]
        if least is None or b-a<least:
            least = b-a
    if least is not None and least<=U//5:
        flags.append("rank code")
    old = json.loads((HERE/"observer-supplement.json").read_bytes())["results"][f"{q}-{t}"]
    if k==0 and (old["lower"]!=n or old["upper"]!=n):
        flags.append("replay")
    slow = [bound(cuts[j],g,t) for g in (gs[j]+dx,gs[j+1]-dx)]
    if (q,t,k)==(1024,10,1) and (n!=1 or all(z[2] for z in slow)):
        flags.append("early")
    return dict(count=n,block=[first,last],axes=axes,spread_upper=spread,gap_lower=least,
                closest=slow,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_velocity")
    q,t,k = map(int,part.split("-"))
    try:
        return compute(q,t,k)
    except ArithmeticError as e:
        return dict(unresolved=str(e),flags=["arithmetic"])


def review(rows):
    tables = [{q:[rows[f"{q}-{t}-{k}"].get("count") for t in supplement.TIMES]
               for q in deadline.SIZES} for k in (0,1)]
    return dict(unit=str(U),times=supplement.TIMES,exact=tables[0],quarter=tables[1],
                flags=[p for p,r in rows.items() if r["flags"]])


if __name__=="__main__":
    run("observer-velocity",PARTS,FILES,evaluate,review)
