"""What can be answered after one reader has irreversibly committed?"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import hypot, isqrt, sqrt
from . import independent, learn
from .replay import same

MODES = ("record", "retained", "early")
PARTS = [str(i) for i in range(34)]
I = (1., 0., 0., 1.)
Z = (1., 0., 0., -1.)
X = (0., 1., 1., 0.)
ROOT = sqrt(2)


def limits(q):
    d = 1-q
    return dict(record=2*hypot(1,q), retained=ROOT*(q+hypot(1,d)), early=2*(ROOT*q+d))


def intervals(q):
    m = 2**96
    def bounds(a):
        u = isqrt(int(a*m*m))
        return F(u,m), F(u+1,m)
    d = 1-q
    r = bounds(4*(1+q*q))
    a,b = bounds(F(2))
    t,u = bounds(2*(1+d*d))
    return dict(record=r, retained=(q*a+t,q*b+u), early=(2*(q*a+d),2*(q*b+d)))


def scale(bounds,g):
    a,b = (g*t for t in bounds)
    return min(a,b),max(a,b)


def better(left,right):
    return left[0] > right[1]


def linear(a, A, b, B):
    return tuple(a*v+b*w for v,w in zip(A,B))


def mul(A,B):
    a,b,c,d = A
    e,f,g,h = B
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def proj(r,A):
    return linear(.5,I,r*.5,A)


def instrument(q, mode, x, z, r, s):
    first, other, last = (Z,X)[x], (X,Z)[x], (Z,X)[z]
    if mode == "retained":
        eta = 1/hypot(1,1-q)
        a,b = sqrt((1+eta)/2),sqrt((1-eta)/2)
        weak = linear((a+b)/2,I,r*(a-b)/2,first)
        return mul(proj(s,last),weak)
    if mode == "record":
        u,v = 1+q,1-q
    elif mode == "early":
        u,v = (1,0) if x==z else (1,1)
    else:
        raise ValueError(mode)
    axis = linear(u/hypot(u,v),first,v/hypot(u,v),other)
    return proj(r,axis) if s==r else (0.,)*4


def direct(q,mode):
    # Bell vector (|00> + |11>)/sqrt(2). Bob's projector is real symmetric.
    signs = (-1,1)
    mass = a = b = 0.
    marginal = {}
    for x,z,y in product((0,1), repeat=3):
        bob = linear(1/ROOT,Z,(-1)**y/ROOT,X)
        weight = (q if x==z else 1-q)/4
        for r,v in product(signs, repeat=2):
            pair = 0.
            for s in signs:
                left = instrument(q,mode,x,z,r,s)
                p = sum(t*t for t in mul(left,proj(v,bob)))/2
                pair += p
                a += 4*weight*p*r*v*(-1)**(x*y)
                b += 4*weight*p*s*v*(-1)**(z*y)
                mass += weight*p
            marginal[x,z,y,r,v] = pair
    drift = max(abs(marginal[x,0,y,r,v]-marginal[x,1,y,r,v])
                for x,y,r,v in product(range(2), range(2), signs, signs))
    return dict(first=a,second=b,mean=(a+b)/2,mass=mass,drift=drift)


@lru_cache(None)
def quality(k):
    risk = independent.focal(32,k,8,F(1,8),5)
    if risk!=learn.predict(32,k,8)["active"]:
        raise ArithmeticError("learner calibration")
    return 1-2*risk


def one(j):
    q = F(j,100)
    z = intervals(q)
    v = limits(float(q))
    controls = {m:direct(float(q),m) for m in MODES}
    for m in MODES:
        same(controls[m]["mean"],v[m])
        same(controls[m]["mass"],1.)
        same(float(z[m][0]),v[m])
        if m!="early" and controls[m]["drift"]>1e-12:
            raise ArithmeticError("late influence")
    if 0<j<100 and not all(better(z[b],z[a]) for a,b in zip(MODES,MODES[1:])):
        raise ArithmeticError("deadline order")
    d = 1-float(q)
    scan = max(ROOT*(eta/1000+float(q)+d*sqrt(1-(eta/1000)**2)) for eta in range(1001))
    if scan-v["retained"]>1e-12:
        raise ArithmeticError("weak measurement")
    noisy = {}
    for k in learn.K:
        g = quality(k)
        scaled = {m:scale(z[m],g) for m in MODES}
        noisy[str(k)] = dict(scores={m:float(scaled[m][0]) for m in MODES},
            retained_beats_record=better(scaled["retained"],z["record"]),
            early_beats_retained=better(scaled["early"],z["retained"]),
            crosses=better(scaled["early"],(F(5,2),)*2) and better((F(5,2),)*2,z["retained"]))
    return dict(percent=j,ideal=v,operators=controls,scan=scan,noisy=noisy)


def trial(part):
    i = int(part)
    return [one(j) for j in range(3*i,min(3*i+3,101))]


def review(rows):
    full = [x for i in PARTS for x in rows[i]]
    if [v["percent"] for v in full]!=list(range(101)):
        raise ArithmeticError("grid")
    spans = {}
    for k in map(str,learn.K):
        spans[k] = {}
        for case in ("retained_beats_record","early_beats_retained","crosses"):
            grid = [v["percent"] for v in full if v["noisy"][k][case]]
            spans[k][case] = [grid[0],grid[-1],len(grid)] if grid else []
    return dict(flags=[],spans=spans,independent=full[50],correlated=full[72],
                max_drift=max(v["operators"][m]["drift"] for v in full for m in MODES[:2]),
                scan_loss=max(v["ideal"]["retained"]-v["scan"] for v in full))


if __name__ == "__main__":
    print(review({p:trial(p) for p in PARTS}))
