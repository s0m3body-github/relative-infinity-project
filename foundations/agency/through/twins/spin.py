"""Relate a counterfactual angle to two simultaneous readouts and a later read."""
from itertools import product
from math import asin,pi,sqrt
import numpy as np

I = np.eye(2)
Z = np.diag([1.,-1.])
X = np.array([[0.,1.],[1.,0.]])
Y = np.array([[0.,-1j],[1j,0.]])
PHI = np.array([1.,0.,0.,1.])/sqrt(2)


def mean(op,psi=PHI):
    return float(np.vdot(psi,op@psi).real)


def interval(e):
    low,high = 0.,1.
    for a,b in zip(e[:2],e[2:]):
        z = sqrt(max(0,(1-a*a)*(1-b*b)))
        low,high = max(low,(1-a*b-z)/2),min(high,(1-a*b+z)/2)
    return low,high


def feasible(e):
    a = [asin(x) for x in e]
    return all(abs(sum(a)-2*x)<=pi+1e-12 for x in a)


def construct(e,t):
    """Build operators from the two rows. Bob uses the transposed Bloch matrix."""
    c = 1-2*t
    s = sqrt(max(0.,1-c*c))
    ops = [Z,c*Z+s*X]
    errors = []
    for a,b in zip(e[:2],e[2:]):
        u = (b-a*c)/s if s>1e-7 else 0
        B = a*Z+u*X-sqrt(max(0.,1-u*u-a*a))*Y
        errors.append(float(np.max(abs(B@B-I))))
        for A,goal in zip(ops,(a,b)):
            errors.append(abs(mean(np.kron(A,B))-goal))
    # Sequential projectors on the same pair, ever keeping the outcome label.
    flip = 0.
    for a in (1,-1):
        post = np.kron((I-a*ops[1])/2@((I+a*ops[0])/2),I)@PHI
        flip += float(np.vdot(post,post).real)
    return max(abs(flip-t),*errors)


def scan(index,n=8):
    levels = [i/n for i in range(-n,n+1)]
    count = local = both = exact = 0
    worst = 0.
    flags = []
    for row in product(levels,repeat=3):
        e = (levels[index],*row)
        lo,hi = interval(e)
        if (hi+1e-12>=lo)!=feasible(e):
            flags.append("angle")
            break
        if hi+1e-12<lo:
            continue
        count += 1
        exact += hi-lo<1e-12
        lower = max(abs(a-b)/2 for a,b in zip(e[:2],e[2:]))
        upper = min(1-abs(a+b)/2 for a,b in zip(e[:2],e[2:]))
        if lower<=upper:
            local += 1
            both += (abs(lo-lower)+abs(hi-upper))>1e-12
        for t in (lo,hi):
            worst = max(worst,construct(e,t))
    if worst>1e-7:
        flags.append("realization")
    return dict(flags=flags,records=len(levels)**3,quantum=count,local=local,
                different=both,fixed=exact,error=worst)


def rotations(i,n=32):
    """Non-maximal states with biased marginals. Test inequalities only."""
    ang = i*pi/(4*n)
    psi = np.array([np.cos(ang),0,0,np.sin(ang)])
    axes = [np.cos(a)*Z+np.sin(a)*X for a in np.arange(16)*pi/8]
    corr = np.array([[mean(np.kron(a,b),psi) for b in axes] for a in axes])
    bias = np.array([mean(np.kron(a,I),psi) for a in axes])
    score = 0.
    worst = 0.
    for j,k in product(range(len(axes)),repeat=2):
        table = (corr[j]+corr[k])[:,None]+(corr[j]-corr[k])[None,:]
        s = float(abs(table).max())
        score = max(score,s)
        worst = max(worst,float((s/2)**2+max(bias[j]**2,bias[k]**2)-2))
    return dict(flags=[] if worst<1e-12 else ["bias"],records=len(axes)**4,
                error=worst,score=score,schmidt=i)
