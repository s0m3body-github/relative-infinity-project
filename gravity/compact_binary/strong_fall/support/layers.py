"""Finite stationary witnesses and convergence to extended mass distributions."""
from fractions import Fraction as F
from itertools import accumulate,pairwise

import numpy as np
from .laws import NAMES, pieces


def exact(name, radii, charges, kind):
    """Use local energy and stress multiplied by f, so every ratio is rational."""
    r, dq = tuple(map(F,radii)), tuple(map(F,charges))
    if (kind not in ("surface","volume") or not r or len(r)!=len(dq) or
        min(dq)<=0 or r[0]<=0 or any(a>=b for a,b in pairwise(r))):
        raise ValueError("positive layers of specified material required")
    n,k = pieces(name)
    q = list(accumulate(dq))
    qi = [F(0),*q[:-1]]
    ri = [F(0),*r[:-1]]
    resistance = [1/a-1/b for a,b in pairwise(r)] + [1/r[-1]]
    drop = [x*y for x,y in zip(q,resistance,strict=True)]
    u = list(accumulate(reversed(drop)))[::-1]
    if u[0]>=2:
        raise ValueError("outside regular branch")
    # pi is pressure conjugate to coordinate volume, or force conjugate to radius.
    degree = 3 if kind=="volume" else 1
    jumps = [(v*v-w*w)/(2*degree*x**(degree+1))
             for x,v,w in zip(r,q,qi,strict=True)]
    pi = list(accumulate(reversed(jumps)))[::-1] if degree==3 else jumps
    p = [degree*z*(x**degree-(y**degree if degree==3 else 0))
         for z,x,y in zip(pi,r,ri,strict=True)]
    field = sum(d*d/(2*s) for d,s in zip(drop,resistance,strict=True))
    energy = []
    for i,x in enumerate(r):
        a = 1/(1-(u[i]/(2*n))**2) if n else F(1)
        b = a*(1-k*u[i]/(2*n*n)) if n else F(1)
        # Reconstruct a positive E = rest + K/(proper size). Hold rest and K
        # fixed when taking derivatives. Store f*rest and f*K/size here.
        elastic = p[i]/degree
        rest = (dq[i]-b*p[i])/a-elastic
        if rest<=0:
            raise ValueError("material would require negative bare energy")
        e = rest+elastic
        energy.append(e)
        grad = pi[i]-(pi[i+1] if degree==3 and i+1<len(pi) else 0)
        if ((q[i]**2-qi[i]**2)/(2*x*x)!=degree*x**(degree-1)*grad or
            drop[i]/resistance[i]-qi[i]!=a*e+b*degree*elastic):
            raise ArithmeticError("unbalanced material")
    if field!=sum(p):
        raise ArithmeticError("unbalanced scale variation")
    w = field+sum(energy)
    d = sum((2*k*y-u0*m)*u0 for y,u0,m in zip(p,u,dq,strict=True))/(4*n*n) if n else F(0)
    if w-q[-1]!=d:
        raise ArithmeticError("wrong moment identity")
    return dict(charge=q[-1],loads=u,stress=p,work=w,field_energy=field,redshifted_energy=energy)


def profile(name,kind,s,count,compactness):
    """Q(<r)=q r**s, outer radius 1. Two inequivalent ways to bear the load."""
    if kind not in ("surface","volume") or not (2<s<=3) or count<1 or compactness<=0:
        raise ValueError("invalid active profile")
    n,k = pieces(name)
    q = compactness
    r = np.arange(1,count+1,dtype=float)/count
    charge = q*r**s
    dq = np.diff(charge,prepend=0.)
    jump = np.diff(charge**2,prepend=0.)
    inv = 1/r
    du = charge*(-np.diff(inv,append=0.))
    u = du[::-1].cumsum()[::-1]
    if u[0]>=2:
        raise ValueError("outside exterior domain")
    if kind=="surface":
        p = jump/(2*r)
        degree = 1
    else:
        p = np.diff(r**3,prepend=0.)*(jump/(2*r**4))[::-1].cumsum()[::-1]
        degree = 3
    a = 1/(1-(u/(2*n))**2) if n else 1.
    b = a*(1-k*u/(2*n*n)) if n else 1.
    e = (dq-b*p)/a
    w = (np.sum(e)+.5*np.dot(charge,du))/q
    m = (s*s-2*s*s/(2*s-1)+s/(3*s-2))/(s-1)**2
    j = s/(s-1)*(s/(2*s-1)-1/(3*s-2)) if degree==1 else (
        3*s/(2*s-4)/(s-1)*(s/3-1/(s+2)-s/(2*s-1)+1/(3*s-2)))
    target = 1+(2*k*j-m)*q*q/(4*n*n) if n else 1.
    return dict(work_ratio=float(w), continuum=target, excess_ppm=float((1/w-1)*1e6),
                min_bare_fraction=float(np.min((e-p/degree)/dq)),exponent=s,
                compactness=q, count=count, kind=kind)


def audit(name):
    import json
    finite = []
    for kind in ("surface","volume"):
        for r,q in [([1],[F(1,8)]),([1,3],[F(1,50),F(3,50)]),
                    ([1,2,4],[F(1,20),F(1,10),F(1,4)])]:
            row = exact(name,r,q,kind)
            finite.append(dict(kind=kind,radii=r,charges=q,**row))
    sequence = [profile(name,kind,s,count,compactness)
                for kind in ("volume","surface") for s in (2.25,2.5,2.75,3.)
                for compactness in (.014,.1,.2) for count in (32,128,512,2048,8192)]
    return dict(name=name,finite=json.loads(json.dumps(finite,default=str)),sequence=sequence)
