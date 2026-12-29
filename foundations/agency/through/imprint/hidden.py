"""Reference-inaccessible parallel meters. Bounds, explicit channels and adverse controls."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,log2,sqrt
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import eigh_tridiagonal


@lru_cache(None)
def volume(n,r):
    j = total = 1
    for i in range(r):
        j = j*(n-i)//(i+1)
        total += j
    return total


def packing(n,r):
    return max(2,((1<<n)+volume(n,r)-1)//volume(n,r))


def limits(n,b):
    if not 0<=2*b<n:
        raise ValueError("the two extreme words must be separated")
    rank = packing(n,2*b)
    return F(1,rank),rank


def entropy_edge(n,b):
    # The normalized Fourier spectrum has min-entropy at least log2(rank).
    target = log2(limits(n,b)[1])/n
    lo,hi = 0.,.5
    for _ in range(60):
        p = (lo+hi)/2
        if -p*log2(p)-(1-p)*log2(1-p)<target:
            lo = p
        else:
            hi = p
    return 1-2*lo


def ball(n,b):
    """Optimal radial amplitudes for two different objectives in this family."""
    denom = volume(n,b)
    mass = [sqrt(comb(n,k)/denom) for k in range(b+1)]
    off = np.array([sqrt((k+1)*(n-k))/n for k in range(b)])
    if b:
        val,vec = eigh_tridiagonal(np.zeros(b+1),off,select="i",select_range=(b,b))
        edge = float(val[0])
        state = vec[:,0]
    else:
        edge,state = 0.,np.ones(1)
    start = float(denom/(1<<n))
    return dict(joint=start,log_joint=log2(denom)-n,edge=edge,
                flat_edge=0. if not b else 2*volume(n-1,b-1)/denom,
                adapted_joint=float(start*(state@mass)**2))


def direct(n,b):
    """All meter amplitudes. Both contacts at a site XOR one signal into the meter."""
    ids = np.arange(2**n)
    weights = np.array([int(i).bit_count() for i in ids])
    root = (weights<=b)/sqrt(volume(n,b))
    # XOR an arbitrary input and the flipped output. The input cancels for every word.
    labels = ids[:,None]^ids
    if not np.all((labels^ids)==ids[:,None]):
        raise ValueError("failed to restore the signal")
    messages = root[labels]
    fail = np.abs(weights[:,None]-weights)>b
    worst = float(np.max(np.abs(messages[fail])))
    mean = messages.mean(axis=0)
    joint = float(mean@mean)
    one = float(np.sum(messages*messages[ids^1])/len(ids))
    expected = ball(n,b)
    worst = max(worst,abs(one-expected["flat_edge"]),abs(joint-expected["joint"]))
    if n<=7:
        gram = messages@messages.T
        worst = max(worst,float(np.max(abs(gram-gram[0,labels]))))
    return dict(paths=len(ids)**2,error=worst)


def kraw(n,j,w):
    return sum((-1)**i*comb(w,i)*comb(n-w,j-i) for i in range(j+1))


def relax(n,b,local):
    """Symmetric positive Gram relaxation. Verify a rational upper certificate.

    Each unconstrained f_j is in [-1,1] for a physical channel. Charge the
    l1 residual of the dual against that independent bound.
    """
    r = 2*b
    mat = [[-kraw(n,j,w) for j in range(1,r+1)] for w in range(n+1)]
    obj = [int(j==1) if local else comb(n,j) for j in range(1,r+1)]
    scale = 1 if local else 2**n
    base = int(not local)
    res = linprog(-np.array(obj,dtype=float),A_ub=mat,b_ub=np.ones(n+1),
                  bounds=(None,None),method="highs")
    if not res.success:
        raise ValueError(res.message)
    y = [F(max(0.,-float(z))).limit_denominator(10**9) for z in res.ineqlin.marginals]
    residual = sum(abs(a-sum(w*row[i] for w,row in zip(y,mat))) for i,a in enumerate(obj))
    cap = (base+sum(y)+residual)/scale
    fit = (base-float(res.fun))/scale
    return dict(upper=str(cap),dual=[[i,str(w)] for i,w in enumerate(y) if w],
                residual=str(residual),value=float(cap),numeric=fit)


def solve(n,b):
    cap,dim = limits(n,b)
    edge = entropy_edge(n,b)
    method = ball(n,b)
    single = 2*b/n
    gap = max(0.,method["joint"]-float(cap),method["edge"]-edge,
              method["adapted_joint"]-method["joint"],method["flat_edge"]-method["edge"],
              2.**(2*b-n)-float(cap),single-edge)
    details = {}
    if n<=10:
        details["direct"] = direct(n,b)
        gap = max(gap,details["direct"]["error"])
    if n<=24 and 0<b<=5:
        for local,goal in ((False,"joint"),(True,"edge")):
            sol = relax(n,b,local)
            details[goal] = sol
            gap = max(gap,method[goal]-sol["value"],sol["numeric"]-sol["value"])
    return dict(flags=[] if gap<1e-8 else ["ceiling"],n=n,b=b,prior=method,edge=edge,
                ceiling=float(cap),log_cap=-log2(dim),rank=str(dim),details=details,gap=gap)
