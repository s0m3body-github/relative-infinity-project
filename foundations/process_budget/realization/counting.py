"""Fixed analyzer, occupation measurement and randomized position. Search is untrusted."""
from math import comb
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import eye, kron, vstack
from flint import arb
from . import certificate as c

UNIT = 10**12


def incidence(x):
    return tuple(1. if abs(w-x)<12 else .5 if abs(w-x)==12 else 0. for w in c.WINDOWS)


PATTERNS = tuple(tuple(map(int,incidence(x))) for x in range(18,67,12))


@lru_cache(maxsize=32)
def channel(n, angle):
    """angle in units of pi/16. None means occupation of O without recombination."""
    def binomial(j):
        if angle is None:
            return [arb(comb(n,k)*2**(n-k))/arb(3)**n for k in range(n+1)]
        p = (1+2*arb(2).sqrt()/3*((j-angle)*arb.pi()/16).sin())/2
        return [comb(n,k)*p**k*(1-p)**(n-k) for k in range(n+1)]
    return [binomial(j) for j in c.P]


def propose(y, sides, angle, n):
    """Minimax prediction error, 5 nonzero atom types per count, remaining mass at 0."""
    k = n+1
    a = kron(np.array(channel(n,angle),float), np.array(PATTERNS,float).T/sides)
    b = kron(eye(k),np.ones((1,5)))
    target = np.array(y,float).ravel()
    from scipy.sparse import hstack
    lhs = hstack([vstack([a,-a,b]), np.r_[-np.ones(24),np.zeros(k)][:,None]])
    rhs = np.r_[target,-target,np.ones(k)]
    ans = linprog(np.r_[np.zeros(k*5),1.], A_ub=lhs, b_ub=rhs, method="highs",
                  options={"primal_feasibility_tolerance":1e-10,"dual_feasibility_tolerance":1e-10})
    if not ans.success:
        raise ArithmeticError(ans.message)
    w = ans.x[:-1].reshape(k,5)
    kernel = []
    for row in w:
        z = [max(0,int(u*UNIT)) for u in row]
        if sum(z)>UNIT:
            z[int(np.argmax(z))] -= sum(z)-UNIT
        kernel.append(z)
    # A support direction for the unavailable target. Normalize independently later.
    m = ans.ineqlin.marginals
    dual = [int(round(u*UNIT)) for u in (m[:12]-m[12:24])]
    return float(ans.fun), kernel, dual


def feasible(y,sides,angle,n):
    return propose(y,sides,angle,n)[0] < .01


def primal(y,sides,angle,n,kernel):
    if (len(kernel)!=n+1 or any(len(z)!=5 or sum(z)>UNIT or
            any(type(v) is not int or v<0 for v in z) for z in kernel)):
        raise ValueError("Invalid kernel")
    reads = []
    for row in channel(n,angle):
        mass = [sum(w*a for w,a in zip(col,row))/(UNIT*sides) for col in zip(*kernel)]
        reads.append([sum(w*a for w,a in zip(col,mass)) for col in zip(*PATTERNS)])
    errors = [abs(a-arb(t)) for row,s in zip(reads,y) for a,t in zip(row,s)]
    if not all(e<arb(".01") for e in errors):
        raise ArithmeticError("Occupation-count construction failed")
    return float(max(errors))


def separate(y,sides,angle,n,dual):
    if len(dual)!=12 or any(type(v) is not int for v in dual):
        raise ValueError("Invalid functional")
    # Maximize the signed score independently at each k, including the zero position.
    target = sum(v*arb(q) for v,q in zip(dual,sum(y,[])))
    norm = sum(map(abs,dual))
    maximum = arb(0)
    for probs in zip(*channel(n,angle)):
        coeff = [sum(p*v for p,v in zip(probs,dual[j::4])) for j in range(4)]
        candidates = [sum(u*f for u,f in zip(coeff,profile))/sides for profile in PATTERNS]
        maximum += max([arb(0)] + [z.upper() for z in candidates])
    if not target-maximum > arb(".01")*norm:
        raise ArithmeticError("No strict separation")
    return float((target-maximum)/norm)


def minimum(tag,sides,angle):
    y = c.load(tag)
    lo, hi = 0, 256
    while lo+1<hi:
        mid = (lo+hi)//2
        if feasible(y,sides,angle,mid):
            hi = mid
        else:
            lo = mid
    _,kernel,_ = propose(y,sides,angle,hi)
    _,_,dual = propose(y,sides,angle,lo)
    return dict(tag=tag,sides=sides,angle=angle,n=hi,unit=UNIT,kernel=kernel,dual=dual,
                upper_error=primal(y,sides,angle,hi,kernel),
                excluded_error=separate(y,sides,angle,lo,dual),flags=[])


if __name__ == "__main__":
    import json
    from itertools import product
    print(json.dumps([minimum(tag,r,alpha) for tag,r,alpha in
                      product(("40","40b"),(1,2),(0,-2))],indent=2))
