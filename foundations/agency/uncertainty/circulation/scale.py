"""Look for integer bounds after normalizing the transpose by cell volume."""
from math import comb, sqrt
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
from ..integrate import cut as c

DEN = 1<<70


@lru_cache(None)
def power(a,b,i):
    # Coefficient of z^i in (1+z)^a(1-z)^b.
    return sum((-1)**j*comb(a,i-j)*comb(b,j) for j in range(max(0,i-a),min(i,b)+1))


def table(n):
    cells = c.compositions(n)
    def entry(r,s,t,i,j,k):
        d = i+j-r
        if d<0:
            return 0
        return (1<<k)*power(s,t,d)*power(r,d,j)
    return [[entry(r,s,t,i,j,k) for i,j,k in cells] for r,s,t in cells]


def verify(n,w):
    # Independent integer test in unnormalized coordinates. Never trust a
    # floating point optimizer to decide either sign or an exact zero.
    cells = c.compositions(n)
    (hi,mid,lo,_),z = c.d.masses(c.P)
    scale = z**n
    dim = 1<<n
    matrix = table(n)
    rule = [int((hi+mid)**j*lo**(n-j)>2**j*scale) for j in range(n+1)]
    active = [rule[i+j] for i,j,k in cells]
    assert len(w)==len(cells)
    wrong = 0
    for (r,_,_),row,y in zip(cells,matrix,w):
        assert sum(row)==dim
        assert sum(x*f for x,f in zip(row,active))==dim*rule[r]
        wrong += int(y*(2*rule[r]-1)<0)
    gaps = []
    for (i,j,k),flag,col in zip(cells,active,zip(*matrix)):
        mass = (hi**i*mid**j*lo**k-scale)*(comb(n,i)*comb(n-i,j)<<k)
        gap = (2*flag-1)*(DEN*dim*mass-scale*sum(b*y for b,y in zip(col,w)))
        gaps.append(gap)
        wrong += int(gap<0)
    return dict(ok=wrong==0,wrong=wrong,minimum=float(min(gaps)/(DEN*dim*scale)),
                score=float(c.d.values(c.P,n)[1]))


def search(n,variant):
    cells = c.compositions(n)
    scale = 2.**(n/2)
    sz = 1<<n
    (hi,mid,lo,_),z = c.d.masses(c.P)
    # Orthogonal action on vectors normalized by the square root of
    # probability under renewal. Choice of units only helps the search.
    pos = np.array([1 if (hi+mid)**j*lo**(n-j)>2**j*z**n else -1 for j in range(n+1)])
    sign = np.array([pos[i+j] for i,j,k in cells])
    out = np.array([pos[i] for i,j,k in cells])
    source = np.sqrt([float(comb(n,i)*comb(n-i,j)<<k) for i,j,k in cells])
    dest = np.sqrt([float(comb(n,i)*comb(n-i,j)<<i) for i,j,k in cells])
    H = (dest[:,None]*np.array(table(n),float))/(sz*source[None,:])
    assert np.abs(H.T@H-np.eye(len(cells))).max()<1e-10
    target = np.array([(hi**i*mid**j*lo**k-z**n)/z**n for i,j,k in cells])
    mat = (sign[:,None]*H.T)*out
    goal = sign*source*target/scale
    # Find *a* strict witness. No need to find an optimal slack.
    # Capping a large positive RHS only makes the trial more demanding.
    eps = (1e-4,2e-6,1e-7)[variant]
    rhs = np.minimum(goal,1e7)-eps
    obj = np.ones(len(cells)) if variant!=2 else np.zeros(len(cells))
    opts = dict(time_limit=50,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9)
    lp = linprog(obj,A_ub=mat,b_ub=rhs,method="highs-ds" if variant==1 else "highs-ipm",
                 options=opts)
    result = dict(flags=[],n=n,variant=variant,status=lp.status,iterations=lp.nit,ok=False)
    if lp.success:
        w = [int(s)*round(max(x,0.)*v*scale*DEN) for s,x,v in zip(out,lp.x,dest)]
        result.update(verify(n,w))
        result["weight"] = list(map(str,w))
    return result
