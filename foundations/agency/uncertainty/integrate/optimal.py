"""Support a feasible short decision by an integer certificate, without trusting LP tolerances."""
from itertools import product
from math import comb
from scipy.optimize import linprog
import numpy as np
from . import cut as c


def witness():
    # Partially transpose the acceptance projector on two different rows.
    for pattern,target in [((0,0,3,3),-4),((3,3,3,3),-8)]:
        value = 0
        for word in product(range(4),repeat=4):
            if c.d.ideal(word):
                term = 1
                for a,b in zip(pattern,word):
                    term *= c.T[a][b]
                value += term
        assert value==target
    return "both"


def proof(n):
    cells = c.compositions(n)
    size = len(cells)
    (hi,mid,lo,_),z = c.d.masses(c.P)
    neutral = z**n
    D = 2**n
    K = list(c.rows(n))
    mask = [int((hi+mid)**j*lo**(n-j)>2**j*neutral) for j in range(n+1)]
    signs = [2*mask[i+j]-1 for i,j,k in cells]
    volume = [comb(n,i)*comb(n-i,j)*2**k for i,j,k in cells]
    response = [((hi**i)*(mid**j)*(lo**k)-neutral)*count
                for (i,j,k),count in zip(cells,volume)]
    # The short rule has value x_i on each input cell and also a binary
    # value on each transposed cell. Its response is the full signed
    # objective minus a nonnegative cost for deviating on either side.
    outgoing = []
    for row,(i,j,k) in zip(K,cells):
        assert sum(x*s for x,s in zip(row,signs))==D*(2*mask[i]-1)
        outgoing.append((2*mask[i]-1)*comb(n,i)*comb(n-i,j)*2**i)
    # Find scaled magnitudes for the desired signs. The last variable is
    # a common slack in units of the renewal probability of each cell.
    matrix = [[s*o*t/(u*D) for o,t in zip(outgoing,column)]+[1.]
              for u,s,column in zip(volume,signs,zip(*K))]
    goal = [s*v/(u*neutral) for u,s,v in zip(volume,signs,response)]
    lp = linprog(np.r_[np.zeros(size),-1.],A_ub=matrix,b_ub=goal,
                 bounds=[(0,None)]*size+[(None,None)],method="highs")
    den = 2**52
    if not lp.success:
        return dict(flags=["no supporting multipliers"],n=n)
    weight = [o*max(0,round(y*den)) for o,y in zip(outgoing,lp.x)]
    # This is the entire inequality check. All quantities are integers.
    gaps = [s*(v*D*den-neutral*sum(x*y for x,y in zip(weight,column)))
            for s,v,column in zip(signs,response,zip(*K))]
    ok = min(gaps)>=0
    return dict(flags=[] if ok else ["unproved"],n=n,mask=mask,exact=ok,
                weight=list(map(str,weight)),slack=min(g/(D*den*neutral*u) for g,u in zip(gaps,volume)),
                attainable=float(c.d.values(c.P,n)[1]))
