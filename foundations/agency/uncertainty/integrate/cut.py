"""Certify a decision bound even if each isolated lab keeps quantum memory."""
from fractions import Fraction as F
from itertools import product
from math import comb
import numpy as np
from scipy.optimize import linprog
from . import decision as d

P = F(1,100)
T = ((1,1,1,-1),(1,1,-1,1),(1,-1,1,1),(-1,1,1,1))


def compositions(n):
    return [(i,j,n-i-j) for i in range(n+1) for j in range(n-i+1)]


def rows(n):
    # For each output class expand the three signed linear forms.
    items = compositions(n)
    for r,s,t in items:
        coeff = {(0,0):1}
        for a,b,c in [(1,1,0)]*r+[(1,-1,2)]*s+[(-1,1,2)]*t:
            updated = {}
            for (i,j),val in coeff.items():
                for index,z in (((i+1,j),a),((i,j+1),b),((i,j),c)):
                    updated[index] = updated.get(index,0)+val*z
            coeff = updated
        ordered = [coeff[i,j] for i,j,_ in items]
        assert sum(ordered)==2**n
        yield ordered


def verify(n):
    # Rebuild the transform with no grouping. Test every column of the
    # compressed map and the sign of the unrestricted likelihood test.
    matrix = np.ones((1,1),int)
    for _ in range(n):
        matrix = np.kron(matrix,T)
    types = compositions(n)
    weight = list(d.weights(P,n))
    bins = np.zeros((4**n,len(types)),int)
    match = []
    for i,(word,a,b) in enumerate(weight):
        assert a!=b
        x,y = word.count(0),word.count(1)
        bins[i,types.index((x,y,n-x-y))] = 1
        match.append(types.index((x+y,word.count(2),word.count(3))))
    assert np.array_equal(matrix@bins,np.array(list(rows(n)))[match])
    diagonal = matrix@np.array([int(a>b) for _,a,b in weight])
    return dict(flags=[],n=n,least=int(min(diagonal))/2**n,most=int(max(diagonal))/2**n,
                margin=float(min(abs(a-b) for _,a,b in weight)))


def bound(n):
    (hi,mid,lo,_),z = d.masses(P)
    D = 2**n
    values = [comb(n,i)*comb(n-i,j)*2**k*(hi**i*mid**j*lo**k-z**n)
              for i,j,k in compositions(n)]
    scale = 2*(4*z)**n
    K = list(rows(n))
    M = np.array(K,float)/D
    score = np.array([x/scale for x in values])
    size = len(K)
    factor = 1000000
    lp = linprog(-factor*score,A_ub=np.vstack((M,-M)),
                 b_ub=np.r_[np.ones(size),np.zeros(size)],bounds=(0,1),method="highs")
    assert lp.success,lp.message
    # A proposed signed multiplier costs sum(max(Y,0)) on the transformed
    # effects. Pay the remaining objective component by component. Any
    # integer vector is valid, including a poor floating solver result.
    dual = lp.ineqlin.marginals
    denominator = 2**60
    Y = [round((b-a)*denominator/factor) for a,b in zip(dual[:size],dual[size:])]
    residual = [c*D*denominator-scale*sum(u*v for u,v in zip(Y,col))
                for c,col in zip(values,zip(*K))]
    ceiling = F(1,2)+F(sum(max(y,0) for y in Y),denominator)+F(
        sum(max(x,0) for x in residual),scale*D*denominator)
    joint,short = d.values(P,n)
    assert ceiling>=short
    upper = min(joint,ceiling)
    return dict(flags=[],n=n,dual=[str(x) for x in Y],short=float(short),upper=float(upper),
                strictly_below=upper<joint,joint=float(joint),loss=float(joint-upper),
                headroom=float(upper-short),floating=.5-lp.fun/factor)


def common(n):
    # Shared random signs on the two products. Compare adjacent P signs.
    # An even block can also multiply its Q signs coherently within sites.
    copies = range(n)
    short = [({j,j+1},set()) for j in range(n-1)]
    checks = short+[(set(),set(copies))]*(1-n%2)
    for a,b in checks:
        for x,y in checks:
            assert (len(a&y)+len(b&x))%2==0
    count = full = 0
    for word in product(range(4),repeat=n):
        passes = all((sum(word[i]>>1 for i in a)+sum(word[i]&1 for i in b))%2==0
                     for a,b in checks)
        count += passes
        if len(set(word))==1:
            assert passes
            full += 1
    # Largest eigenvalue of the transposed shared state in units of I/D^2.
    peak = max(sum((-1)**k for k in (i,j,a,n-i-j-a))
               for i,j,rest in compositions(n) for a in range(rest+1))*2**n//4
    assert count*peak==4**n and full==4
    return dict(flags=[],n=n,certified=1-1/(2*peak),hits=count,
                separate=1-1/2**n,global_best=1-2/4**n)
