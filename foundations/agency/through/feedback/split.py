"""How many returns can a labelled intervention replace?"""
from fractions import Fraction as F
from math import comb, factorial
from ..photons.depth import circuit


def atoms(r,ell,parity):
    """Count accepted supersets for every stored word by an integer zeta transform."""
    import numpy as np
    high = sum(2<<(2*i) for i in range(ell))
    free = [i for i in range(2*r) if not high>>i&1]
    n = len(free)
    weights = np.zeros(2**n,dtype=np.int32)
    a = np.zeros_like(weights)
    b = np.zeros_like(weights)
    for x in circuit(r,parity):
        if x&high==high:
            idx = sum(((x>>i)&1)<<k for k,i in enumerate(free))
            (a if x.bit_count()==r else b)[idx] = 1
    for i in range(n):
        weights.reshape(-1,2,2**i)[:,1] += 1
        for v in (a,b):
            mat = v.reshape(-1,2,2**i)
            mat[:,0] += mat[:,1]
    # Pack three small integer counts, preserving stored weight and gate type.
    stride = (2**r+1)*(r+1)
    if (n+1)*stride>=2**31:
        raise ValueError("outside table range")
    freq = np.bincount(weights*stride+a*(r+1)+b)
    return [(int(i)//stride,int(i)%stride//(r+1),int(i)%(r+1),int(freq[i]))
            for i in np.flatnonzero(freq)]


def moments(hist,r,ell,a,q,t):
    n = 2*r-ell
    out = [F(0)]*(t+1)
    for j,c,d,v in hist:
        mass = v*a**j*(1-a)**(n-j)
        hit = F(0)
        if c:
            hit += c*q**(r-ell-j)*(1-q)**r
        if d:
            hit += d*q**(n-1-j)*(1-q)
        for k in range(t+1):
            out[k] += mass*hit**k
    return out


def first(r,ell,a,q):
    m = r-ell
    b,c = (1-q)**r,q**(r-1)*(1-q)
    return (-1)**ell*a**m*(1-a)**r*factorial(m+1)*b*c**m


def settings(r,ell):
    m = r-ell
    return F(m,m+r),F(m*(r-1),r*(m+1))


def count_probability(v,j):
    t = len(v)-1
    return comb(t,j)*sum((-1)**i*comb(t-j,i)*v[i+j] for i in range(t-j+1))


def check(r,ell):
    tables = [atoms(r,ell,k) for k in (0,1)]
    t = r+1-ell
    flags = []
    results = {}
    for mode,(a,q) in dict(fair=(F(1,2),F(1,2)),tuned=settings(r,ell),
                           uneven=(F(1,5),F(3,5))).items():
        h,g = [moments(tab,r,ell,a,q,t) for tab in tables]
        if h[0]!=1 or h[:t]!=g[:t] or h[t]==g[t]:
            flags.append("depth")
        gap = h[t]-g[t]
        if gap!=first(r,ell,a,q):
            flags.append("sign or size")
        tv = sum(abs(count_probability(h,j)-count_probability(g,j)) for j in range(t+1))/2
        if tv!=2**(t-1)*abs(gap):
            flags.append("variation")
        if t>=2 and h[1]**t!=g[1]**t:
            flags.append("renewal")
        results[mode] = dict(gap=str(gap),tv=str(tv),a=str(a),q=str(q))
    if F(results["tuned"]["tv"])<F(results["fair"]["tv"]):
        flags.append("tuning")
    return dict(flags=flags,r=r,addresses=ell,readings=t,states=2**(2*r-ell),**results)
