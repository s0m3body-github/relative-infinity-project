"""Exact coefficient costs of report windows. Two independent polynomial bases."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb


def closed(n,b,y):
    # The window [y-b,y+b] lies inside the possible weights.
    if not b<=y<=n-b:
        raise ValueError("use a full window")
    return F(comb(n,b)*comb(n,y),comb(2*y,y)*comb(2*n-2*y,n-y))


def cap(n,b):
    if b<0 or 2*b>=n:
        raise ValueError("the two extreme words must require different answers")
    return closed(n,b,n//2)


@lru_cache(None)
def polynomial(left,right):
    """Coefficients of (1-z)^left (1+z)^right in ascending order."""
    a = [1]
    for sign in [-1]*left+[1]*right:
        a = [x+sign*y for x,y in zip([*a,0],[0,*a])]
    return tuple(a)


def variance(a,degree):
    """Minimum squared norm of a(z) times a polynomial with constant 1.

    Add one power at a time. The reversed previous minimizer, shifted by
    one place, is orthogonal to the old interior powers (real Toeplitz Gram).
    Subtract the projection onto that direction.
    """
    t = [sum(x*y for x,y in zip(a,a[j:])) for j in range(degree+1)]
    e = F(t[0])
    h = [F(1)]
    for j in range(1,degree+1):
        rho = sum(v*t[j-i] for i,v in enumerate(h))/e
        h = [x-rho*y for x,y in zip([*h,0],[0,*h[::-1]])]
        e *= 1-rho*rho
        if e<=0:
            raise ArithmeticError("singular translation basis")
    return e


def interval(n,low,high):
    if not 0<=low<=high<=n:
        raise ValueError("inverted count range")
    return 1/variance(polynomial(low,n-high),high-low)


def direct(n,low,high):
    """Project the constant monomial onto the actual count polynomials.

    Expand by the binomial theorem and solve the normal equations by
    rational elimination. This method does not use the endpoint factor.
    """
    def basis(k,j):
        return sum((-1)**i*comb(k,i)*comb(n-k,j-i) for i in range(j+1))
    v = [[basis(k,j) for j in range(n+1)] for k in range(low,high+1)]
    a = [[F(sum(x*y for x,y in zip(r,s))) for s in v]+[F(r[0])] for r in v]
    for k,row in enumerate(a):
        row[:] = [x/row[k] for x in row]
        for j,r in enumerate(a):
            if k!=j:
                r[:] = [x-r[k]*y for x,y in zip(r,row)]
    return sum(r[-1] for r in a)


def window_test(n):
    flags = []
    actual = [[None]*(n+1) for _ in range(n+1)]
    full = independent = windows = 0
    for low in range(n+1):
        for high in range(low,n+1):
            bound = interval(n,low,high)
            actual[low][high] = bound
            windows += 1
            if n<=14:
                if bound!=direct(n,low,high):
                    flags.append(["Gram",low,high])
                independent += 1
            if (high-low)%2==0:
                if closed(n,(high-low)//2,(low+high)//2)!=bound:
                    flags.append(["formula",low,high])
                full += 1
    probes = 0
    for b in range((n+1)//2):
        peak = cap(n,b)
        checked = [actual[max(0,y-b)][min(n,y+b)] for y in range(n+1)]
        if max(checked)!=peak:
            flags.append(["peak",b])
        probes += len(checked)
    return dict(flags=flags,n=n,windows=windows,full=full,direct=independent,
                reports=probes,example=str(cap(n,n//8)))
