"""Certify a missing zeroth moment for a mixture of positive retention rates."""
from fractions import Fraction as F
from math import cos, fsum, pi, prod


def coefficients(a,d):
    if not 0<a<1 or d<1:
        raise ValueError((a,d))
    a = F(a)
    c,t = (1+a)/(1-a), -2/(1-a)
    prev,cur = [F(1)],[c,t]
    for _ in range(1,d):
        nxt = [F(0)]*(len(cur)+1)
        for k,v in enumerate(cur):
            nxt[k] += 2*c*v
            nxt[k+1] += 2*t*v
        for k,v in enumerate(prev):
            nxt[k] -= v
        prev,cur = cur,nxt
    return [-x/cur[0] for x in cur[1:]],1/cur[0]


def error_budget(a,d,noise):
    v,eps = coefficients(a,d)
    return eps+noise*sum(map(abs,v))


def construction(a,d):
    """Split the signed extrapolation rule on alternating extrema."""
    z = [(1+a-(1-a)*cos(pi*i/d))/2 for i in range(d+1)]
    weights = [prod(y/(y-x) for j,y in enumerate(z) if j!=i) for i,x in enumerate(z)]
    scale = fsum(max(v,0.) for v in weights)
    return z, [max(v,0.)/scale for v in weights], [max(-v,0.)/scale for v in weights]


def challenge(a,d):
    # Independent floating check of a symbolic construction.
    z,p,q = construction(float(a),d)
    coeff,eps = coefficients(a,d)
    ratio = (fsum(p)-fsum(q))/(fsum(p)+fsum(q))
    residual = max(abs(fsum((u-v)*x**k for u,v,x in zip(p,q,z))) for k in range(1,d+1))
    # Both endpoints are rational. Check the extremal error there exactly.
    for x,sign in ((a,1),(F(1),(-1)**d)):
        if 1-sum(w*x**k for k,w in enumerate(coeff,1))!=sign*eps:
            raise ArithmeticError("endpoint")
    return max(residual,abs(ratio-float(eps)))
